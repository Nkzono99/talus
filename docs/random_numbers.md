# PCG64 と再現性

乱数生成には本家 [imneme/pcg-cpp](https://github.com/imneme/pcg-cpp) の `pcg64` を直接使う。
PCG XSL RR 128/64（128-bit状態・64-bit出力・指定可能なstream）である。
[公式の C++ API](https://www.pcg-random.org/using-pcg-cpp.html)に基づく。
独自のPCG漸化式や出力変換は実装していない。

本家の3ヘッダーを **commit `428802d1a5634f96bcd0705fab379ff0113bcf13`** に固定し、
`third_party/pcg-cpp/` に未変更で同梱した。ビルド時にネットワーク接続や追加パッケージは不要。
Apache-2.0 / MIT のライセンス文、著作権表記、upstreamの検証プログラムも含む。
出所は [UPSTREAM.md](../third_party/pcg-cpp/UPSTREAM.md)、実行ファイルのinstall先にも
同梱ライセンスを配置する。更新時はpinと既知出力・状態復元・PIC/restart試験を一緒に更新する。

MPIEMSES3D が依存する `Nkzono99/pcg-cpp-fortran-bind` の
[`pcg64_wrap.cpp`](https://github.com/Nkzono99/pcg-cpp-fortran-bind/blob/691b03ddcc0b0f16e5be84411503bba60eacfe4c/src/pcg64_wrap.cpp)
も本家の `pcg64(seed, seq)` を呼ぶ。plasmasim はC++なのでC/Fortran bindingは不要。
MPIEMSES3Dとはstreamの割当とdoubleへの変換が異なるため、同じseedで同じ粒子列にはならない。

## stream の割当

初期分布、継続流入、光/熱/二次電子放出、確率反射・散乱に使う乱数をPCG64へ統一した。
検証で使う旧式の粒子初期化APIも同じ実装を使う。
`-seed` は初期状態を決める。初期位置・速度にはセルIDとsample番号、表面イベントには
粒子ID、流入・放出源にはセル・面・stepを使い、MPI rank / OpenMP thread IDを含めない。
共有の可変RNGやグローバルな `random_device` は使わない。

二次放出では次の表面イベントまでrank移送を完了し、parent ID順にセル出生counterを
消費する。新生IDとそのPCG streamはイベントの到着順に依存しない。
従来のSEE runとは出生ラベルと以後の確率過程の署名が変わりうる。
旧checkpointの既存ID/RNGは保持し、新しい出生からこの規則を適用する。
[出生順序と移送](performance.md)に詳細を示す。

以下の演算は128-bit unsigned整数で、`|` はbit OR。

| 用途 | stream 番号 |
|---|---|
| 初期セル粒子数の確率的丸め | `cell_id`（domain 0） |
| 粒子に随伴する反射・二次放出など | `(1 << 98) \| particle_id` |
| 初期位置・速度のsample | `(2 << 98) \| (cell_id << 32) \| sample_id` |
| 境界源の一step | `(3 << 98) \| (step << 34) \| (cell_id << 2) \| face` |
| 重み制御の位置jitter・併合符号 | `(4 << 98) \| (cell_birth_counter << 64) \| parent_id` |

重み制御では既存のセル出生counterから新IDを割り当て、子の随伴streamはdomain 1を使う。
専用のdomain 4は従来streamと衝突せず、既存checkpointの乱数アルゴリズム名は維持する。
[重み制御](weight_control.md)に保存則と再開の仕様を示す。

粒子IDとstepは64 bits、cell/sampleは32 bits、faceは0–3。
bit fieldは重ならず、各用途のstream番号は衝突しない。上限を超えるcell/sampleは拒否する。
等重み初期ロードでは同じセルの種に共通の丸め乱数を使い、同じ期待数の種の個数をそろえる。
既存の粒子/位置/境界源streamは変えず、未使用domain 0を追加した。
異なるstreamを使うことは、任意の分布・長時間PICについて統計的独立性を証明するものではない。

浮動小数への変換は `((bits >> 12) + 0.5) * 2^-52`。
52-bit格子の中点を使うので厳密に `(0,1)` に入り、`log(0)` や上端1を避けられる。
正規分布はcacheを持たないBox–Mullerで、標準libraryごとに実装が異なる
`std::normal_distribution` は使わない。整数列の再現性と、libm・場solverを含む
浮動小数計算全体のbitwise再現性は区別する。

## 2026-11-09: 境界源と流束速度

流入・光電子・熱電子の標本生成を面単位で並列化した。面の stream key は従来どおり
`(seed, cell_id, face, step)`。worker は位置・速度・出生時刻だけを作り、完了後に
セル・面・粒子種・出生順で ID、粒子配列、表面電荷、観測量、エネルギー台帳を更新する。
`-verify_hybrid` は1 threadの順方向と指定thread数の逆方向生成を比較し、
出生位置・速度・残り時間・ID・RNG状態・台帳のbit一致を検査する。

法線速度は `v>0` で `v exp(-(v-mean)^2/(2 sigma^2))` に比例する流束分布を保つ。
`mean=0` は Rayleigh 逆変換、`mean>0` は Gaussian と shifted Rayleigh の混合棄却法を使い、
60回の erfc 二分探索を除いた。`mean<0` の既存 Gamma-envelope 法と冷たい流入は維持する。
正の `a=mean/sigma` では、質量 `a sqrt(2 pi)` の全 Gaussian と質量1の shifted Rayleigh を提案する。
Gaussian は `x>0` で `min(x/a,1)` の確率で受理する。両成分の受理密度の和は
`x exp(-(x-a)^2/2)` に厳密に比例するため、旧 inverse-CDF と同じ目標分布になる。

旧 sampler と独立streamで各100万標本、8組の mean/sigma を比較した two-sample KS 検査は
全て `D<0.0035`、最大 `D=0.001815`。閾値の同時棄却確率の保守的上限は8組合計で `8e-5` 未満。
KSは有限標本の実装検査であり、分布の同一性は上の受理密度から確認する。
異方的流入・出生時刻・面位置・出生時の半kickのmoment検査も維持する。

**同じseedでも旧 samplerとの粒子列・以後の出生数や確率過程は一致しない。**
変わるのは標本化の列で、分布や保存則ではない。PCG recurrence、stream割当、保存するRNG状態の形式と
`random_algorithm` 名は変えない。旧checkpointを読めるが、再開後の新しい標本から新samplerを使う。
測定条件・数値差は[性能記録](performance.md)を参照する。

## メモリと checkpoint

本家 `pcg64` は128-bit状態とstream情報を持つ。粒子に常駐させるのは
`std::array<uint64_t,2>` の状態16 bytesだけで、streamは粒子IDから復元する。
旧SplitMixの状態8 bytesに対して粒子当たり8 bytes増えるが、32-byteの本家engineを
粒子ごとに保存する場合より16 bytes少ない。粒子移送と負荷分散でも2語の状態を一緒に運ぶ。

[random.hpp](../include/plasmasim/random.hpp) の薄いadapterだけが、
固定したupstreamのprotected `state_` を2語との間で読み書きする。
漸化式・seed処理・出力変換は本家のまま。公式のstream入出力演算子と同じ状態を保存することを
テストする。objectのbyte列や128-bit型のメモリ配置をdiskへ直接コピーしない。

現行HDF5は **schema v2**。

- `/run/schema_step_flags`: 6要素の先頭が2。
- `/configuration/random_algorithm`: UTF-8 bytesの
  `pcg64-xsl-rr-128-64/streams-v1`。乱数方式とstream割当を識別する。
- `/particles/random_state`: `[Nparticles, 2]`、little-endian uint64。
  各行は `[state_low64, state_high64]`。
- seed、粒子ID、セル出生カウンタ、保存stepは従来どおり保存する。

MPI/thread数を変えて再開できる。方式名、schema、乱数配列の形状が違えば停止する。
旧v1はSplitMix64なのでPCG64として読み替えない。旧計算を同じ乱数列で継続するには
旧実行ファイルを使う。幾何・材料・境界だけを使った新規PCG64計算は可能。

```bash
# 計算ノード上の例。旧粒子・表面電荷・時刻は取り込まず新規に初期化する。
OMP_NUM_THREADS=4 mpiexec -n 2 ./build-pcg/plasmasim \
  -mesh_state runs/old/state_00000020.h5 -ppc 8 -steps 100 -output runs/new_pcg
```

## 検証

2026-11-07、KUDPC SysC、Intel 2023.2 / Intel MPI、PETSc 3.22.4、parallel HDF5 1.12.2。
ビルドはjob3685269。job3685270で以下が成功した。

- 本家のseed=42、stream=54の既知出力と完全一致。
- 同梱した本家 `check-pcg64.cpp` の全出力が本家のexpected fileと完全一致。
- nativeとemulated 128-bit演算の両方で10,000出力を本家engineと照合。
- 128-bit stateの両語、上位bitが立つstream、公式text serialization、保存後4,096出力の一致。
- 最大cell/sample/step/particle IDを含むstreamの重複がないこと、範囲外の拒否。
- 動的OpenMP schedulingでも同じ粒子の乱数状態が一致。uniformの両端、正規分布の有限性。

1×1 / 2×4 / 4×2で `-verify`、`-verify_extensions`、`-verify_hybrid` の全9組が成功。
流束・速度分布・放出/反射確率・電荷収支の既存試験も通過し、旧乱数列の個数への一致は要求しない。
CLI比較はjob3685290で、粒子ID・128-bit乱数状態・出生カウンタは完全一致を要求した。

- 流入・放出・磁場を含む12 step: 残存11,155粒子。
  2×1と2×4の全比較量が完全一致。4×2、rank数を変えたrestart、mesh再利用も一致。
- 全周期3種・9,216粒子: 2×4 / 4×2 / 1×4 restartが一致。
- matrix-free自由空間: 2×4 → 4×2 restartが一致。
- 旧v1・異なる方式名・1語に欠損したstateを拒否し、旧形式からのmesh再利用を検査。
  schema検査はjobs3685298–3685303。旧v1 fixtureはv2ファイルから作った検査専用の
  schemaで、旧乱数列の継続として扱っていない。

記録: [ログ抜粋](results/pcg_test_summary.txt)、[流入ケース](results/pcg_driven.json)、
[周期境界](results/pcg_periodic.json)、[自由空間](results/pcg_free_restart.json)、
[source checksum](results/pcg_source_sha256.txt)。
以前のES/hybrid性能表はPCG64移行前のsourceに対する測定である。
今回の短い検証は、任意のrank数・長時間の確率過程でbitwise一致を保証するものではない。

再実行は現在のsourceを `build-pcg` へビルドしてから行う。

```bash
# ログイン側controller。内部で全payloadを計算ノードへ送る。
bash scripts/check_pcg_kudpc.sh gr20001c runs/new_pcg
```
