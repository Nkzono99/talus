# MPI/OpenMP と分散初期化の検証

この記録はPCG64移行前のsourceに対する測定。現行の[乱数・restart検証](random_numbers.md)は別記録。

2026-11-07、KUDPC SysC、Intel 2023.2 / Intel MPI、PETSc 3.22.4 real double、
parallel HDF5 1.12.2、Release build。計算・比較は全て gr20001c の計算ノードで実施。
対象 source は [hybrid_source_sha256.txt](results/hybrid_source_sha256.txt)。
以前の MVP / ES 拡張の測定は別版の記録であり、この変更の性能根拠とはしない。

## 正しさ

`-verify_hybrid`、既存の `-verify`、`-verify_extensions` は、MPI×OpenMP
1×1 / 2×4 / 4×2 の全9構成で成功した。
ジョブは順に 3685219–3685221、3685223/3685224/3685227、3685230/3685232/3685235。
最後に実行設定の記録と整数上限の検査を整え、3685244 で再ビルドした。
非均等な要素数となる 5×3 も 3685245 で成功。
32×1は3685263で成功。48要素・27節点の自由空間問題を含み、所有節点がゼロのrankを
含む構成でもdirectory・ring・VecScatter・KSPが動作した。
MPI のみの `PLASMASIM_OPENMP=OFF` build は 3685237、2 rank の検証は 3685240 で成功。
最終sourceでのMPIのみの再ビルドも3685265で成功した。
[ログ抜粋](results/hybrid_test_summary.txt)も保存する。

新しい suite は次を確認する。

- OpenMP の指定された全 worker が実際に処理し、worker の例外が初期 thread に届く。
- n=2/4/6 の曲面・graded 誘電体、xy 周期、xyz 周期の mesh について、従来経路と
  分散生成のセル順・節点 DOF・座標・勾配・面接続・周期移動量が完全一致する。
  自由空間タグへの変換も照合する。
- dense と matrix-free FEM–BEM に同じ非零体積電荷を与える。
  電位・要素電場の最大差は 1/2/4/5 ranks で 8e-15 未満、energy 差は 1.1e-16 以下。
  matrix-free の真の相対残差は約 2.61e-11。dense の面数制限を1にしても
  matrix-free が動作することも確認する。
- 既存の格子収束、非零 Dirichlet、界面電荷、複数面交差・反射、負荷分散、
  プラズマ振動、継続流入、各放出モデル、磁場中の軌道、周期境界、HDF5/restart を再検証。

CLI 比較は `scripts/check_hybrid_states_kudpc.sh`、解析は job 3685243。
安定 ID で全粒子を照合し、ID・乱数状態・セル出生カウンタ・物理イベント数は完全一致を
要求する。場・軌道・収支は atol=1e-9、rtol=1e-8 で照合した。

| ケース | 結果 |
|---|---|
| 流入＋光/熱/二次電子＋反射＋固定B、12 step、11,150残存粒子 | 2×1 と2×4の全比較量が完全一致。2×1と4×2の最大電場差8.84e-14 |
| 同じケースの root / 分散 mesh | 全比較量が完全一致 |
| 2×4の中間状態から4×2で継続 | 最大電場差1.05e-13、表面電荷一致 |
| HDF5 meshを新規計算に再利用 | 粒子・表面電荷一致、最大電場差3.91e-18 |
| 全周期3種、8 step、9,216粒子 | 2×4 / 4×2 / 1×4 restart が一致 |
| matrix-free 自由空間、4 step | 2×4 → 4×2 restart、最大電場差1.30e-16 |
| 旧5要素の v1 checkpoint | 2 rank 保存状態を4×2で復元。粒子・表面電荷一致、最大電場差1.08e-13 |

比較記録: [流入ケース](results/hybrid_driven.json)、[周期境界](results/hybrid_periodic.json)、
[自由空間 restart](results/hybrid_free_restart.json)、[旧 checkpoint](results/hybrid_legacy_checkpoint.json)。
ここでの一致は指定した短い試験の結果であり、任意の rank 数・長時間の確率過程について
bitwise 再現性を保証するものではない。

## 時間とメモリ

同一問題を各2回、順番に実行した。n=24、82,944四面体、15,625節点、
初期1,327,104粒子、10 step、dt=.001。初期負荷分散は有効、途中の再分割は無効。
計時は `advance_seconds`（両 Lorentz 更新・流入処理・移動・電荷配置・場 solve を含む）。
初期化・診断・最終出力はこの時間に含めない。
下表は2回の平均。RSS は全 rank のプロセス生涯 peak の合計で、同時刻の物理占有量ではない。

| MPI × OpenMP | コア数 | 10 step [s] | 合計 peak RSS [MiB] |
|---|---:|---:|---:|
| 1×1 | 1 | 8.381 | 578 |
| 1×8 | 8 | 4.667 | 592 |
| 2×4 | 8 | 3.083 | 1005 |
| 4×2 | 8 | 2.107 | 1429 |
| 8×1 | 8 | 1.541 | 2146 |

同一 MPI rank 数の1×1→1×8では時間発展全体が約1.80倍、粒子 advance/drift の区間は
約3.4倍速くなった。一方、合計8コアでは8×1が最速で、rankを減らす構成は合計RSSを抑えた。
この問題では残る直列処理と PETSc solve の割合が大きく、OpenMPだけでは8倍にはならない。
最大 rank の peak RSS は1×8で約592 MiB、8×1で約328 MiBであり、
「rankを減らせば各rankのメモリも減る」という意味ではない。

全構成で残存1,309,883粒子、誘電体吸収14,319、電極吸収2,902が一致。
最終状態も全粒子を照合した。[測定値](results/hybrid_benchmark.json)と
[大きいケースの状態比較](results/hybrid_benchmark_states.json)を保存する。
主 benchmark は jobs 3685246–3685255、1×1追加は3685257/3685258、解析は3685262。
2×4の affinity は3685261で確認し、rank間・thread間で異なる4 physical coresを使った。

## 初期化と外部境界のメモリ

粒子を置かず、初期化から最終出力までの peak RSS を比較した。一回ずつの測定である。

| 比較 | 構成 | 最大 rank peak RSS [MiB] | 合計 peak RSS [MiB] |
|---|---|---:|---:|
| n=40、384,000四面体、root生成 | 4×2 | 608 | 1401 |
| 同じmesh、分散生成 | 4×2 | 273 | 1067 |
| n=12、1,728外部三角形、dense BEM | 2×4 | 323 | 612 |
| 同じmesh、matrix-free BEM | 2×4 | 160 | 310 |

分散生成で最大rankのpeak RSSは約55%減った。メッシュ構築時間は1.180→0.845 s。
これは組込 mesh の初期化から root 集中をなくした効果で、Gmsh初回読込には適用されない。
BEM比較は jobs3685259/3685260。電荷ゼロのため GMRES の非零解反復の速度比較ではなく、
行列割当・初期化のメモリ比較である。matrix-free は求積を毎 matvec でやり直すため、
実際の多数 step の自由空間 PIC が dense より速いという根拠にはしない。

## 再現と残る制約

```bash
# ログイン側 controller。内部で毎回独立した計算ノードのMPI起動を行う。
bash scripts/check_hybrid_kudpc.sh gr20001c runs/new_hybrid_verify
bash scripts/check_hybrid_states_kudpc.sh gr20001c runs/new_hybrid_states
bash scripts/benchmark_hybrid_kudpc.sh gr20001c runs/new_hybrid_bench
bash scripts/benchmark_hybrid_extra_kudpc.sh gr20001c runs/new_hybrid_bench
```

新しい出力 prefix を使う。`build-hybrid/plasmasim` を現在のsourceからビルドしておく。
この測定は短時間・単一ノードの小規模比較。複数ノードの strong/weak scaling、
大規模非構造形状、長時間の放出・反射支配ケースは別途測定が必要。
FMM、分散Gmsh parser、通信と計算の重畳、GPU、動的AMRは未実装。
