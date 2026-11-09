# 場・表面量・粒子モーメントの指数平均

細分化した表面近傍では、1セルの瞬時粒子数が0である時間が長い。
`-ema_tau T` を正にすると、単一run内で指数移動平均（EMA）を蓄積する。
粒子の分割とは異なり、時間を隔てた標本を利用する。電場・粒子軌道・乱数列へのフィードバックはない。

| オプション | 既定値 | 定義 |
|---|---:|---|
| `-ema_tau T` | 0 | 規格化時間での時定数。0は無効、負値・非有限値は拒否 |
| `-ema_start t0` | 0 | 標本を採用し始める完了stepの時刻。非負有限値 |
| `-ema_every K` | 1 | K完了stepごとに場と粒子モーメントを標本化。正整数 |

初期時刻の状態は標本に含めない。新規runは `step % K == 0` かつ `time >= t0` で更新する。
開始時刻がstep境界と一致しない場合は、終了時刻がt0以上のstepから採用する。
保存stepが更新stepでなければ、平均は直前の更新時刻の値を保持する。
`last_update_time` とcheckpointの時刻は区別する。未更新の面電荷は次の更新まで保存する。
更新間隔 `Δ=K dt` に対して

```
α = -expm1(-Δ/T) = 1-exp(-Δ/T)
S ← (1-α) S + α x
W ← (1-α) W + α       (初期 S=W=0)
表示値 = S/W           (W>0)
```

したがって `W=1-Π(1-α)`。定数入力は最初の更新からその定数になる（浮動小数点の丸め差を除く）。
初期値0への偏りを除去する補正であり、定常状態への到達を保証する補正ではない。
`W=0` は未標本で、HDF5の表示配列は0、Pythonでは平均値の利用を明示エラーにする。

## 平均する量

- 節点電位phi、セル電場E。
- 各物理境界面のsigmaと、A2の**非フィルタ**consistent-flux法による法線電場。
  表面節点のlumping、法線、浮遊導体sigmaの定義は [A2](surface_observables.md) と同じ。
  残差の計算はEMA更新時だけ行う。`-surface_flux_filter` はEMAへ適用しない。
- 各面・各speciesの符号付き吸収/放出電荷流束。A2の `step_charge` を**毎step**積算し、
  更新時に標本区間の長さと面積で割る。放出はsecondary+photo+thermalの合計。
  電子の吸収・放出はいずれも負。表面への正味電荷流束は「吸収−放出」。
  面を通らないstepを間引いて衝突を失うことはない。
- 各セル・各speciesの数密度、平均速度3成分、対角温度3成分。

粒子の追加走査を避け、電荷depositの同じ粒子ループで
`M0=Σw/V`, `M1d=Σwv_d/V`, `M2d=Σwv_d²/V` を計算する。
**速度はdrift終了後・最終Verlet kick前のdeposit時点の速度**である。
HDF5 `/particles/velocity` は最終kick後なので、加速場中では瞬時の速度と一致しない。
この時間配置は暫定の診断上の選択で、最終kick後の速度分布を必要とする解析では注意する。

それぞれの未補正EMA和を `S0,S1,S2` として、
`n=S0/W`, `u_d=S1d/S0`, `T_d=m max(0,S2d/S0-u_d²)` とする。
温度は規格化エネルギー単位（SI表示ではeV）。瞬時温度の平均ではなく、
時間内の流速変動も含む分布の中心二次モーメントである。空セルも密度0の標本として含める。
`S0=0` の速度/温度は0であり、温度を解釈する際は密度も確認する。
`max(0,...)` は丸めによる負の分散を切る処理。

## 時定数と更新間隔の選び方

プラズマ振動を抑えて帯電の推移を残すには、目安として
`2π/ω_pe << T << τ_charge` が成立する範囲を探す。
`τ_charge` は実runの電位・電流履歴から見積もる。両時間尺度が分離していなければ、
平滑化と過渡の時間分解能を同時に満たせないので複数のTで比較する。
Tは平均に残る記憶の尺度であり、経過時間Tだけで初期過渡が消えるわけではない。
過渡を除外したければ `-ema_start` を使う。

`K dt` は解像したい変動周期とTに比べて十分短くする。Kを増やすと残差・モーメント計算を間引けるが、
場と粒子モーメントは区間平均ではなく間引いた瞬時標本なのでaliasingが起こり得る。
吸収/放出流束だけは区間のイベントをすべて含む。
同じ粒子の連続step標本には相関があるため、独立標本数はstep数ではない。
不確かさは複数seed、block平均や自己相関の評価で別途確認する。

## checkpointとA2窓平均

未補正のS、W、更新時刻、更新位相、未更新区間の電荷と長さを保存する。
同設定なら再開時に二重標本化せず継続する。同rank（1→1）はbit一致、rank数変更はMPI集約の丸め差を許容する。
セルと面の履歴は再分割で担当セルと一緒に移る。節点履歴は固定したfield DOFの担当rankに残る。

再開時は `-ema_tau` / `-ema_start` / `-ema_every` のみ診断overrideとして変更可能。
値を変更すると旧EMAと未更新電荷を破棄し、実効開始は `max(再開時刻, ema_start)`、
更新位相は再開stepからKstepごとにリセットする。同じ値を指定するだけでは破棄しない。
平均のない旧checkpointも読み込める。旧checkpointでtauを指定すると再開時点から新規に蓄積する。

A2の `-surface_average_start` / `-surface_average_reset_every` は引き続き独立に使える。
その有限窓・等時間重み平均と、指数的に過去を減衰させるEMAは別の量で、
`/surface/*_average` と `/averages/*` を混同しない。EMAリセットはA2の窓や累積台帳を消さない。

## HDF5 schema v1

tau>0の状態に `/averages` を追加する。全配列は規格化単位。

| dataset | 内容/形状 |
|---|---|
| `schema`, `species_count` | 各1要素の整数。schema=1 |
| `tau`, `start`, `every`, `W`, `last_update_time` | 各1要素。everyは整数 |
| `effective_start`, `origin_step`, `pending_time` | 実効開始、更新位相、未更新流束区間長 |
| `potential`, `cell_potential` | 補正済み節点値[Nnode]、描画用の重複頂点値[4Ncell] |
| `electric` | [Ncell,3] |
| `density` | [Ncell,Nspecies]（1種ではHDF5のwidth=1規則により1次元） |
| `velocity`, `temperature` | [Ncell,3Nspecies]、species優先・xyz順 |
| `sigma`, `normal_electric_flux`, `surface_potential` | [Nface]、既存 `/surface/id` と同じ行順 |
| `absorbed_flux`, `emitted_flux` | [Nface,Nspecies]、1種では1次元 |
| `potential_sum`, `cell_sums`, `face_sums` | 再開用の未補正和。表示量から再構成しない |

`cell_sums` はEの3成分、続いて各種の `(M0,M1xyz,M2xyz)`。
`face_sums` はsigma、E_n、吸収和[Ns]、放出和[Ns]、未更新吸収電荷[Ns]、未更新放出電荷[Ns]。
セルは既存Morton順、節点は既存field DOF順。XDMFは `phi_ema`, `E_ema`,
`density_0_ema`, `velocity_0_ema`, `temperature_0_ema`, `sigma_ema` 等を瞬時場と同じgridへ追加する。

永続セル配列は `8(3+7Ns)` bytes/cell、deposit作業領域は `56Ns` bytes/cell。
2種なら136+112=248 bytes/cell。ほかに8 bytes/owned node、
面ごとに `8(2+4Ns)` bytesとmap/vector管理領域、static面積cacheに
8 bytes/local node（浮遊導体があればもう8 bytes/local node）が必要。
境界節点に接するセルのcacheには `sizeof(size_t)` bytes/該当セルを使う。
残差計算と出力時の一時PETSc配列は別。
tau=0ではこれらの配列を確保しない。

## Python / CLI

```python
from plasmasim import State
state = State("runs/example/state_00001000.h5")
state.averages.valid
state.averages.phi
state.averages.density       # [cell, species]
state.averages.temperature   # [cell, species, xyz]
cut = state.slice(field="phi", average=True, axis="z", value=0.1)
cut_T = state.slice(field="temperature", species=0, component="z", average=True, value=0.1)
surface = state.averages.surface.select(30)
electron_flux = surface.select_species(0)["absorbed_flux"]
```

```bash
plasmasimx slice runs/example --average --field phi --axis z --value 0.1 -o phi_ema.png
plasmasimx surface runs/example --average --field sigma --tag 30 --top -o sigma_ema.png
plasmasimx surface runs/example --average --field absorbed_flux --species 0 --tag 30 --top -o j_ema.png
```

旧checkpoint、無効時、最初の更新前は `state.averages.valid=False`。
平均を指定した要求を瞬時量へ暗黙fallbackしない。`--average` と `--history` は併用不可。

検証の実行方法と統計許容値は [verification.md](verification.md) を参照。

## 検証時の費用

SysB、optimized PETSc、20step warmup後の200step。分母は両端offの平均。

| case / MPI×OMP | off先頭 / off末尾 [s] | every=1 [s] / overhead | every=10 [s] / overhead |
|---|---:|---:|---:|
| C1 cavity / 8×1 | 21.85517 / 21.89546 | 22.92271 / 4.79% | 22.02754 / 0.70% |
| 56B slab / 4×4 | 240.90990 / 241.32570 | 249.44278 / 3.45% | 242.13041 / 0.42% |

Cavityの配列capacityは253.895313 bytes/cell、56Bの実測EMA配列capacityは **253.035783 bytes/cell**。mapのnode管理領域と一時PETScベクトルを除く。
詳細な配置・raw値・検証結果は [averaging_validation.json](results/averaging_validation.json)。
