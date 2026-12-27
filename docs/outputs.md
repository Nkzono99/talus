# 出力と再開

出力先は `-o DIR`（`output.dir`）。前の計算の結果がある directory には書かずに止まるので、計算ごとに分ける。

| file | 中身 |
|---|---|
| `diagnostics.csv` | step ごとの粒子数、電荷とエネルギーの収支、Poisson の反復と残差、計算時間 |
| `surface.csv` | step ごと、表面と粒子種ごとの、吸収・反射・放出・流出入 |
| `state_00000040.h5`、`.xdmf` | 場、粒子、表面。ParaView では `.xdmf` を開く。`.h5` から再開できる |
| `summary.txt` | 計算全体のまとめ。rank と thread の数、イベント数、段階ごとの時間、メモリ |
| `load_balance.csv` | 担当を分け直した前後の偏り、移した量、時間 |
| `reservoir.csv` | 流入の密度を合わせるとき（[reservoirs.md](reservoirs.md#密度を合わせる)） |
| `sheath.csv`、`sheath_spectrum.csv` | 上端を外側のシースにつなぐとき（[下](#sheathcsv)） |
| `phases.csv` | `output.phase_every` を付けたとき。段階ごとの時間（[performance.md](performance.md#時間の内訳を見る)） |
| `case.input.toml`、`case.resolved.toml` | 渡したケースと、既定値・換算後の値・格子の作り方・ハッシュ |
| `run_config.txt`、`physics.opts` | 実行の設定と物理の設定、起動時の検査の値 |

| キー（`[output]`） | 既定 | 意味 |
|---|---|---|
| `every` / `interval[_s]` | 最終 step だけ | state を書く間隔 |
| `checkpoint_every` / `checkpoint_interval[_s]` | なし | 再開のための `.h5` を追加で書く間隔 |
| `format` | `hdf5` | `hdf5`、`vtk`、`both`、`none` |

`vtk` は `field_*.pvtu`、`surface_*.pvtp`、粒子の CSV を書く。再開には使えない。`none` は state を書かない（時間だけを測るとき）。

大きな file を書かずに、計算中の値を別のプログラムで処理することもできる（[data_export.md](data_export.md)）。

値はすべて規格化した単位で書かれる（[cases.md](cases.md#単位)）。物理単位には Python の package で換算できる。

### CSV の書き出し

CSV は rank 0 の裏のスレッドが書き、計算はディスクを待たない（共有ディスクの書き込みは数秒止まることがある）。
1 つの step の行は、全 rank の値が揃う次の step の終わりに渡し、ディスクが応えればすぐ、混んでいれば後でまとめて file に入る。
state を書く前と計算の終わりには、それまでの行を書き終えるのを待つ。計算が誤りで止まったときは、最後に終えた step の行が無い。
書き込みに失敗すると、file 名を出して止まる。

### load_balance.csv

担当を調べるたびに 1 行。`work_before` と `work_after` は、最も忙しい rank の仕事と平均の比で、`particles_*` は粒子数の比である。
仕事は、計算の途中では前に調べてから働いた時間、最初の行と `balance.measured = false` では見積もった仕事量で、移した後の値は見込みである。

## sheath.csv

上端を外側のシースにつなぐ計算（[reservoirs.md](reservoirs.md#上端を外側のシースにつなぐ)）で、最初の状態と、更新ごとの 1 行を書く。

| 列 | 意味 |
|---|---|
| `action` | `initial`（最初の状態）、`delayed`（`update_start_step` の前）、`combined`（E と J に合わせて動かした）、`held`（帯電を待って電位を保った）、`gated`（合う解が無く、電位を保って待った）、`zero_current`（J = 0 の解にした）、`kept`（前の状態のまま） |
| `type` | 外側の解の型 |
| `potential`、`potential_change` | 面の電位（未擾乱の太陽風が 0）と、動かした量 |
| `field_above`、`field_below` | 外側の解の、面での電場と、箱の中から測った電場の移動平均。上向きが正 |
| `path_minimum`、`edge_potential` | 面より上で最も低い電位。`crossflow` と `rarefaction` のシースの端の電位 |
| `electron_barrier` | 面で法線方向のエネルギーがこれより小さい電子は戻る |
| `electron_density` | 上流の電子の密度。`zhao` では準中性から決まる |
| `electron_flux`、`replaced_flux`、`ion_flux` | 入れる電子（`presheath` の置き換え分は別の列）とイオンの、単位面積・時間あたりの個数 |
| `outflow`、`escape_flux`、`return_flux`、`current` | 外側の解が使った上向きの電子、そのうち逃げる分と戻る分、正味の電流 |
| `observed_outflow`、`observed_energy` | この間に面へ来た電子の流束と、法線方向のエネルギーの平均 |
| `sigma_field`、`sigma_current`、`chi_field`、`chi_current` | 雑音の大きさと、それで割った食い違い |
| `target_potential`、`chi2`、`scan_expansions` | 観測に最も近い解の電位と χ²、探す範囲を広げた回数 |
| `escaped_*`、`returned_*` | 面から消えた、面で戻ったマクロ粒子の数 |

`sheath_spectrum.csv` は、同じ間に面へ来た電子の流束を、法線方向のエネルギーの区間ごとに書く。流束が 0 の区間は省く。

## diagnostics.csv

| 列 | 意味 |
|---|---|
| `particles` | マクロ粒子の数 |
| `q_plasma` | プラズマの電荷 |
| `q_surface` | 誘電体、壁、浮遊導体の電荷の合計 |
| `q_electrode` | 固定電位の面が吸収した電荷と、誘電体の中を通って抜けた電荷の累積。電極に誘導される電荷ではない |
| `q_external` | 外から入った電荷 − 出た電荷の累積。帯電の倍率で余分に蓄えた分も入る |
| `charge_defect` | `q_plasma + q_surface + q_electrode − q_external − 最初の電荷`。丸めの範囲を超えたら計算は止まる |
| `kinetic_energy`、`field_energy` | 粒子の運動エネルギー、場のエネルギー |
| `absorbed_kinetic_energy`、`external_energy`、`emitted_energy`、`reflection_heat` | 吸収、流出入、放出、反射の損失の累積 |
| `ksp_iterations`、`poisson_relative_residual` | Poisson の反復の回数と、解いた後に測った残差 |
| `solve_seconds`、`drift_seconds` | Poisson にかかった時間と、流入・放出、粒子の移動、電荷の割り付けにかかった時間。前の step の最後の加速も、粒子の移動に入る。最も長い rank の値 |
| `surface_hops`、`surface_slides`、`sliding_heat` | 電場で壁に引き戻された粒子の回数と、失ったエネルギー（[design.md](design.md#壁に引き戻される粒子)） |
| `floating_<タグ>_charge`、`floating_<タグ>_potential` | 浮遊導体ごとの電荷と電位 |
| `weight_*` | 粒子の分割と併合（[weight_control.md](weight_control.md)） |

電極の電源がした仕事と誘電体の内部のエネルギーは記録しないので、エネルギーの列だけで収支は閉じない。

## surface.csv

step、表面のタグ、粒子種の組ごとに 1 行。次の 7 つの出来事について、その step の個数と電荷（`<名前>_count`、`<名前>_charge`）と、累積（`_total` が付く）を書く。

| 名前 | 出来事 |
|---|---|
| `absorbed`、`reflected` | 吸収、反射（1 step に何度も跳ねれば、その回数） |
| `secondary`、`photo`、`thermal` | 二次電子、光電子、熱電子の放出 |
| `escaped`、`injected` | 境界から出た、入った |

電荷には粒子の符号が付く。電子の放出は負の電荷で記録され、表面には逆の符号が残る。表面への電流は「吸収 − 放出」を時間で割って求める。
**電流は、下の HDF5 の面電荷の変化ではなく、この表から求める。** 面電荷は表示のために節点で均した値である。

## state の HDF5

| group | 中身 |
|---|---|
| `/configuration`、`/run` | 設定、step、時刻、累積の収支、完了の印 |
| `/cells` | 四面体の形、接続、材料、電場 |
| `/nodes` | 節点の座標と電位。導電率があるときは、電流で誘電体の各節点に移った電荷 `conducted_charge`（面では `sigma`、`charge` にも入る） |
| `/particles` | ID、種、セル、位置、速度、重み、乱数の状態 |
| `/surface` | プラズマに接する面 |
| `/averages` | 指数平均（[averaging.md](averaging.md)） |

`/surface` の主な配列は次のとおり。面ごとに 1 行で、F は面の数、S は種の数。

| 配列 | 形 | 意味 |
|---|---|---|
| `tag`、`area`、`points`、`connectivity` | F、F、3F×3、F×3 | タグ、面積、形 |
| `sigma`、`charge` | F | 面電荷密度と面の電荷。節点の電荷を面積で均した値 |
| `potential` | F | 3 節点の電位の平均 |
| `normal_electric_raw` | F | 面に接する四面体の法線電場 |
| `normal_electric_flux` | F | 弱形式の残差から求めた法線電場（[design.md](design.md#表面の電場)）。ふつうはこちらを使う。誘電体にだけ接する導体の面では `normal_electric_raw` と同じ |
| `normal_electric_filtered` | F | `output.surface_flux_filter = true` のとき、隣の面と 1 回均した値 |
| `lit_fraction` | F | 光が当たっている割合 |
| `total_count`、`total_charge`、`step_count`、`step_charge` | F×7S | 7 つの出来事の個数と電荷（種ごとに、上の表の順） |
| `absorbed_charge`、`emitted_charge` | F×S | 平均の窓の中で吸収・放出した電荷 |
| `*_average` | F か F×S | 窓平均。`average_valid` が 1 のときだけ有効 |

電場の法線は、固体からプラズマに向く。異なる表面が接する縁では、均した値が両方にまたがる。

保存は、すべての rank が書き終えてから `.tmp` を正式な名前に変える。途中で止まった計算が残した `.tmp` は使わない。

## 再開

```bash
mpiexec -n 2 talus -restart runs/first/state_00000100.h5 -steps 400 -o runs/second
```

- 形、物理の設定、`dt`、乱数の状態は state から読むので、元のケースは渡さない。`-steps` は通算の step 数（省略すると保存した step + 20）
- 1 rank なら、続きは止めなかった計算とビット単位で同じになる。複数の rank では、丸めの程度の差から始まる（[design.md](design.md#乱数と再現性)）。rank 数や thread 数を変えてもよい
- 変えられるのは、出力、平均（`surface_average_*`、`ema`、`surface_flux_filter`）、解法、負荷分散、帯電の倍率（`-surface_charging_factor`）。ほかを変えようとすると止まる
- 新しい CSV の最初の行は、再開した時点の値である
- ケースで書くなら、`run.restart` と、変えてよいキーだけの小さいケースにする。`dt` は state から来るので、`end_time` や `interval` ではなく step 数で書く

続けて実行した directory は、Python では `talus.open(["runs/first", "runs/second"])` で 1 つの計算として読める。

## 起動時の警告

刻みと格子の目安を、標準出力と `run_config.txt` に種ごとに書く。警告が出ても計算は続く。
警告が出なくても、加熱の見積もり `heating_over_run_plasma`（箱全体）と `heating_over_run_surface`（表面の近く）は `run_config.txt` に残る。

| 警告 | 条件 | 意味 |
|---|---|---|
| `speed * dt / h_min > 0.3` | 熱速度かドリフトで 1 step に進む距離が、最小のセルの高さの 0.3 倍を超える | 表面の近くの軌道が粗い。`dt` を半分にして比べる |
| `expected macro particles … < 1` | 表面の最小のセルに入る粒子の期待値が 1 未満 | 表面の密度と電場の揺らぎが大きい。時間平均を使うか、粒子を増やす |
| `self field exceeds 10%` | 粒子 1 個が作る電場が、シースの電場の目安の 1 割を超える | 1 個の重みが大きすぎる |
| `may heat up numerically` | 計算の終わりまで箱の中（または表面の近く）に居続けた粒子の温度が、数値的に 10 % より多く上がる見積もり | `dt` を小さくするか、粒子を増やす（[validation.md](validation.md#数値的な加熱と自己力)） |
| `self energy … exceeds 5%` | 粒子 1 個が自分の電荷で細かいセルから押し戻されるエネルギーが、温度の 5 % を超える | 粒子を増やす |
| `Debye length at the emitting surface` | 放出した電子のデバイ長が、放出する面のセルの平均の幅より小さい | 表面の格子を細かくする |

最小のセルは形の合わせ目にできる小さい四面体で決まることが多く、平均のセルよりかなり厳しい値になる。警告の有無ではなく、`dt`・格子・粒子数を変えた比較で判断する。

## 計算が止まるとき

次の場合は、続けずにエラーで止まる。

- 電荷の収支が許容を超えた、Poisson が収束しなかった
- 粒子の行き先のセルが見つからなかった
- 使われない option や、知らないキーがある
- 格子がつながっていない、外側の面に番号が無い、固定電位が食い違う
- NaN や無限大が入力か state に入っていた
- 箱が原点から遠すぎて、座標の丸めがセルの大きさに近い（形を原点の近くに移す）

止まるまでの CSV の行は残る。ただし計算ノードが落ちたときと、別の rank のエラーで止まったときは、直前の数行が残らないことがある（[CSV の書き出し](#csv-の書き出し)）。
