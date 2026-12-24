# 出力と再開

出力先は `-o DIR`。前の実行の結果がある directory には書かないので、実行ごとに分ける。

| file | 中身 |
|---|---|
| `diagnostics.csv` | step ごとの粒子数、電荷とエネルギーの収支、Poisson の反復と残差、計算時間。捕捉反射の累積（`surface_hops`、`surface_slides`、`sliding_heat`）。浮遊導体があれば、物体ごとの電荷と電位（`floating_<tag>_charge`、`floating_<tag>_potential`） |
| `surface.csv` | 面のタグと粒子種ごとの電流など（[surface_observables.md](surface_observables.md)） |
| `state_00000040.h5`、`.xdmf` | 場、粒子、表面。ParaView では `.xdmf` を開く。`.h5` は再開にも使う |
| `summary.txt` | 実行全体のまとめ。rank と thread の数、イベント数、段階ごとの時間、メモリ |
| `load_balance.csv` | 負荷を分け直す前後の偏り、移した量、時間（[load_balancing.md](load_balancing.md)） |
| `phases.csv` | `-phase_every N` を付けたとき。段階ごとの時間（[performance.md](performance.md#段階ごとの時間)） |
| `reservoir.csv` | 密度フィードバックを使うとき（[reservoirs.md](reservoirs.md)） |
| `case.input.toml`、`case.resolved.toml` | 渡したケースと、既定値を埋めたケース |
| `run_config.txt`、`physics.opts` | 実行の設定と物理の設定 |

`-output_format` で形式を選ぶ。

| 値 | 書くもの |
|---|---|
| `hdf5`（既定） | `state_*.h5` と `.xdmf` |
| `vtk` | `field_*.pvtu`、誘電体と浮遊導体の表面 `surface_*.pvtp`、rank ごとの粒子の CSV。rank ごとの `.vtu`・`.vtp` は親の file と同じ場所に置く。再開には使えない |
| `both` | 両方 |
| `none` | state を書かない（時間だけを測るとき）。`-checkpoint_every` の保存は残る |

## 表面の量の読み方

- `sigma`（VTK では `sigma_mean`）は、面で平均した電荷密度で、見るための値。誘電体の場の計算は、粒子が当たった位置から面の 3 節点へ配った電荷を使う
- 浮遊導体は、物体ごとに全電荷を保つ。面密度は、解いた電位から求める
- `/surface/lit_fraction` は、光電子を出す面のうち光が当たっている割合

## 再開

```bash
mpiexec -n 2 ./build/talus -restart runs/driven_charging/state_00000100.h5 -steps 400 -output runs/driven_resume
```

- 物理の設定は state から読むので、元のケースは渡さない。`-steps` は通算の step 数
- 同じ rank 数なら、続きはビット単位で同じになる。rank 数を変えると、始める前に負荷を分け直し、差は丸めの程度になる
- 途中で変えられるのは、solver、平均、表面の診断、出力の設定（[weight_control.md](weight_control.md)）と、
  帯電の倍率 `-surface_charging_factor`（[es_extensions.md](es_extensions.md)）
- 表面と粒子を引き継がず、格子だけを使い直すなら `-mesh_state FILE`（[hybrid_parallel.md](hybrid_parallel.md)）
- 乱数を PCG64 に替える前（schema v1）の state からは再開できない（[random_numbers.md](random_numbers.md)）
