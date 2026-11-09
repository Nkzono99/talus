# 表面収支・consistent flux・等重み初期ロード

各runは `surface.csv` とHDF5の `/surface` に表面診断を保存する。
対象はプラズマセルに接する非周期物理面（10,11,20,30,50）。界面30はプラズマ側だけを数える。
電荷、電位、時間は [規格化単位](design.md) を使う。電流は規格化電荷/時間である。

## タグ・粒子種ごとのCSV

各完了step（初期状態を含む）、タグ、speciesの組ごとに1行。
先頭列は `step,time,tag,species,history_complete`。
イベント `absorbed,reflected,secondary,photo,thermal,escaped,injected` のそれぞれについて、
`<event>_count`, `<event>_charge` はそのstepのマクロ粒子数と符号付き粒子電荷、
`<event>_count_total`, `<event>_charge_total` は累積値。
反射回数は衝突回数で、同じ粒子が1stepに複数回反射すれば複数回数える。
二次電子は放出された種へ記録する。`escaped` はreservoir/open境界から外へ出た粒子、
`injected` はreservoirから入った粒子である。

全タグ・種について足すと、初期電荷がQ0の通常のrunでは次が成り立つ。

```text
Q_surface + Q_electrode = Q_absorbed - Q_secondary - Q_photo - Q_thermal
Q_external = Q_injected - Q_escaped
Q_plasma + Q_absorbed - Q_secondary - Q_photo - Q_thermal + Q_escaped = Q0 + Q_injected
```

放出電子のchargeは負で、表面への寄与では符号を反転する。
反射電荷は移動電荷ではなく、反射した粒子の電荷の記録。浮動小数点の総和順序による
丸め差を除き、既存の全体収支と一致する。

## HDF5 schema

run schema v2/PCG64は維持し、`/surface/schema=[1,Nspecies,7,history_complete]`
で追加schemaを識別する。Fは面数、Sは種数。パスはすべて `/surface/` 以下。

| dataset | 形状 | 定義 |
|---|---|---|
| `id`, `cell_id`, `tag`, `area` | F | `id=4*Morton_cell_order+local_face`、生成時セルID、タグ、面積 |
| `points`, `connectivity` | 3F×3, F×3 | 面ごとに複製した頂点座標と接続 |
| `node_dof` | 3F | pointsと同順の代数節点ID。周期同一視・重複に注意 |
| `charge`, `sigma` | F | 節点負荷から再構成した面電荷・面平均密度（下記） |
| `potential` | F | 面の3節点電位の算術平均 |
| `normal_electric`, `normal_electric_raw` | F | 同値。既存の `-E_cell·outward_plasma` |
| `normal_electric_flux` | F | lumped consistent fluxの3節点平均 |
| `normal_electric_filtered` | F | 1回フィルタ後の3節点平均。無効時はfluxと同値 |
| `node_area`, `node_sigma` | 3F | 全表面の節点lumped面積、節点負荷/lumped面積 |
| `node_normal_electric_flux`, `node_normal_electric_filtered` | 3F | 節点consistent fluxとフィルタ値 |
| `total_count`, `step_count` | F×(7S) | uint64。列はspecies優先、次にCSVと同順の7イベント |
| `total_charge`, `step_charge` | F×(7S) | 同順の符号付き粒子電荷 |
| `absorbed_charge`, `emitted_charge` | F×S | 現在の窓内の吸収/全放出の積分電荷 |
| `absorbed_current_average`, `emitted_current_average` | F×S | 上記電荷/積算時間。面積で割ると電流密度 |
| `potential_integral`, `normal_electric_{raw,flux,filtered}_integral` | F | 値×時間の積算 |
| `potential_average`, `normal_electric_{raw,flux,filtered}_average` | F | 積算/積算時間 |
| `window` | 3 | 窓開始時刻、積算時間、最後のsample時刻 |
| `average_valid` | 1 | 平均が有効なら1。無効時の平均配列は0 |

S=1のF×S datasetはHDF5上で1次元になり、readerがF×Sへ整形する。
`/configuration/surface_options=[average_start,reset_every,filter]` も保存する。
`/cells/surface_offset` は各Mortonセルの先頭面行、`/cells/plasma_load` は表面電荷を除く
プラズマ体積RHS。後者は再開直後のflux診断と負荷分散に使う。
`/cells/surface_load` は引き続きPoissonへ加える実際の面→節点負荷であり、変更しない。

## consistent flux

プラズマ領域の要素だけで、節点ごとに次を計算する。

```text
F_i = sum(c in plasma) [-V_c grad(N_i)·E_c - b_volume,c,i]
A_i = sum(f in plasma boundary, i in f) area_f/3
E_n,i = F_i/A_i
```

`b_volume` は粒子体積電荷と、有効なら一様中和背景を含む。誘電体要素と表面シート負荷を
除くことが界面で重要。法線は固体/外側からプラズマへ向き、領域外向きEとは逆符号。
Dirichlet行を消去した行列は使わず、要素勾配から未消去のプラズマ側残差を組み立てる。
追加の線形solveはなく、pusherの `Field::electric` も変えない。
周期DOFとMPI境界の節点和はPETScで集約する。

`-surface_flux_filter true` は `diag(A)^(-1) M_surface E_n` を1回適用する。
三角形の質量行列は `area/12 * [[2,1,1],[1,2,1],[1,1,2]]`。既定はfalse。
full mass逆行列のsolveは行わない。不規則面の雑音を減らせるが、構造格子で必ず精度を
上げるとは限らない。稜・タグ交点では1節点に複数の法線が集まり、接する全表面の
面積平均フラックスとなる。個々の面法線への一意なベクトル再構成ではない。
フィルタも共有節点を介してタグをまたぐ。精度評価ではこの制限に注意する。

## 面電荷

`Q_i=sum(surface_load at node i)`、`sigma_i=Q_i/A_i`、
`sigma_f=(sigma_i+sigma_j+sigma_k)/3`、`charge_f=area_f*sigma_f` と定義する。
全物理面（電極/open面を含む）をlumpingの支持とし、タグ交点では隣接タグへ表示上の
電荷が分配される。**タグの実際の電流収支にはCSV台帳を使う。**
電極へ渡った電荷自体はQ_electrodeにありQ_iには含めない。
全face電荷の和は全node電荷の和に一致し、節点和を保つ面負荷の変化に対して診断も
不変になる。これによりPoissonが見ない面負荷成分のrandom walkを表示しない。
VTKのcharge/sigma_meanにも同じ定義を使う。

## 時間窓とrestart

例: `-surface_average_start 0.2 -surface_average_reset_every 0.5 -surface_flux_filter true`。
startの既定は-1（平均なし）、指定時は0以上。reset_everyは同じ規格化時間の周期で、
既定0（リセットなし）、0以上。正の周期はstartの指定が必要。NaN/Inf・範囲外・再開時の
上書きは起動時に拒否する。平均なしでも吸収/放出の積分電荷をrun開始から記録する。

平均は完了stepの電位・電場を右端矩形則で積分する。窓境界をまたぐstepは重なる時間だけ
重み付けし、電荷も同じ割合で配分する（step内電流一定という**暫定**規約。
個々の衝突時刻の積分ではない）。リセット時刻ちょうどの出力は終了した窓を表示し、
次のstepで新窓を開く。累積イベント数・電荷はリセットしない。速い時間変化ではdtを収束確認する。

台帳・直前step値・積分・時刻・設定をcheckpointし、動的再分割にも移送する。
再開には従来どおり新しい出力ディレクトリを使う。新CSVの先頭行はcheckpointの時刻・
直前step値・累積値を再現し、その後を継続する。連結時はこの重複1stepを除く。
古いv2 checkpointには履歴がないため `history_complete=0` とし、再開時刻から積算する。
物理粒子・表面負荷・全体収支はそのまま再開する。

## 初期ロード

既定は `-init_weight equal`。種sごとに正の `-species_<k>_weight` があればそれを使い、
0/省略時は `w_s=n_s V_plasma/(N_plasma_cells*ppc_s)` とする。
ppcは体積全体に対するセル平均であり、セルの個数は
`floor(n_s V_c/w_s)+Bernoulli(frac(n_s V_c/w_s))` となる。
ppc=0またはdensity=0の種は初期粒子なし。密度0の放出専用種には明示weightを推奨する。
体積和はlong doubleで集約し、整数に丸め誤差程度近い期待数は整数へそろえる。

抽選はglobal cell IDとseedによる専用PCG64 streamで、rank/threadに依存しない。
同じセルの種には共通の丸め乱数を使い、期待数が同じ電子・イオンの個数をそろえる。
同じsample番号の位置も共有する。weightとchargeも中性な組は初期節点電荷を打ち消す。
異なる密度・明示weightでは丸めによる小さな総電荷があり得るため、全周期系では従来どおり
中性条件または明示中和背景が必要。

`-init_weight volume` は従来のセル当たりppcと `weight=n_s V_c/ppc_s` に戻す。
このmodeでは明示weightは流入・放出用。古いcheckpointはvolumeとして読み、既存粒子の
weightは再計算しない。新規runの既定変更によりPICの数値署名は変わる。

初期ロードのrank/thread不変性と、時間発展中の出生ID割当は別に検証する。
A2時点では二次放出の到着順により2粒子のIDが入れ替わったが、Task Bで表面イベントまでの
移送を完了しparent ID順に出生counterを消費するよう変更した。新生ID/RNG streamは
到着順に依存しない。過去のSEE計算からの署名変更と、場の丸め差による将来の衝突の変化は
[出生順序の仕様](performance.md)を参照。

## NumPy reader

並行作業中の `scripts/` を変更しないため、readerは `tools/surface_observables.py` に置いた。

```python
from tools.surface_observables import load_surface, load_series
s = load_surface("runs/demo/state_00000100.h5")
series = load_series("runs/first/surface.csv", "runs/restart/surface.csv")
phi = s["potential"][s["tag"] == 30]
current = s["net_current_average"][s["tag"] == 30]  # (face, species)
```

CLI: `python tools/surface_observables.py state.h5 --csv surface.csv --npz surface.npz`。
依存はNumPy/h5py。矛盾する重複restart行はreaderが拒否する。
KUDPCでは解析のサイズに応じて計算ノード上で実行する。
