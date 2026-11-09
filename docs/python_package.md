# Python 解析・可視化パッケージ

`plasmasim` は実行ディレクトリと HDF5 checkpoint を読み、非構造四面体の
P1 電位、セル一定電場、表面・粒子・reservoir の診断を解析する Python パッケージ。
console script は `plasmasimx`。C++ solver のビルドや実行はインストールに含まない。
Python 3.10 以上、NumPy、h5py、Matplotlib、Pillow を使用する。PyVista は任意依存。

指数平均は `state.averages`、`state.slice(field="phi", average=True)`、
`plasmasimx slice/surface --average` で選択する。粒子モーメントの時間配置、
流束の符号、schema、旧checkpointの扱いは [averaging.md](averaging.md) を参照。

```bash
python -m pip install --no-build-isolation --no-deps -e .
plasmasimx --help
python -m unittest discover -s tests/python -v
```

KUDPC ではインストール・テスト・解析・描画を計算ノードの割当内で行う。
MPI solver の checkpoint を serial h5py で読める。解析自体に MPI は必要ない。

## API

```python
import plasmasim

run = plasmasim.open("runs/example")
print(run.config, run.summary)
print(run.timeseries.columns, run.timeseries.nrows)
print(run.surface_ledger, run.reservoir, run.load_balance)
state = run.states[-1]                    # 保存位置
state = run.states.by_step[20]            # simulation step（at_step(20) も可）
print(state.time, state.mesh.cell_ids)
phi_nodes = state.phi.values              # nodes/potential の順番
E_cells = state.E.values                  # cells/id の順番
phi_points = state.phi.at([[.1, .2, .3]]) # 領域外は NaN、outside="raise" も可
section = state.slice(axis="y", value=.5)
fig, ax = section.plot()
fig.savefig("slice.png")
line = state.line([.5, .5, 0], [.5, .5, 1], n=201)
line.plot()[0].savefig("profile.png")
means = state.horizontal_average([.1, .3, .5], material=1)
body_charge = state.surface.integrated_charge(tag=12)
print(state.floating)
particles = state.particles(species="electron", max_particles=100000)
particles.plot(kind="velocity")[0].savefig("velocity.png")
particles.plot(kind="density", mesh=state.mesh, bins=16)[0].savefig("density.png")
```

`open("state_00000020.h5")` と XDMF companion を渡す形式は `State` を返す。
`state.inventory()` は dataset 名・shape・dtype だけを調べる。
`state.dataset("particles/random_state", slice(0, 100))` は明示した範囲だけを読む。
`state.validate_xdmf()` は companion の参照先・shape を確認する。
ファイルハンドルは読み取り操作ごとに閉じるため、利用者による close は不要。

`Table` は列名から NumPy 配列への mapping。`len(table)` は列数、`nrows` は行数。
`table.select(tag=30, species=0)` で行を選べる。欠けた optional CSV は空 Table。
整数の ID・counter は float に変換しない。
旧 schema 1/2 checkpoint を開ける。旧 `/surface` 欠落は
`state.surface.available == False`、floating 欠落は空 Table となる。
要求した dataset がなければパス付き `MissingDataError`。
未知の checkpoint version、未完了 checkpoint は `SchemaError`。
追加の particle dataset は列の固定順序で解釈せず、`fields=(...)` で読める。

## restart・遅延読み取り

```python
run = plasmasim.open(["runs/first", "runs/restarted"])
for chunk in run.states[-1].iter_particles(species=0, fields=("id", "velocity")):
    process(chunk)  # 既定は最大65536行のchunk。利用側で蓄積しない限りメモリは有界。
```

ディレクトリは継続順に渡す。後の `initial_step` より後の古い時系列・state を
置換し、step/tag/species の組で重複を除く。再開境界の surface.csv は完了区間の
step increment を持つ旧行を保持する（再開初期行では increment がゼロ）。
dt が不一致の chain は拒否する。互いに無関係な run を連結する機能ではない。
config/summary は後の区間を優先、`configs`/`summaries` に区間別データを保持。

Run/State の生成は粒子を読まない。mesh/field は要求時に読み込み、その State 内で
キャッシュする。states は State を必要時に作り、全時刻の場を保持しない。
`particles()` は明示的な全粒子読み込み。大規模な状態では `max_particles`、`stride`、
`fields` または `iter_particles` を使う。種の選択後の列順で等間隔に間引く。
max_particles は選択種の全レコードにまたがる上限であり、先頭だけの切り出しではない。
種を絞った上限指定では species 配列を先に chunk scan する。
subsample density は全選択粒子数/標本数で補正した推定値であり、確率標本の誤差保証はない。
重みが不均一な場合は全粒子での解析を推奨する。

## P1・幾何・表面の意味

`state.phi` は field node 上の P1 値。幾何頂点と周期同一視した field DOF を混同しない。
`mesh.points` は各セルの4頂点座標、`vertices` は幾何ID、`field_dof` は未知数への対応。
`mesh.nodes` は field node 座標。旧 checkpoint に field_dof がなければ None だが、
保存されたセル頂点電位から P1 sampling できる。
point location は AABB 階層と barycentric 座標。周期軸は既定で wrap する。
非周期領域外・内部の穴は NaN。境界上のセル一定 E は探索順の片側値となる。

slice は平面と各四面体の交点を三角形分割し、交点の P1 値を厳密評価する。
Matplotlib は頂点値を Gouraud 表示する（色の補間は colormap による表示）。
格子への再標本化は行わない。`origin=..., normal=...` の任意平面にも対応。
`section.integral/mean/areas`、horizontal_average は切断面積で積分し、
セル数や節点数の平均を使わない。水平平均は既定で plasma material=1。
particle density の分母は plasma 四面体の bin 内体積。頂点高さで分割した
切断面積を2点 Gauss 積分するため幾何的に厳密だが、多数の異なる頂点高さでは高コスト。
大きい mesh は bin 数を減らすか解析範囲を別途限定する。

表面は `state.surface.select(30)` 等で tag を選ぶ。tag/area/potential/sigma/
normal_electric_flux/各 average/lit_fraction/absorbed_charge/emitted_charge を
dataset 名で参照できる。後2つは (face,species)。`surface.averages_valid` と
`surface["window"]` を確認する。平均無効時の stored zero を有効値として図示しない。
`integrated_charge` は sum(sigma*area)。浮遊導体の全電荷は `state.floating`。

`run.surface_history(tag)` は surface.csv の signed absorbed charge から
secondary/photo/thermal の signed emitted charge を引き、時間刻み dt で割る。
net_charge_total は正味粒子付着電荷であり、初期帯電、電極誘導電荷、変位電流は含まない。
`history_complete=0` の旧 restart は全履歴がないことを示す。集計値を完全な履歴とみなさない。
floating 電位・電荷の時系列は diagnostics の floating_<tag>_* を直接使う。

periodic images は `section.plot(mesh=state.mesh, images=1)` 等で表示する。
slice は平面内の周期移動、surface は全周期軸を複製する。境界条件や値は変更しない。
`state.to_pyvista()` は PyVista 導入時だけ利用でき、未導入なら明示的 ImportError。

## SI 変換

```python
units = plasmasim.Units(density_m3=5e6, electron_temperature_eV=10)
metres = units.to_si([0, 1, 2], "length")
normalized = units.from_si(metres, "length")
run = plasmasim.open("runs/example", density_m3=5e6, electron_temperature_eV=10)
run.states[-1].slice(axis="y", value=.5).plot(units=run.units)
```

基準温度は eV。定義・定数は docs/design.md と prepare_sheath_reservoir.py と同じ。
L0=sqrt(epsilon0*T0/(n0*e)), t0=sqrt(epsilon0*me/(n0*e²)),
v0=L0/t0、phi0=T0、E0=T0/L0、Q0=e*n0*L0³、sigma0=Q0/L0²、
I0=Q0/t0、J0=I0/L0²、U0=e*T0*n0*L0³。
数量名は length/time/velocity/potential/electric_field/charge/
surface_charge_density/current/current_density/energy。
weight は物理粒子数、density は m^-3、number_flux は m^-2 s^-1 に変換する。
species_charge と particle_energy はそれぞれ e と e*T0 で、積分量とは単位係数が異なる。

lambda_D_m と密度または温度からも全単位を求められる。3つ指定した場合は
相対1e-6以内の整合性を検査する。terrain の input_mesh 隣の JSON の
lambda_D_m を自動取得できる（相対 path は run またはその親から探索）。
lambda_D_m だけでは長さのみ変換でき、温度や密度を仮定しない。
正・有限の入力を要求し、未指定の基準が必要なら説明付きエラー。

## CLI

```bash
plasmasimx info runs/example -o info.png
plasmasimx timeseries runs/example --columns q_plasma,q_surface,field_energy -o history.png
plasmasimx timeseries runs/floating --table floating -o floating.png
plasmasimx timeseries runs/reservoir --table reservoir -o reservoir.png
plasmasimx slice runs/example --axis y --value .5 --field phi -o slice.png
plasmasimx slice runs/example --axis z --field Ez --images 1 -o periodic.png
plasmasimx profile runs/example --start .5,.5,0 --end .5,.5,1 -o line.png
plasmasimx profile runs/example --mean --samples 21 -o mean.png
plasmasimx surface runs/example --tag 30 --field normal_electric_flux --top -o terrain.png
plasmasimx surface runs/example --tag 30 --history -o currents.png
plasmasimx particles runs/example --species 0 --kind phase --max-particles 10000 -o phase.png
plasmasimx animate runs/example --axis y --field phi -o slice.gif
plasmasimx animate runs/example --kind surface --tag 30 --top -o surface.gif
plasmasimx compare runs/rank1 runs/rank4 --atol 1e-9 --rtol 1e-8 --json compare.json -o compare.png
```

描画は Agg。`--step` と `--index` は排他。`--si --density-m3 5e6 --temperature-ev 10`
を付けると対応する図の値・軸・ラベルをSIへ変換する。
surface map の tag 省略時は30、なければ floating tags、それもなければ全表面。
animate の tag は明示推奨。GIF は Pillow、MP4 は ffmpeg がある場合のみ。
animation は全frameで同じ色範囲。Pillow はframeをメモリに保持するので
大規模な動画では `--every` で枚数を制限する。

compare は run の最終 state または指定 state を比較する。cell/particle/node/surface
を global ID で整列し、cell index・field DOF は参照先 ID に変換する。
整数ID・RNG・counter・configuration bytes は完全一致、浮動小数は
abs(candidate-reference)<=atol+rtol*abs(reference)、非有限は不一致。
partition、可視化専用 connectivity、MPI migration counter は比較対象外。
追加 dataset は名前で比較し、片側だけ存在する場合も不一致とする。
particle 全量比較では ID sort 配列と比較中の配列を保持する。意図的に全量であり、
`--no-particles` は明示的に検査範囲を狭める。成功0、不一致1、入力エラー2で終了する。

## 検証

unittest の合成meshは解析的な線形解、任意平面、周期、体積・面積積分、
整数ID/RNG破損、旧schema、CSV restart、単位変換を検査する。
実solver fixture は `PLASMASIM_FIXTURES=/path/to/fixtures` を指定すると有効。
画像・GIFの出力先は `PLASMASIM_FIGURES=/path/to/figures`。
未指定時は実solver integrationだけskipし、基礎テストは実行する。
fixture の作成手順と実測結果は今回の V1 REPORT.md に記録する。
