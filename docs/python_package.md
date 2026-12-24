# Python での解析

`talus` package は、出力先の directory か `state_*.h5` を読み、断面、分布、時系列を取り出して図にする。コマンドは `talusx`。
Python 3.10 以上、NumPy、h5py、Matplotlib、Pillow を使う。

```bash
python -m pip install -e .          # repository の一番上で
talusx --help
```

C++ のソルバーは含まない。計算した後の解析だけなら MPI も要らない。

## 読む

```python
import talus

run = talus.open("runs/example")
run.config, run.summary                       # 設定とまとめ
run.timeseries.columns                        # diagnostics.csv
run.surface_ledger, run.reservoir, run.sheath, run.load_balance

state = run.states[-1]                        # 最後の state
state = run.states.by_step[20]                # step 20 の state
state.phi.values                              # 節点の電位
state.E.values                                # セルの電場
state.phi.at([[.1, .2, .3]])                  # 任意の点の電位。領域の外は NaN
```

- 表（CSV）は列名で NumPy の配列を取り出せる。`table.select(tag=30, species=0)` で行を選ぶ
- 場と粒子は、使うときに初めて読む。`state.inventory()` は、読まずに配列の名前と形だけを返す
- 続けて再開した計算は、`talus.open(["runs/first", "runs/second"])` のように順に渡すと 1 つにつながる。重なる step は後の計算の値を使う
- `talus.open("state_00000020.h5")` は、その state だけを開く

## 場

```python
section = state.slice(axis="y", value=.5)                 # 断面。origin=..., normal=... で任意の平面
fig, ax = section.plot()
fig.savefig("slice.png")

line = state.line([.5, .5, 0], [.5, .5, 1], n=201)        # 線分に沿った値
line.plot()[0].savefig("profile.png")

state.horizontal_average([.1, .3, .5], material=1)        # 高さごとの面積平均（プラズマだけ）
```

電位は四面体の中で一次関数、電場は四面体ごとに一定である。断面は、四面体を平面で切った形の上で値を取るので、格子への補間はしない。
周期の箱では、`section.plot(mesh=state.mesh, images=1)` で隣の像も並べられる。

## 粒子

```python
electrons = state.particles(species="electron", max_particles=100000)
electrons.plot(kind="velocity")[0].savefig("velocity.png")
electrons.plot(kind="density", mesh=state.mesh, bins=16)[0].savefig("density.png")

for chunk in state.iter_particles(species=0, fields=("id", "velocity")):
    ...                                                   # 大きな計算では分けて読む
```

`max_particles` は、全体から等間隔に間引く。粒子の重みがそろっていない計算では、間引かずに使う。

## 表面

```python
ground = state.surface.select(30)                         # タグで選ぶ
ground["sigma"], ground["normal_electric_flux"], ground["lit_fraction"]
state.surface.integrated_charge(tag=12)
state.floating                                            # 浮遊導体の電荷と電位
run.surface_history(30)                                   # surface.csv から求めた電流と電荷の時系列
```

配列の意味は [outputs.md](outputs.md#state-の-hdf5)、時間平均の読み方は [averaging.md](averaging.md#使う) にある。

## 物理単位にする

`[normalization]` のあるケースから計算した結果は、基準の値が `case.resolved.toml` に残り、`run.units` で換算できる。無いときは基準を渡す。

```python
run = talus.open("runs/example", density_m3=5e6, electron_temperature_eV=10)
run.states[-1].slice(axis="y", value=.5).plot(units=run.units)

units = talus.Units(density_m3=5e6, electron_temperature_eV=10)
units.to_si([0, 1, 2], "length")
units.from_si(100.0, "potential")
```

量の名前は `length`、`time`、`velocity`、`potential`、`electric_field`、`charge`、`surface_charge_density`、`current`、`current_density`、`energy`。
`density` は m⁻³、`number_flux` は m⁻² s⁻¹、`weight` は実粒子の数、`species_charge` は e の倍数、`particle_energy` は粒子 1 個のエネルギーになる。

## talusx

```bash
talusx info runs/example -o info.png
talusx timeseries runs/example --columns q_plasma,q_surface,field_energy -o history.png
talusx timeseries runs/example --table floating -o floating.png
talusx slice runs/example --axis y --value .5 --field phi -o slice.png
talusx slice runs/example --axis z --field Ez --images 1 -o periodic.png
talusx profile runs/example --start .5,.5,0 --end .5,.5,1 -o line.png
talusx profile runs/example --mean --samples 21 -o mean.png
talusx surface runs/example --tag 30 --field normal_electric_flux --top -o surface.png
talusx surface runs/example --tag 30 --history -o currents.png
talusx particles runs/example --species 0 --kind phase --max-particles 10000 -o phase.png
talusx animate runs/example --axis y --field phi -o slice.gif
talusx compare runs/rank1 runs/rank4 --atol 1e-9 --rtol 1e-8 --json compare.json
```

- `--step N` か `--index N` で state を選ぶ。既定は最後
- `--si --density-m3 5e6 --temperature-ev 10` で、図の値と軸を物理単位にする
- `surface` と `animate` の `--tag` を省くと 30、無ければ浮遊導体、それも無ければ全部の表面を使う
- `animate` は全部のコマで同じ色の範囲を使う。`--every` でコマを間引ける。MP4 には ffmpeg が要る
- `compare` は 2 つの state を ID で並べて比べる。整数、ID、乱数の状態は完全一致、実数は `|差| ≤ atol + rtol·|基準|` で判定し、終了の値は一致 0、不一致 1、入力の誤り 2

ケースを扱う `config init`、`lint`、`inspect`、`describe`、`mesh` は [cases.md](cases.md#計算の前に確かめる) にある。

PyVista を入れてあれば、`state.to_pyvista()` で三次元の表示に渡せる。
