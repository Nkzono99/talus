# ケースの書き方

計算の条件は 1 つの TOML file に書く。物理単位でも、規格化した単位でも書ける。

```bash
talusx config init case.toml                 # 雛形を作る
talusx lint case.toml                        # 計算の前に確かめる
mpiexec -n 4 talus -case case.toml -o runs/example
```

この文書は全体の書き方を説明する。個々のキーは [reference/Parameters.md](reference/Parameters.md)、
形は [geometry.md](geometry.md)、プラズマと表面は [plasma.md](plasma.md)・[reservoirs.md](reservoirs.md)・[surfaces.md](surfaces.md) にある。

## 例

平らな地面と、その 1 m 上に浮く半径 1 m の誘電体の球に、上から太陽風と光を当てる。2 rank で 1 分かからずに終わる粗い計算である。

```toml
#:schema https://raw.githubusercontent.com/Nkzono99/talus/main/schemas/talus.schema.json
[normalization]                       # 規格化の基準。物理単位の値はここから換算される
number_density_cm3 = 5.0
temperature_ev = 10.0

[run]
dt = 0.02                             # 1/ω_pe 単位
steps = 200

[domain]                              # 地表は z = 0
box_min_m = [0.0, 0.0, -5.0]
box_max_m = [8.0, 8.0, 20.0]
periodic_axes = ["x", "y"]

[mesh]                                # 省略すれば、幅はデバイ長と形から決まる
surface_size_m = 0.5                  # 表面の近くの格子幅
bulk_size_m = 1.5                     # 離れた所の格子幅
distance_max_m = 5.0                  # ここまでに bulk_size へ広げる

[[mesh.parts]]
kind = "ground"
name = "regolith"
epsilon_r = 4.0

[[mesh.parts]]
kind = "sphere"
name = "ball"
center_m = [4.0, 4.0, 2.0]
radius_m = 1.0
epsilon_r = 7.5

[[particles.species]]
name = "electron"
charge_e = -1.0
mass_me = 1.0
[particles.species.distribution]      # 初期に置く粒子の分布
number_density_cm3 = 5.0
temperature_ev = 10.0
drift_velocity_m_s = [0.0, 0.0, -4.0e5]
[particles.species.sampling]
ppc = 8                               # 四面体あたりの平均の個数
[particles.species.inflow]
surfaces = ["top"]                    # 上面から同じ分布で入れ続ける

[[particles.species]]
name = "ion"
charge_e = 1.0
mass_me = 1836.15
[particles.species.distribution]
number_density_cm3 = 5.0
temperature_ev = 10.0
drift_velocity_m_s = [0.0, 0.0, -4.0e5]
[particles.species.sampling]
ppc = 8
[particles.species.inflow]
surfaces = ["top"]

[[particles.species]]
name = "photoelectron"                # 初期には置かず、表面から出す
charge_e = -1.0
mass_me = 1.0
[particles.species.distribution]
number_density_cm3 = 0.0
[particles.species.sampling]
ppc = 0
weight_particles = 2.0e4              # 1 個が代表する実粒子の数

[surfaces.regolith.emission]
species = "photoelectron"
sun_direction = [0.0, 0.0, -1.0]      # 光が進む向き
current_density_a_m2 = 4.5e-6
temperature_ev = 2.2

[output]
every = 100
```

| 部分 | 書くこと | 詳しい説明 |
|---|---|---|
| `[normalization]` | 基準の密度と温度 | この文書の「単位」 |
| `[run]` | 刻み、step 数、乱数の種、再開 | [outputs.md](outputs.md#再開) |
| `[domain]`、`[mesh]`、`[[mesh.parts]]` | 箱、格子の細かさ、形 | [geometry.md](geometry.md) |
| `[fields]` | 誘電率、導電率、電極の電位、磁場、浮遊導体、自由空間 | [plasma.md](plasma.md)、[surfaces.md](surfaces.md) |
| `[[particles.species]]` | 粒子種ごとの分布、個数、流入 | [plasma.md](plasma.md)、[reservoirs.md](reservoirs.md) |
| `[materials.<名前>]`、`[surfaces.<名前>]` | 反射と放出 | [surfaces.md](surfaces.md) |
| `[output]` | 保存の間隔、平均 | [outputs.md](outputs.md)、[averaging.md](averaging.md) |
| `[export]` | 計算中に別のプログラムへ送る量と、受け取る外部の電場・磁場 | [data_export.md](data_export.md) |
| `[solver]`、`[balance]` | Poisson の解法、負荷分散 | [performance.md](performance.md) |
| `[memo]` | 自由な記述。計算には使わない | |

`cases/` には、縦穴（`cavity_*.toml`）、流入と放出（`driven_charging.toml`）、電気を通す地面（`leaky_ground.toml`）、周期境界、自由空間境界、地形と物体（`geometry/`）の例がある。

## 単位

長さはデバイ長、時間はプラズマ周波数で規格化して計算する。基準は `[normalization]` の密度 n0 と電子温度 T0 で決まる。

| 量 | 基準 |
|---|---|
| 長さ | L0 = √(ε0 T0 / (n0 e²)) |
| 時間 | t0 = √(ε0 me / (n0 e²)) = 1/ω_pe |
| 速度 | v0 = L0/t0 |
| 電位 | φ0 = T0/e |
| 電荷、面電荷密度 | Q0 = e n0 L0³、σ0 = e n0 L0 |
| 数流束、磁場 | n0 v0、me/(e t0) |
| 導電率、表面の導電率 | ε0/t0、ε0 L0/t0 |

物理単位で書くときは、キーに接尾辞を付ける。接尾辞の無いキーは規格化した値である。

| 接尾辞 | 量 | 接尾辞 | 量 |
|---|---|---|---|
| `_m` | 長さ | `_v` | 電位 |
| `_s` | 時間 | `_t` | 磁場 |
| `_ev` | 温度、エネルギー | `_a_m2` | 電流密度 |
| `_cm3`、`_m3` | 密度（体積は `_m3`） | `_c` | 電荷 |
| `_m_s` | 速度 | `_me`、`_amu` | 質量 |
| `_s_m` | 導電率 [S/m] | `_siemens` | 表面の導電率 [S] |

- 同じ量を両方の形で書くとエラーになる（`dt` と `dt_s` など）
- `"10 eV"` のような文字列は使えない。定義に無いキーもエラーになる
- `run.end_time`（`steps` の代わり）、`output.interval`、`output.checkpoint_interval`、`output.ema.interval` は時間で書ける。`dt` の整数倍にする

粒子 1 個が代表する数は、次のどれか 1 つで決める。

| キー（`particles.species.sampling`） | 意味 |
|---|---|
| `ppc` | 四面体あたりの平均の個数から自動で決める |
| `weight_particles`、`weight` | 代表する実粒子の数、または n0 L0³ を単位にした値 |
| `particles_per_reference_volume` と `reference_volume_m3` | 基準の密度・基準の体積にいくつ置くか |

## 表面の名前

反射、放出、流入、浮遊導体の設定は、表面を名前で指す。

- 箱の面は `bottom`、`top`、`sides`。`mesh.boundaries` で変えられる
- 部品の表面は、その部品の `name`。穴やクレーターは地面の一部なので、地面の名前を使う
- `[[mesh.parts]]` の無い組込の格子では、誘電体の表面は `interface`

部品に `material = "regolith"` と書くと `[materials.regolith]` の表面の性質を引き継ぎ、`[surfaces.<部品の名前>]` に書いた値がそれを上書きする。

内部では表面を番号（タグ）で区別する。出力の CSV や HDF5、option 名に出てくるのはこの番号である。
違う名前が同じ番号になることもある（誘電体の表面はすべて 30、開いた面はすべて 50）。設定は番号ごとに効くので、
`domain.boundary = "open"` の箱では、流入の `surfaces = ["top"]` は 6 面すべてからの流入になる。

| タグ | 表面 |
|---|---|
| 10、11 | 下と上の固定電位の面 |
| 20 | 絶縁した壁（粒子を鏡面反射する） |
| 30 | 誘電体の表面。すべての誘電体で共通 |
| 50 | 開いた面（粒子が出ていく） |
| 100 から | 導体の部品。書いた順 |

**誘電体の表面は 1 つのタグにまとまるので、反射と放出は誘電体ごとに変えられない。** 1 つの部品に書いた性質がすべての誘電体に効く
（上の例では、`regolith` に書いた光電子は球からも出る）。部品ごとに違う値を書くとエラーになる。誘電率は部品ごとに変えられる（[geometry.md](geometry.md#材料)）。

## コマンドラインでの上書き

各キーには、対応する option がある（一覧の左の列）。優先順位は、高いほうから

1. コマンドラインの option
2. `-options_file` の file（複数あれば後のもの）
3. ケース
4. 既定値

である。

```bash
mpiexec -n 4 talus -case case.toml -steps 1000 -species_0_ppc 16 -o runs/ppc16
```

時間で書いたキー（`dt_s`、`end_time` など）のあるケースで `-dt` を上書きするときは、step 数と間隔も一緒に上書きする。
TOML の中の path はケースの file から、コマンドラインの path と `output.dir` は実行した場所から数える。

規格化した値だけを option で並べる形式（`cases/*.opts`、`-options_file`）でも計算できる。

## 計算の前に確かめる

| コマンド | 分かること |
|---|---|
| `talusx lint case.toml` | キー、型、単位、名前、形の誤り、部品どうしの重なりと接触。要素数・粒子数・メモリ・出力の量の目安 |
| `talusx inspect case.toml` | 解決した値と、その出どころ |
| `talusx describe temperature_ev` | キーの説明。`talus -help solver` でも引ける |
| `talusx mesh case.toml` | Gmsh の格子を先に作る（[geometry.md](geometry.md#gmsh-の格子を先に作る)） |

`talusx` は、本体と同じ読み取りをする `talus-case` を呼ぶ。build の出力先を `PATH` に入れるか、`TALUS_CASE_TOOL=/path/to/talus-case` か `--binary` で指す。
目安は箱の大きさと最小の格子幅から出した上限寄りの値で、流入や放出で増える粒子は含まない。

つづりの誤りは起動時にも見つかる。使われなかった option があれば計算を始めずに止まる。共通の option file を使い回すときだけ、
`run.allow_unused_options = true` で警告に変えられる。

## Poisson 方程式の解法

既定は CG と代数的多重格子で、相対残差 1e-11 まで解く。複数の rank では組込の解法を、1 rank では PETSc を使う（[design.md](design.md#電位)）。
`[solver]` で設定する。`ksp_rtol`、`ksp_atol`、`ksp_max_it`、`ksp_initial_guess_nonzero` はどちらにも効き、ほかは PETSc の反復法の設定である。
組込の解法に効かない設定は、計算の始めに `NOTE` で名前を出す。

```toml
[solver]
ksp_rtol = 1e-8                       # 長い計算向け。既定は 1e-11
pc_gamg_threshold = 0.02              # 1 rank のとき
[solver.petsc]                        # PETSc の option を、先頭の - を除いた名前で書く
pc_gamg_aggressive_coarsening = 2
```

自由空間境界を使う計算は、`[solver.exterior]` の FGMRES と多重格子の前処理で解く。速くする設定は [performance.md](performance.md) にまとめてある。
