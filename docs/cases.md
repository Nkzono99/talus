# 物理単位のケース TOML

`plasmasim case.toml`（または `plasmasim -case case.toml`）が TOML を直接読む。
BEACH の `[[mesh.parts]]`、粒子種の distribution/sampling/inflow、単位接尾辞を採用した。
EMSES と同様に positional input、`-o` 出力先、自由記述 `[memo]` と入力コピーを使える。
既存 `.opts` の既定値・物理モデル・時間積分は変えない。
全パラメータは単一の C++ registry から生成した [Parameters](reference/Parameters.md) にある。

```bash
plasmasimx config init case.toml
plasmasimx lint case.toml
plasmasim case.toml -o runs/example
plasmasimx inspect runs/example
plasmasim -help solver
plasmasim --version
```

Python CLI は `pip install -e .`（Gmsh 生成も使う場合 `pip install -e '.[mesh]'`）、C++ は通常の CMake build で導入する。
`plasmasim-case` は MPI を初期化しない C++ preflight helper で、本体と同じ parser をリンクする。
PATH 上に置くか `PLASMASIM_CASE_TOOL=/path/to/plasmasim-case` を指定する。
CLI の `--binary` でも helper を選べる。`lint` は JSON Schema、C++ 型・単位・名前解決、
Gmsh の形状制約を検査し、粒子数・メモリ・出力量の概算を表示する。
概算は箱全体と最小格子幅から求める上限寄りの値で、流入・放出や前処理の fill-in を保証しない。
`inspect case.toml` は入力の解決値、`inspect runs/example` は実行時に確定した値を表示する。
`describe temperature_ev` は該当する registry 項目を表示する。

## 単位と優先順位

各ケースの先頭に `#:schema ../schemas/plasmasim.schema.json` を置く。
密度・温度を一度だけ宣言する。

```toml
[normalization]
number_density_cm3 = 5.0 # number_density_m3 と排他
temperature_ev = 10.0
[run]
dt_s = 1.0e-7 # dt は 1/omega_pe 単位。両方の指定は禁止
steps = 20    # end_time または end_time_s と排他
```

`L0 = sqrt(eps0*T0/(n0*e))`、`t0 = sqrt(eps0*me/(n0*e²))`、`v0 = L0/t0`。
長さ `_m`、時間 `_s`、温度 `_ev`、密度 `_cm3` / `_m3`、速度 `_m_s`、
電位 `_v`、磁場 `_t`、電流密度 `_a_m2`、電荷 `_c`、体積 `_m3` を使う。
値に `"10 eV"` のような単位文字列は書かない。`number_density=5` のような未定義キーはエラー。
無接尾辞の `dt`, `temperature`, `density`, `drift_velocity`, `photo_flux`, `weight` は
明示的な規格化入力として残す。物理形と規格化形は同一ケースで併記できない。
`mass_me` と `mass_amu` も排他。質量 amu は 1.66053906660e-27 kg。

優先順位は **built-in default < case TOML < -options_file < CLI**。
case を使うときはコマンドの並び順にかかわらず CLI が勝つ。複数 options file は後のものが勝つ。
case を使わない旧 invocation は PETSc の従来の読み方を維持する。
未知キーは `[memo]` と `[solver.petsc]` を除いて拒否する。
solver passthrough の未知・モード不適合 option は従来の unused-option audit が拒否する。
`run.allow_unused_options=true` はこの audit の従来の明示的な緩和であり、TOML の未知キーは緩和しない。

`run.end_time[_s]` と `output.interval[_s]`, `output.checkpoint_interval[_s]`,
`output.ema.interval[_s]` は case の dt の整数倍で指定する。
それぞれ `steps`, `every`, `checkpoint_every`, `ema.every` に変換する。
時間形式を使った case に CLI で dt を上書きする場合、step 数・周期も必要に応じて上書きする。
`output.ema.tau[_s]` は連続時間の時定数、`start[_s]` は平均開始時刻。

## 粒子・表面・reservoir

```toml
[[particles.species]]
name = "electron"
charge_e = -1.0
mass_me = 1.0
[particles.species.distribution]
number_density_cm3 = 5.0
temperature_ev = [10.0, 10.0, 10.0] # 等方なら scalar も可
drift_velocity_m_s = [0.0, 0.0, -400000.0]
[particles.species.sampling]
ppc = 3
particles_per_reference_volume = 64
reference_volume_m3 = 1.0
[particles.species.inflow]
surfaces = ["top"]
number_density_cm3 = 5.0
[particles.reservoir.top]
potential_v = 0.0
mode = "fixed_flux"
```

`weight` は n0 L0³ 単位、`weight_particles` は代表する実粒子数。
または基準密度での `particles_per_reference_volume` と `reference_volume[_m3]` を指定する。
体積を省略すると L0³。導出重みは `Vref_normalized / particles_per_reference_volume`。
この二方式は排他。`ppc` は既存の初期ロード方式の値であり、指定した非零 weight が優先する。

表面名は mesh の境界名または部品名を使う。境界名の既定は `bottom`, `top`, `sides`。
部品なしの旧 slab には `interface` がある。TOML には内部タグ番号を書かない。
`mesh.boundaries` で境界名、`mesh.boundary_models` で `fixed` / `wall` / `open` を選ぶ。
周期性は `domain.periodic_axes=["x","y"]`、または既存 `particles.boundary.periodic=[1,1,0]`。
両方を指定しない。Kuhn と Gmsh の地形では x/y の周期を使う。

```toml
[materials.regolith.emission]
species = "photoelectron"
current_density_a_m2 = 4.5e-6
temperature_ev = 2.2
sun_direction = [0.0, 0.0, -1.0] # 光子の進行方向
[surfaces]
shadowing = true
shadow_samples = 65
[surfaces.ground.emission]
current_density_a_m2 = 4.5e-6
```

部品の `material="regolith"` は named material の表面則を継承する。
`surfaces.<部品名>` はその値を局所上書きする。emission の粒子種は `name` で参照する。
すべての誘電体の比誘電率は `fields.epsilon_r` で共通。
現行ソルバーの誘電体界面は共通 tag 30 なので、異なる名前の insulator に矛盾した表面則は指定できない。
conductor のタグは部品順に 100 から割り当てる。`fields.floating_surfaces` に名前を指定する。
`fields.floating.<name>.charge_c` が初期自由電荷。
pit / trench / step / crater は ground を削る・盛る部品なので、その表面名も ground のタグを参照する。

## mesh の共通スキーマ

従来の terrain / objects の独立 TOML 入力はケースの `[domain]` / `[mesh]` に統合した。
Python generator のスクリプト入口は残るが、読むファイルは同じケーススキーマである。
`domain.box_min[_m]`, `box_max[_m]` は3成分。地形の地表は z=0。
`mesh.mode` は `auto` / `slab` / `kuhn` / `gmsh`。
`mesh.file` または CLI `-mesh FILE.msh` が生成を上書きする。
TOML 内の mesh/OBJ/restart/cache の相対パスはケース相対。CLI パスと output.dir は実行ディレクトリ相対。

全ての部品は `[[mesh.parts]]` で指定する。
共通キーは `name`, `kind`, `generator`, `surface_model`, `material`。
`generator="auto"|"gmsh"|"builtin"` を指定する。`mesh.mode="auto"` では、
sphere/ellipsoid、軸平行 cylinder/box と平坦な ground の組合せを C++ 内の builtin で生成する。
回転 box/cylinder は稜線を保つため auto が gmsh を選び、理由を記録する。
OBJ、boulder、曲面地形、または pit/trench/step/crater と単純物体の併用は gmsh。
`mesh.mode="gmsh"` またはいずれかの部品の `generator="gmsh"` は gmsh を選ぶ。
この場合に別の部品で builtin を強制すると矛盾エラーになる。
auto で builtin を選んだ場面でも、builtin が事前検査で受け付けない場合（bounding box の重なり、背景格子が `max_tets` を超えるなど）は gmsh に切り替え、理由を記録する。
部品で `generator="builtin"` を明示した場合は切り替えずにエラーで止まる。
物体なしの既存 slab/Kuhn 選択は変わらない。実際の方式と選択理由は
`case.resolved.toml` の `generator_used`, `generator_reason` に記録する。
CLI/ケースの mesh ファイルや restart による上書きも記録する。

| kind | 主要キー | 現版の方式 |
|---|---|---|
| slab | n, surface_amplitude[_m], grading, dielectric | 既存分散 slab |
| ground | surface_model | 地表 z=0、domain.box_min.z まで地下 |
| rectangular_pit / trench | center[_m] 2成分, size[_m] 2成分, depth[_m] | Kuhn / Gmsh |
| step | center[_m] 2成分, size[_m] 2成分, height[_m]（負も可） | Kuhn / Gmsh |
| crater | center[_m], radius[_m], depth[_m], rim_height[_m], rim_width[_m] | Gmsh |
| cylindrical_pit | center[_m], radius[_m], depth[_m], rim_radius[_m] | Gmsh |
| boulder | center[_m] 2成分, radius[_m] または radii[_m], burial_fraction, contact_depth[_m], on | Gmsh 地形 |
| sphere | center[_m] 3成分, radius[_m] | builtin / Gmsh |
| ellipsoid | center[_m] 3成分, radii[_m] | builtin / Gmsh |
| cylinder | center[_m] 3成分, radius[_m], height[_m] | builtin / Gmsh |
| box | center[_m] 3成分, size[_m] 3成分 | builtin / Gmsh |
| obj | path, center[_m], scale, rotation | Gmsh |

単純物体の `rotation=[rx,ry,rz]` は度、x→y→z の順。`scale` は3成分。
物体別 `surface_size[_m]` も使える。insulator は両側を共有面で接続し、
conductor/wall の内部は穴にする。誘電体の material=2 / 界面 tag=30 と導体の名前・タグは共通スキーマ通り。
地形への埋設・接続には boulder / obj と `on` も使える。

### builtin の保証と制限

rank 0 で3次元の局所八分木格子を生成する。通常の直方体には6個の Kuhn tetra、
粗密遷移部には共有面を細分化して中心へ結ぶ tetra を使う。
球・楕円体と地面の点接触では BCC の地面 cap を使い、接触付近の角度を保つ。
解析面と辺の交点、近接格子点の snapping、両側共通の面対角線で界面を作る。
全 tetra の正体積、内部面の2個共有と反対向き、全二面角 **5度以上175度以下** を出力前に検査する。
これは生成ごとの実測保証であり、任意の入力で必ず成功するという保証ではない。
不合格なら停止して格子幅の縮小か gmsh を案内する。生成順は rank 数に依存せず、既存の distribute を使う。
外箱と z=0 の地面は厳密に平面。周期 x/y の相対する面は同じ分割を持つ。

物体ごとの `surface_size` と地面の `mesh.surface_size` を使い、解析面までのユークリッド距離 d に対して
`min(bulk_size, surface_size + slope * max(0, d-distance_min))` の最小値で細分化する。
`slope=min((bulk_size-surface_size)/(distance_max-distance_min), growth-1)`。
したがって Threshold の線形区間は gmsh と同じ指定で、さらに勾配を制限する。
gmsh の通常の Distance/Threshold にはこの `growth` 制限がないため、急な指定では builtin の細かい領域が広くなる。
`growth=1` は最小サイズで一様細分化となる。
セル内で細かい物体を見逃さないよう、中心距離からセルの外接球半径を引いた下限距離を用いる。
長辺が1.45倍のサイズ場を超えるセルを二分し、隣接セルの段数差を1以下にする。
サイズ指定は最終三角形の辺長そのものではなく目標長で、二分による量子化、snapping、遷移要素による差がある。
gmsh の標本化 Distance に対して builtin は解析距離を使う。

16×16×160 m、平坦地面と半径1 mの球（球面0.1 m、地面0.5 m）の同一 SysB 測定：

| bulk_size [m] | builtin tetra | gmsh tetra | 比 | builtin 球面平均辺長 [m] | gmsh 球面平均辺長 [m] |
|---|---:|---:|---:|---:|---:|
| 0.5 | 1,424,842 | 1,684,170 | 0.846 | 0.0693 | 0.0991 |
| 1.0 | 560,454 | 283,418 | 1.977 | 0.0666 | 0.1006 |

旧実装の軸投影帯（それぞれ約2412万・1287万要素）は使わない。
地面から離れると接線方向も粗くなる。`max_tets` は背景格子と切断後の双方に適用し、既定500万。
`dx`, `z_grading`, `solid_growth`, `grid_in_metres` は既存 Kuhn 経路用で、builtin の調整には使わない。

box の各回転角が90度の整数倍の場合、全ての面・稜線・角を制約面として保存する。
検証した0.4×0.3×0.35の箱の面積・体積誤差は倍精度の丸め誤差程度。
軸平行 cylinder は cap を正確な平面として保存し、rim の頂点を円（異方 scale では楕円）上に置く。
円弧自体は直線辺の近似で、面積・体積誤差はほぼ2次で収束する。
回転 box/cylinder は auto で gmsh を選ぶ。`generator="builtin"` を明示すると丸まった稜線のまま生成し、
`generator_reason` に `edges are rounded` と記録する。稜線の面積・距離誤差は通常1次程度。
キャッシュ版は `plasmasim-builtin-v2`。既存 gmsh / Kuhn の版と生成処理は変更しない。

物体は箱内に収まり、互いの軸平行 bounding box に隙間を持つ必要がある。
埋設、多物体接触、交差する bounding box は gmsh を使う。
制約面を含む初期直方体の極端な縦横比、近接面、粗すぎる分解能では品質検査が拒否する場合がある。
cylinder の rim に隣接する両側の分割を揃えるため、側面の切断は cap 外にも延長する。
材料は cap 間だけに置くが、同じ柱方向の別物体が切断支持域に入ると gmsh が必要な場合がある。
接地面は地下側にも同一の切断を適用して適合性を保つ。接地導体の下面の相手材質は誘電体でもよい。
分解能不足で消える物体、近接面、品質不合格は成功として返さない。

Kuhn は **rank 0 で RawMesh を生成し、既存 distribute に渡す**。
`dx[_m]`, `bulk_size[_m]`, `z_grading`, `fine_height[_m]`, `growth`, `solid_growth` を指定する。
通常は feature wall を dx 格子点に合わせる。`insert_feature_nodes=true` は C3 の半格子壁を挿入する。
`grid_in_metres=true` は C3 の生成順を再現する比較用指定。長さを `_m` で入力し、normalization を宣言する。
`max_tets` の既定上限は500万。大規模な root 生成のメモリ上限は利用者側で見積もる。
三角形の列挙順は map により変わるが節点・tet 順序・タグは Python の Kuhn と一致する。
C3 ファイルで省略されていた界面 tag 30 は明示的に出力する（既存 reader の推論結果と同じ）。

## Gmsh cache と KUDPC

cache key は canonical な規格化 domain/mesh、generator version、参照 OBJ の内容から SHA256 を計算する。
`mesh.cache` の既定はケース相対 `.plasmasim-mesh-cache`。
MPI binary は `<cache>/<key>.msh` を読み、存在しなければ正確な `plasmasimx mesh '/absolute/case.toml'` を表示して停止する。
MPI job 内から Python は呼ばない。`plasmasimx mesh` は既存 cache を再生成しない。

通常の二段階実行:

```bash
plasmasimx mesh case.toml
mpiexec -n 4 plasmasim case.toml
```

KUDPC では、1 本の batch job の中で生成と計算を続けて行う。
batch script 自体は計算ノード上の 1 process で動くので、`plasmasimx mesh` は `srun` を付けずに書く（生成は 1 回だけ）。
MPI の実行だけを `srun` で起動する。SysB gr20001b の例（入力・binary・cache は共有ストレージ、
`plasmasimx` は `pip install -e '.[mesh]'` した Python 環境のもの）:

```bash
# login: SLURM_CONF=/etc/slurm/sysB/slurm.conf sbatch case.batch.sh
#!/bin/bash
#SBATCH -p gr20001b
#SBATCH -t 1:00:00
#SBATCH --rsc p=56:t=1:c=1
source /path/to/plasmasim/scripts/kudpc_env.sh
source /path/to/venv/bin/activate
export SLURM_CONF=/etc/slurm/slurm.conf
plasmasimx mesh /shared/case.toml   # cache にあれば何もしない
srun --mpi=pmi2 plasmasim /shared/case.toml -o /shared/runs/example
```

Kuhn/slab は本体の中で生成するので `plasmasimx mesh` の行は不要。

## solver と記録・restart

`[solver]` は prefix なしの Poisson KSP/PC を設定する。
`ksp_type`, `pc_type`, `ksp_rtol`, `ksp_atol`, `ksp_max_it`, `ksp_initial_guess_nonzero`,
`pc_gamg_threshold`, `direct_max_dofs`, `bem_max_faces`, `bem_matrix_free` を型付きで指定できる。
`direct_max_dofs=0` は従来と同じ無制限、正値は LU/Cholesky の自由度上限。
`[solver.exterior]` は prefix `exterior_` の FEM-BEM 結合 KSP（既定 GMRES / PCNONE）を設定する。
`solver.exterior.ksp_gmres_restart` も使える。
`[solver.petsc]` は leading dash なしの PETSc option 名と string/number/bool の値を受け付ける。
型付きキーと同一 option の重複指定はエラー。未使用 option の audit は維持する。

毎回 `case.resolved.toml` に規格化値、変換可能な物理値、最終 source、case SHA256、mesh SHA256、名前とタグを出力する。
case 使用時は元入力を `case.input.toml` にコピーする。`run_config.txt` と `physics.opts` は従来通り。
生成 Kuhn は節点・tet・タグの canonical 内容 hash、外部 mesh はファイル内容 hash。
分散 slab は各 rank の実際の cell 座標・接続・材料・境界タグを SHA256 にし、その列を再び hash にする。
この hash は MPI 分割にも依存する。`mesh_hash_kind` で `raw-mesh-v1`、`distributed-cells-v1`、`file-sha256` を区別する。
Python `plasmasim.open()` は resolved normalization から Units を復元する。

restart の物理パラメータ凍結は維持する。元の完全なケースを再指定せず、`run.restart` と
許可された output/EMA/solver の上書きだけを含む小さなケースを用意する。
正規化情報だけの再指定は可能。元の normalization を使えば Python 解析も同じ単位になる。

## 再現例

`cases/cavity_paper.toml`: 16×16×128 m、regolith 30 m、PE なし。
`cases/cavity_emses.toml`: 16×16×160 m、regolith 50 m、PE なし。
`cases/cavity_emses_pe.toml`: EMSES 箱と 4.5 µA/m²、2.2 eV の光電子。
基準は n0=5 cm⁻³、T0=10 eV。C3 の macro weight を比較のため明示する。
既存 verification 用の `.opts` は保持する。
