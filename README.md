# plasmasim

誘電体表面の局所帯電を調べる、**三次元・非構造四面体格子・静電 PIC の MVP**。
C++17 / MPI + OpenMP / PETSc / parallel HDF5 を使い、プラズマと誘電体内部の電位、粒子の飛翔、
界面への電荷蓄積を自己無撞着に更新する。

研究用の検証基盤であり、MPIEMSES3D の全機能を置き換える段階ではない。
継続流入、複数粒子種・ドリフト・異方的 Maxwell 分布、光電子・二次電子・熱電子、
一様固定磁場、周期境界、自由空間電位、表面反射・散乱・エネルギー損失、
並列 HDF5 と rank 数を変更できる restart を実装した。
乱数は本家PCG C++の `pcg64` を使用し、粒子ごとの128-bit状態を保存する。
境界源は面ごとの stream で並列生成し、ID と台帳は一定順序で確定する。
流束速度 sampler の更新により旧版とは乱数の消費列が変わるが、目標分布は同じ。
同じ版での thread 数・面の訪問順への非依存性と統計検証は[再現性の説明](docs/random_numbers.md)を参照。
浮遊導体は物体ごとの単一電位と全電荷拘束で扱う。
初期ロードと別の流入状態、reservoir の指定電位、密度フィードバック、
`sheath-model` の1次元解から流入設定を作る前処理に対応する。
動的 AMR、Maxwell 更新、体積衝突は未実装。
MPI 領域分割と rank 内 OpenMP に対応し、組込メッシュは初期生成から分散する。
外部 Gmsh の初回読込と自由空間境界の計算量には、引き続き大規模化の制約がある。

- [AMR・非構造 PIC の調査と採用理由](docs/survey.md)
- [物理モデル・規格化単位・並列設計](docs/design.md)
- [物理モデルと数値手法の技術原稿（LaTeX・全10章）](docs/manuscript/README.md)
- [検証結果と実行記録](docs/validation.md)
- [粒子数を考慮する負荷分散と測定](docs/load_balancing.md)
- [流入・表面物理・周期/自由空間境界・restart の設定](docs/es_extensions.md)
- [浮遊導体の設定・電荷・検証](docs/floating_conductors.md)
- [上流 reservoir・密度制御・sheath-model からの設定生成](docs/reservoirs.md)
- [拡張機能の検証記録](docs/es_validation.md)
- [MPI/OpenMP・分散メッシュ・メモリ削減の設定](docs/hybrid_parallel.md)
- [optimized PETSc・性能設定・粒子メモリ・大規模移送の上限](docs/performance.md)
- [ハイブリッド並列の検証と測定](docs/hybrid_validation.md)
- [PCG64・stream割当・checkpoint互換性](docs/random_numbers.md)
- [数値条件の起動時報告・捕捉反射・入力検査・異常終了の診断](docs/defect_fixes.md)
- [表面の種別電流・時間平均・consistent flux・等重み初期ロード](docs/surface_observables.md)
- [地形の光電子放出と幾何学的な影](docs/photo_shadowing.md): 方向付き光源は既定で影を計算する。
- [複数物体・基本形状・OBJ の入力、局所細分化と実メッシュの可視化](docs/geometry.md)
- [次の開発段階と合格条件](docs/roadmap.md)

初期 MVP (`5f5094b`) の測定: 1/2/4 rank の数値・出力比較、Gmsh 球形誘電体の 40 step、
初期約 66 万粒子での 1〜16 rank 実行。電位と電場の格子収束次数は約 1.93 と 0.97。
負荷分散は 1/2/4/5 rank で物理状態の保存を検証し、16 rank で負荷と時間を測定した。

![数値検証と並列実行の測定](docs/results/verification.png)

## ビルド

依存は CMake >= 3.16、C/C++17、MPI、**real double PETSc >= 3.22**、
**parallel HDF5 C library >= 1.10**、OpenMP 対応 C++ compiler と pkg-config。
OpenMP は既定で有効。MPI のみでビルドする場合は `-DPLASMASIM_OPENMP=OFF`。
Python はメッシュ生成・境界の前処理・比較・図の作成に使う。
1次元シースからの境界生成には、別途 `sheath_model` Python package が必要。

```bash
pkg-config --modversion PETSc
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx
cmake --build build -j4
```

PETSc が見つからない場合は、インストール先の `lib/pkgconfig` を
`PKG_CONFIG_PATH` に追加する。PETSc、HDF5、C/C++ の MPI 実装を合わせる。
HDF5 が見つからない場合は `-DHDF5_ROOT=/path/to/parallel-hdf5` を指定する。
PCGは本家ヘッダーをcommit固定で同梱しており、追加インストールやビルド時の通信は不要。
IntelLLVMでは本体とコアライブラリに `-fp-model=precise` を指定し、NaN/Inf入力を拒否する。
custom PETScは `-DPETSC_DIR=PREFIX` / `-DPETSC_ARCH=ARCH` または
`-DPETSC_PKGCONFIG_DIR=DIR` で選べる。`-DPLASMASIM_XHOST=ON` はIntel CPU最適化の
明示的な選択（既定OFF）。ヘッダーと実行時ライブラリをそろえる手順は
[性能設定](docs/performance.md)を参照。

KUDPC ではログインノードからコンパイル・テスト・解析を直接実行しない。
この checkout で確認した環境は SysC、PrgEnvIntel/2023、PETSc 3.22.4、parallel HDF5 1.12.2。
`scripts/kudpc_env.sh` はその環境を設定する。

```bash
export PLASMASIM_ROOT="$PWD"
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
# gr20001c が現在も利用可能であることを上の出力で確認する。
tssrun -p gr20001c -t 0:10:00 --rsc p=1:t=4:c=4 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpiicc -DCMAKE_CXX_COMPILER=mpiicpx && cmake --build build -j4'
```

## 誘電体表面の帯電を計算する

```bash
# 通常の MPI 環境 / 計算ノード
mpiexec -n 4 ./build/plasmasim -options_file cases/dielectric.opts
# MPI 2 ranks × OpenMP 4 threads。launcher 側でも各 rank に 4 cores を割り当てる。
OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close \
  mpiexec -n 2 ./build/plasmasim -options_file cases/dielectric.opts -output runs/hybrid

# KUDPC: tssrun 自体が MPI rank を起動する。
tssrun -p gr20001c -t 0:10:00 --rsc p=4:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && ./build/plasmasim -options_file cases/dielectric.opts'
```

既定の例は [0,1]³ の箱で、下側に誘電体、上側に有限の電子・イオン集団を置く。
界面は `z=0.35 + 0.06 sin(pi x) sin(pi y)`、界面付近を静的に細分化する。
上下面は φ=0 の電極、側面は電場の zero normal flux と粒子反射。
電子・イオンが界面で吸収されると局所自由電荷が蓄積し、次の Poisson solve に入る。
粒子の流入を持たない transient case であり、定常 sheath の例ではない。
継続流入と表面放出を使う例は `cases/driven_charging.opts`、全周期3種は
`cases/periodic.opts`、自由空間電位は `cases/free_space.opts`。
時間ループのKSPはwarm startを既定とし、通常Poissonのrtol=1e-11は維持する。
暫定の本番向けrtol=1e-8は `cases/production.opts` で明示的に選べる。
粒子の局所性を保つセル順の並べ替えは `-particle_sort_every N` で指定する（既定0で無効）。
粒子のP1電荷はowned/ghost節点へ局所集計し、reverse scatterの加算で共有する。
cell index・通常粒子のrouting・出生確定をOpenMPで処理し、診断の電荷と運動エネルギーは
最終kickと同じ粒子走査で求める。thread数によらずcell内の加算順を保つ。
計測方法・適用条件・メモリ上限は[性能設定](docs/performance.md)を参照。
自由空間境界は既定の密行列方式と `-bem_matrix_free true` の省メモリ方式を選べる。
後者でも面対積分の計算量 O(Nboundary²) は残るため、大規模化には高速化が必要。

主要なオプション:

| オプション | 既定値 | 意味 |
|---|---:|---|
| `-mesh` | 省略 | 外部 Gmsh 2.2 ASCII。省略時は組込 slab |
| `-distributed_mesh` | true | 組込 slab を root に集めず分散生成 |
| `-mesh_state` | 省略 | HDF5 の幾何・材料・境界を分散読込し、新規粒子で開始 |
| `-n` | 8 | slab の各方向の分割数。2 以上の偶数 |
| `-surface_amplitude` | 0.06 | slab 界面の高さ変化 |
| `-grading` | 1.5 | 界面近傍への mesh 集中。1 は各材料内で等間隔 |
| `-epsilon` | 4 | 誘電体の相対誘電率 |
| `-ppc` | 8 | 初期 plasma tetra 当たり・species 当たりの粒子数 |
| `-density` | 1 | n/n0 |
| `-weight_control` | `none` | `split` / `split_merge` で細分化セルの重みを制御。同雑音費用の測定から既定は無効を維持。 [設定・保存則・測定結果](docs/weight_control.md) |
| `-weight_target_ppc` / `-weight_every` | 8 / 1 | 基準密度での目標占有数 / drift後の制御周期 |
| `-ion_mass` | 1836 | mi/me |
| `-ion_temperature` | 0.1 | Ti/T0 |
| `-dt` / `-steps` | 0.005 / 20 | 規格化時間刻み / step 数 |
| `-seed` | 42 | rank 数に依存しない初期乱数 seed |
| `-voltage_bottom` / `-voltage_top` | 0 / 0 | tag 10 / 11 の固定電位 |
| `-output` | `runs/demo` | 出力先。ケースごとに別ディレクトリを指定 |
| `-output_every` | 0 | 0 は最終 step のみ。正なら指定間隔も出力 |
| `-output_format` | `hdf5` | collective HDF5 + XDMF。`vtk` / `both` も可 |
| `-checkpoint_every` | 0 | 正なら追加の HDF5 保存間隔 |
| `-ema_tau` / `-ema_start` / `-ema_every` | 0 / 0 / 1 | 指数平均の時定数 / 開始時刻 / 更新step間隔。tau=0は無効。[平均量・再開・Python](docs/averaging.md) |
| `-restart` | 省略 | 完了した `.h5` から再開。`-steps` は絶対最終 step |
| `-periodic` | `0,0,0` | x/y/z の対応面を周期化 |
| `-free_space` | false | 外側の閉境界で外部 Laplace 問題を結合。内部の穴の導体タグ・電位は維持 |
| `-floating_tags` | なし | 浮遊導体の面タグ（例 `12,13`）、1タグにつき1電位 |
| `-floating_<tag>_charge` | 0 | 導体の初期全自由電荷。吸収・放出で更新 |
| `-allow_unused_options` | false | trueなら未使用・モード不適合オプションを警告にして続行 |
| `-bem_matrix_free` | false | 境界行列を保存せず、rank 間の巡回データから演算 |
| `-balance_initial` | true | 初期粒子数に応じて担当要素を調整 |
| `-balance_every` | 20 | 実行途中の負荷確認間隔。0 で無効 |
| `-balance_threshold` | 1.15 | 最大 rank / 平均のコスト不均衡の下限 |
| `-balance_walk_weight` | 1 | 直前のセル訪問数による粒子コスト。0 で従来の粒子数モデル |

すべて規格化単位。[SI との対応](docs/design.md#物理モデルと単位)を確認してから
物理的な長さ・温度・密度を設定する。dt、局所格子幅、粒子数の収束は別々に調べる。

負荷分散は要素数と粒子数を重み付けした Morton 分割を使い、帯電した面も要素と
一緒に移す。場の行列と AMG は再利用する。重み・移送抑制条件・比較用の無効化は
[負荷分散の設定](docs/load_balancing.md)を参照。

## 外部の非構造メッシュ

球・楕円体・直方体・円柱と閉じた OBJ を TOML で配置できる。
位置・回転・拡縮・物体ごとの表面格子幅を指定し、誘電体内部と周囲を一体で四面体化する。
詳しい入力条件は [形状の設定](docs/geometry.md)。すべての物体の誘電率・表面則は共通。

```bash
# Python >= 3.11、計算ノードで実行
.venv/bin/python scripts/make_geometry.py cases/geometry/objects.toml runs/objects.msh
mpiexec -n 4 ./build/plasmasim -mesh runs/objects.msh \
  -options_file cases/geometry/charging.opts -output runs/objects_charging
```

Gmsh の tetra 接続を入力し、物体形状や局所細分化を変更できる。
体積タグ 1=plasma、2=dielectric。外部面タグは 10/11=固定電位、20=絶縁壁、50=開放。
浮遊導体の内部は穴とし、面に `-floating_tags` で宣言した非予約タグを付ける。
共有節点を持つ conforming な誘電体界面が必要。
interface tag 30 は省略可能。詳細は [入力契約](docs/design.md#メッシュ材料の入力契約)。

周期的な地面、pit/crater/trench/段差、地面や rim に載る boulder・OBJ には
`scripts/make_terrain.py` を使う。OCC Boolean と周期面の節点・三角形一致を設定し、
矩形形状には EMSES に合わせた構造格子の Kuhn mode も選べる。
例は `cases/geometry/terrain_cavity.toml` と `terrain_crater_boulder.toml`。
生成する `.json` に体積・品質・境界面積・probe と必要な solver オプションを記録する。
実行時の `-periodic` と `-epsilon` はその値に合わせる。
入力・制限・コマンドは [地面形状の設定](docs/geometry.md#地面掘削接地物体の-terrain-generator) を参照。

球形誘電体の例は、計算ノード上で以下のように生成できる。

```bash
uv venv --python python3.12 .venv
uv pip install --python .venv/bin/python -r requirements-tools.txt
.venv/bin/python scripts/make_sphere.py runs/sphere.msh
mpiexec -n 4 ./build/plasmasim -mesh runs/sphere.msh -steps 40 -output runs/sphere
```

KUDPC では生成・依存導入も `tssrun ... --rsc p=1:t=2:c=2 bash -lc '...'` に入れ、
MPI solver は別の `tssrun ... --rsc p=4:t=1:c=1` で起動する。
組込 mesh の書出しは `-write_mesh runs/slab.msh -mesh_only`。

## 出力を見る

- `diagnostics.csv`: 粒子数、電荷収支、エネルギー、Poisson 残差、計算時間。
  捕捉反射の累積 `surface_hops`, `surface_slides`, `sliding_heat` も記録し、各行をflushする。
  浮遊導体がある場合はタグ別の `floating_<tag>_charge` / `floating_<tag>_potential` を加える。
- `load_balance.csv`: 再分割前後の不均衡、移送数、所要時間。
- `state_00000040.h5` / `.xdmf`: 並列保存した場・粒子・表面。ParaView では XDMF を開く。
  HDF5 は checkpoint としても使える。
  `/surface/lit_fraction` は光電子放出の面平均照明率。XDMF でも表示できる。
  現行schemaはPCG64のv2。旧SplitMixのv1は継続再開できず、`-mesh_state` による幾何の再利用に対応する。
- `-output_format vtk` / `both` では `field_*.pvtu`、誘電体界面・浮遊導体面の `surface_*.pvtp`、
  rank 別 `particles_*csv` も出す。VTK/CSV からは再開しない。
- `run_config.txt`, `physics.opts`, `summary.txt`: 実行・物理設定、並列分布、イベント数、時間。
  `summary.txt` は thread 数、rank の最大 peak RSS と peak RSS の合計も記録する。

`sigma_mean` は面平均診断量。誘電体の場の計算には衝突位置に基づく三節点への
電荷配置を用いる。浮遊導体では物体全電荷を拘束し、面密度はconsistent fluxから出力する。
HDF5 の `sigma` も同じ面平均量。rank 別 VTK pieces は
master と同じ場所に保存する。出力先は実行ごとに分け、再開時は新しい `-output` を使う。

```bash
# 通常 MPI 環境 / 計算ノード。元の options file は再指定しない。
mpiexec -n 2 ./build/plasmasim -restart runs/driven_charging/state_00000100.h5 \
  -steps 400 -output runs/driven_resume
```

### Python で解析・可視化する

Python 解析パッケージ `plasmasim` と CLI `plasmasimx` を同梱している。
`python -m pip install -e .` で導入し、`plasmasim.open("runs/example")` から
設定・時系列・HDF5 state・表面・粒子へアクセスする。粒子は必要になるまで読まない。
非構造四面体 P1 の正確な slice / line / 水平平均、SI 変換、浮遊導体・reservoir 診断、
粒子分布、GIF、rank 数に依存しない状態比較を提供する。

```bash
plasmasimx info runs/example -o info.png
plasmasimx slice runs/example --axis y --value .5 --field phi -o slice.png
plasmasimx surface runs/example --tag 30 --field sigma --top -o surface.png
```

詳細は [Python 解析・可視化](docs/python_package.md)。KUDPC では解析も計算ノードで実行する。

## 検証

restartでは表面平均・flux filter・出力設定だけの上書きを許可する。平均設定を変えると
再開時刻以降の新しい積分を開始し、過去の標本は補わない。productionのwarm startは
初期値を使うKSPだけの既定で、`preonly`はcoldとなる。詳細は[重み制御と再開](docs/weight_control.md)。

```bash
# 通常環境
mpiexec -n 1 ./build/plasmasim -verify -verify_directory runs/verify1
mpiexec -n 4 ./build/plasmasim -verify -verify_directory runs/verify4
python3 scripts/compare_outputs.py runs/verify1/io runs/verify4/io

# KUDPC: ビルド済み binary の 1 / 2 / 4 rank 検証と物理状態比較
bash scripts/check_kudpc.sh gr20001c
# 拡張機能、保存状態、異なる rank 数での再開比較
bash scripts/check_extensions_kudpc.sh gr20001c
# build-hybrid の分散生成・matrix-free・OpenMP と既存 suite の検証
bash scripts/check_hybrid_kudpc.sh gr20001c runs/hybrid_verify
bash scripts/check_hybrid_states_kudpc.sh gr20001c runs/hybrid_states
# build-pcg の公式乱数列、native/emulated状態保存、PIC、checkpoint拒否検査
bash scripts/check_pcg_kudpc.sh gr20001c runs/pcg_verify
```

電位・電場の格子収束、非零 Dirichlet、平面/曲面誘電体、面交差、複数反射、
rank 間移送、帯電 PIC、冷たいプラズマの振動、途中の再分割による物理状態の一致を検証する。
残差が収束しない場合や粒子を見失った場合は、結果を続行せず非零終了する。
