# TALUS

**T**etr**A**hedral p**L**asma–s**U**rface **S**imulator。2026-12-23 まで `plasmasim` と呼んでいた。
実行ファイルは `talus`、`talus-case`、Python は `import talus`、解析 CLI は `talusx`。
旧名の版が書いた HDF5 state はそのまま読める。環境変数と CMake option は `PLASMASIM_*` から `TALUS_*` に変わり、
mesh cache（`.talus-mesh-cache`）は作り直される。`docs/results/` の過去の記録と sha256 の一覧は旧名のまま残す。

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

依存は CMake >= 3.16、C/C++17、MPI、OpenSSL Crypto（SHA256）、**real double PETSc >= 3.22**、
**parallel HDF5 C library >= 1.10**、OpenMP 対応 C++ compiler と pkg-config。
OpenMP は既定で有効。MPI のみでビルドする場合は `-DTALUS_OPENMP=OFF`。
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
PCG と TOML parser toml++ 3.4.0 はライセンス付きヘッダーを固定版で同梱しており、追加インストールやビルド時の通信は不要。
IntelLLVMでは本体とコアライブラリに `-fp-model=precise` を指定し、NaN/Inf入力を拒否する。
custom PETScは `-DPETSC_DIR=PREFIX` / `-DPETSC_ARCH=ARCH` または
`-DPETSC_PKGCONFIG_DIR=DIR` で選べる。`-DTALUS_XHOST=ON` はIntel CPU最適化の
明示的な選択（既定OFF）。ヘッダーと実行時ライブラリをそろえる手順は
[性能設定](docs/performance.md)を参照。

KUDPC ではログインノードからコンパイル・テスト・解析を直接実行しない。
この変更で確認した環境は SysB gr20001b、PrgEnvIntel/2023、PETSc 3.22.4、parallel HDF5 1.12.2。
`scripts/kudpc_check_job.py` は SysB（`TALUS_KUDPC_SYSTEM`・`TALUS_KUDPC_PARTITION` で変更可）に sbatch で投入し、計算ノードで環境を設定して `srun --mpi=pmi2` を実行する。

```bash
export TALUS_ROOT="$PWD"
hostname
module switch SysG SysB # 現在 SysG の場合
module list
spartition
qgroup
python3 scripts/kudpc_check_job.py --threads 4 --minutes 10 --workdir "$PWD/runs/build-job" -- \
  bash -c 'cmake -S "$TALUS_ROOT" -B "$TALUS_ROOT/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpiicc -DCMAKE_CXX_COMPILER=mpiicpx && cmake --build "$TALUS_ROOT/build" -j4'
```

## 誘電体表面の帯電を計算する

```bash
# 通常の MPI 環境 / 計算ノード
mpiexec -n 4 ./build/talus -case cases/dielectric.toml
# MPI 2 ranks × OpenMP 4 threads。launcher 側でも各 rank に 4 cores を割り当てる。
OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close \
  mpiexec -n 2 ./build/talus -case cases/dielectric.toml -o runs/hybrid

# KUDPC: foreground controller が各 MPI 実行を独立した batch step へ送る。
python3 scripts/kudpc_check_job.py --ranks 4 --threads 1 --minutes 10 --workdir "$PWD/runs/dielectric-job" -- \
  "$PWD/build/talus" -case "$PWD/cases/dielectric.toml" -o "$PWD/runs/dielectric"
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

ケースは [物理単位 TOML](docs/cases.md) で記述する。全キー・既定値・単位・モードは
[生成されたパラメータ一覧](docs/reference/Parameters.md) と `talus -help` を参照。
最初に使う option は `-case CASE.toml`、`-o OUTPUT`、`-steps N`、`-restart FILE`、
solver の一時上書き `-ksp_rtol VALUE`。`talus case.toml` と `--version` も使える。
球・楕円体と軸平行の円柱・箱は `mesh.mode="auto"` で C++ 内蔵 mesher を使い、
Python/gmsh の事前実行なしで計算できる。3次元局所細分化、誘電体界面、導体の穴、平坦地面に対応する。
軸平行の箱の稜線と円柱の rim を保持する。回転した箱・円柱は auto で gmsh を選ぶ。
曲面には BCC 格子と品質改善を使い、狭い隙間・点/線接地・干渉する制約面も理由付きで gmsh へ送る。
builtin のサイズ場は既定で gmsh と同じ Threshold とし、`mesh.growth` の追加勾配制限は明示時だけ適用する。
品質検査・粗密幅・適用範囲は [builtin の説明](docs/cases.md#builtin-の保証と制限) を参照。
既存 `.opts` と CLI の規格化値は引き続き有効。

負荷分散は要素数と粒子数を重み付けした Morton 分割を使い、帯電した面も要素と
一緒に移す。場の行列と AMG は再利用する。重み・移送抑制条件・比較用の無効化は
[負荷分散の設定](docs/load_balancing.md)を参照。

## 外部の非構造メッシュ

球・楕円体・直方体・円柱と閉じた OBJ を TOML で配置できる。
位置・回転・拡縮・物体ごとの表面格子幅を指定し、誘電体内部と周囲を一体で四面体化する。
詳しい入力条件は [形状の設定](docs/geometry.md)。誘電率は部品ごとに変えられ、表面則は共通。

```bash
# Python >= 3.11、計算ノードで実行
.venv/bin/python scripts/make_geometry.py cases/geometry/objects.toml runs/objects.msh
mpiexec -n 4 ./build/talus -mesh runs/objects.msh \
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
mpiexec -n 4 ./build/talus -mesh runs/sphere.msh -steps 40 -output runs/sphere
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
mpiexec -n 2 ./build/talus -restart runs/driven_charging/state_00000100.h5 \
  -steps 400 -output runs/driven_resume
```

### Python で解析・可視化する

Python 解析パッケージ `talus` と CLI `talusx` を同梱している。
`python -m pip install -e .` で導入し、`talus.open("runs/example")` から
設定・時系列・HDF5 state・表面・粒子へアクセスする。粒子は必要になるまで読まない。
非構造四面体 P1 の正確な slice / line / 水平平均、SI 変換、浮遊導体・reservoir 診断、
粒子分布、GIF、rank 数に依存しない状態比較を提供する。

```bash
talusx info runs/example -o info.png
talusx slice runs/example --axis y --value .5 --field phi -o slice.png
talusx surface runs/example --tag 30 --field sigma --top -o surface.png
```

詳細は [Python 解析・可視化](docs/python_package.md)。KUDPC では解析も計算ノードで実行する。

## 検証

restartでは表面平均・flux filter・出力設定だけの上書きを許可する。平均設定を変えると
再開時刻以降の新しい積分を開始し、過去の標本は補わない。productionのwarm startは
初期値を使うKSPだけの既定で、`preonly`はcoldとなる。詳細は[重み制御と再開](docs/weight_control.md)。

```bash
# 通常環境
mpiexec -n 1 ./build/talus -verify -verify_directory runs/verify1
mpiexec -n 4 ./build/talus -verify -verify_directory runs/verify4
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

## ライセンス

[Apache License 2.0](LICENSE)。同梱の `third_party/pcg-cpp`（Apache-2.0 または MIT）と `third_party/tomlplusplus`（MIT）は
それぞれの条件に従う。
