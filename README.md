# plasmasim

誘電体表面の局所帯電を調べる、**三次元・非構造四面体格子・静電 PIC の MVP**。
C++17 / MPI / PETSc を使い、プラズマと誘電体内部の電位、粒子の飛翔、
界面への電荷蓄積を自己無撞着に更新する。

研究用の検証基盤であり、MPIEMSES3D の全機能を置き換える段階ではない。
動的 AMR、電磁場、浮遊導体、粒子放出、衝突、定常流入、restart は未実装。
大規模化を意図した分散データ構造だが、root mesh 読込などに MVP の制約がある。

- [AMR・非構造 PIC の調査と採用理由](docs/survey.md)
- [物理モデル・規格化単位・並列設計](docs/design.md)
- [検証結果と実行記録](docs/validation.md)
- [粒子数を考慮する負荷分散と測定](docs/load_balancing.md)
- [次の開発段階と合格条件](docs/roadmap.md)

確認済み: 1/2/4 rank の数値・出力比較、Gmsh 球形誘電体の 40 step、
初期約 66 万粒子での 1〜16 rank 実行。電位と電場の格子収束次数は約 1.93 と 0.97。
負荷分散は 1/2/4/5 rank で物理状態の保存を検証し、16 rank で負荷と時間を測定した。

![数値検証と並列実行の測定](docs/results/verification.png)

## ビルド

依存は CMake >= 3.16、C++17、MPI、**real double PETSc >= 3.22** と pkg-config。
Python はメッシュ生成・比較・図の作成だけに使う。

```bash
pkg-config --modversion PETSc
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=mpicxx
cmake --build build -j4
```

PETSc が見つからない場合は、インストール先の `lib/pkgconfig` を
`PKG_CONFIG_PATH` に追加する。PETSc と C++ の MPI 実装を合わせる。

KUDPC ではログインノードからコンパイル・テスト・解析を直接実行しない。
この checkout で確認した環境は SysC、PrgEnvIntel/2023、PETSc 3.22.4。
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
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=mpiicpx && cmake --build build -j4'
```

## 誘電体表面の帯電を計算する

```bash
# 通常の MPI 環境 / 計算ノード
mpiexec -n 4 ./build/plasmasim -options_file cases/dielectric.opts

# KUDPC: tssrun 自体が MPI rank を起動する。
tssrun -p gr20001c -t 0:10:00 --rsc p=4:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && ./build/plasmasim -options_file cases/dielectric.opts'
```

既定の例は [0,1]³ の箱で、下側に誘電体、上側に有限の電子・イオン集団を置く。
界面は `z=0.35 + 0.06 sin(pi x) sin(pi y)`、界面付近を静的に細分化する。
上下面は φ=0 の電極、側面は電場の zero normal flux と粒子反射。
電子・イオンが界面で吸収されると局所自由電荷が蓄積し、次の Poisson solve に入る。
粒子の流入を持たない transient case であり、定常 sheath の例ではない。

主要なオプション:

| オプション | 既定値 | 意味 |
|---|---:|---|
| `-mesh` | 省略 | 外部 Gmsh 2.2 ASCII。省略時は組込 slab |
| `-n` | 8 | slab の各方向の分割数。2 以上の偶数 |
| `-surface_amplitude` | 0.06 | slab 界面の高さ変化 |
| `-grading` | 1.5 | 界面近傍への mesh 集中。1 は各材料内で等間隔 |
| `-epsilon` | 4 | 誘電体の相対誘電率 |
| `-ppc` | 8 | 初期 plasma tetra 当たり・species 当たりの粒子数 |
| `-density` | 1 | n/n0 |
| `-ion_mass` | 1836 | mi/me |
| `-ion_temperature` | 0.1 | Ti/T0 |
| `-dt` / `-steps` | 0.005 / 20 | 規格化時間刻み / step 数 |
| `-seed` | 42 | rank 数に依存しない初期乱数 seed |
| `-voltage_bottom` / `-voltage_top` | 0 / 0 | tag 10 / 11 の固定電位 |
| `-output` | `runs/demo` | 出力先。ケースごとに別ディレクトリを指定 |
| `-output_every` | 0 | 0 は最終 step のみ。正なら指定間隔も出力 |
| `-balance_initial` | true | 初期粒子数に応じて担当要素を調整 |
| `-balance_every` | 20 | 実行途中の負荷確認間隔。0 で無効 |
| `-balance_threshold` | 1.15 | 最大 rank / 平均のコスト不均衡の下限 |

すべて規格化単位。[SI との対応](docs/design.md#物理モデルと単位)を確認してから
物理的な長さ・温度・密度を設定する。dt、局所格子幅、粒子数の収束は別々に調べる。

負荷分散は要素数と粒子数を重み付けした Morton 分割を使い、帯電した面も要素と
一緒に移す。場の行列と AMG は再利用する。重み・移送抑制条件・比較用の無効化は
[負荷分散の設定](docs/load_balancing.md)を参照。

## 外部の非構造メッシュ

Gmsh の tetra 接続を入力し、物体形状や局所細分化を変更できる。
体積タグ 1=plasma、2=dielectric。外部面タグは 10/11=固定電位、20=反射。
共有節点を持つ conforming な誘電体界面が必要。
interface tag 30 は省略可能。詳細は [入力契約](docs/design.md#メッシュ材料の入力契約)。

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
- `load_balance.csv`: 再分割前後の不均衡、移送数、所要時間。
- `field_000040.pvtu`: ParaView で読む電位・要素電場・材料。step 番号は実行設定による。
- `surface_000040.pvtp`: 面平均自由電荷密度と plasma 側法線電場。
- `particles_000040_r*.csv`: rank 別の粒子 ID、位置、速度、weight。
- `run_config.txt`, `summary.txt`: 入力設定、並列分布、吸収数、移送数、時間。

`sigma_mean` は面平均診断量。実際の場の計算には衝突位置に基づく三節点への
電荷配置を用いる。rank 別 piece ファイルは master と同じ場所に保存する。

## 検証

```bash
# 通常環境
mpiexec -n 1 ./build/plasmasim -verify -verify_directory runs/verify1
mpiexec -n 4 ./build/plasmasim -verify -verify_directory runs/verify4
python3 scripts/compare_outputs.py runs/verify1/io runs/verify4/io

# KUDPC: ビルド済み binary の 1 / 2 / 4 rank 検証と物理状態比較
bash scripts/check_kudpc.sh gr20001c
```

電位・電場の格子収束、非零 Dirichlet、平面/曲面誘電体、面交差、複数反射、
rank 間移送、帯電 PIC、冷たいプラズマの振動、途中の再分割による物理状態の一致を検証する。
残差が収束しない場合や粒子を見失った場合は、結果を続行せず非零終了する。
