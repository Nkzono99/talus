# 物体形状と OBJ の入力

`scripts/make_geometry.py` は TOML に配置した複数の誘電体から、プラズマと物体内部を
一緒に四面体化する。球・楕円体・直方体・円柱・閉じた OBJ を混在できる。
物体界面で節点と三角形を共有する Gmsh 2.2 ASCII を生成し、既存の `-mesh` で読む。
形状のために C++ solver を変更・再ビルドする必要はない。

## 最初の実行

Python 3.11 以上と `requirements-tools.txt` の Gmsh / NumPy を使用する。
以下は計算ノード、または通常のワークステーションで実行する。

```bash
.venv/bin/python scripts/make_geometry.py cases/geometry/objects.toml runs/objects.msh
mpiexec -n 4 ./build/plasmasim -mesh runs/objects.msh \
  -options_file cases/geometry/charging.opts -output runs/objects_charging
```

`objects.toml` は5種類の物体を配置した例。`obj.toml` は OBJ だけの最小例。
同梱の `pyramid.obj` を自分の OBJ に差し替えるには、`path`、`scale`、`position` を編集する。
`path` は **TOML ファイルがあるディレクトリからの相対パス**、または絶対パス。
物理条件は別の `.opts` に保持する。例の帯電計算は短時間の動作例で、定常 sheath の
収束を保証する設定ではない。

KUDPC のログインノードからは、生成と solver をそれぞれ計算ノードに渡す。

```bash
export PLASMASIM_ROOT="$PWD"
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
# gr20001c が利用可能であることを確認してから実行する。
tssrun -p gr20001c -t 0:10:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && .venv/bin/python scripts/make_geometry.py cases/geometry/objects.toml runs/objects.msh'
tssrun -p gr20001c -t 0:10:00 --rsc p=4:t=2:c=2 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=2 && exec ./build/plasmasim -mesh runs/objects.msh -options_file cases/geometry/charging.opts -output runs/objects_charging'
```

## 設定

長さは solver と同じ規格化単位。OBJ に単位情報はないので、元モデルの単位から
変換する倍率を `scale` に明示する。

```toml
[domain]
min = [0.0, 0.0, 0.0]
max = [1.0, 1.0, 1.0]
boundary = "electrodes"

[mesh]
surface_size = 0.04
bulk_size = 0.15
distance_min = 0.02
distance_max = 0.20

[[objects]]
name = "sample"
shape = "obj"
path = "sample.obj"
scale = [0.2, 0.2, 0.3]
rotation_deg = [0.0, 30.0, 45.0]
position = [0.5, 0.5, 0.5]
surface_size = 0.02
```

`[[objects]]` を繰り返して物体を増やす。すべての物体を計算領域の内部に置き、
物体同士・外部境界との間に有限のプラズマ間隔を残す。

| `shape` | 必須パラメータ | 変換前の形状 |
|---|---|---|
| `sphere` | `radius` | 原点中心の球 |
| `ellipsoid` | `radii = [a,b,c]` | 原点中心、各軸の半径 |
| `box` | `size = [lx,ly,lz]` | 原点中心、各辺の全長 |
| `cylinder` | `radius`, `height` | 原点が高さの中点、軸は z |
| `obj` | `path` | ファイルの座標・原点をそのまま使用 |

共通設定は `name`、`scale`、`rotation_deg`、`position`、`surface_size`。
`scale` は正の数1つ、または正の3成分。既定値は1。
変換順は **元の原点のまわりで拡縮 → x 回転 → y 回転 → z 回転 → 平行移動**。
右手系の角度を度で指定する。式では `x = position + Rz Ry Rx S x_original`。
回転・平行移動の既定値は0。OBJ の自動中心合わせや自動単位換算は行わない。
`name` はレポート用の識別名で、省略時は `object_0` 等。

`domain.min/max` の既定値は `[0,0,0]` / `[1,1,1]`。
`boundary = "electrodes"` は z 下端・上端を tag 10/11、x/y 面を tag 20 とする。
電位は solver の `-voltage_bottom/-voltage_top` で設定する。
`boundary = "open"` は全外部面を tag 50 とする。この場合は solver で
`-free_space true` を指定し、自由空間 FEM–BEM を有効にする。
この物体専用 generator は周期対応面の三角形一致を設定しない。
地面・周期境界を持つ形状には後述の `make_terrain.py` を使う。

## 表面近傍の細分化

`surface_size` / `bulk_size` は表面付近 / 遠方の目標格子幅。
界面からの距離が `distance_min` 以下なら前者、`distance_max` 以上なら後者とし、
その間を連続に変化させる。物体ごとの `surface_size` は全体設定を上書きできる。
複数の物体のサイズ場は最小値で合成する。サイズは Gmsh への目標値で、全辺長の
厳密な上限ではない。動的 AMR ではなく実行前の静的細分化である。

省略時の既定値は domain の最短辺に対し、`surface_size=0.05`、`bulk_size=0.14`、
`distance_min=0.04`、`distance_max=0.25` 倍。
`0 < surface_size <= bulk_size`、`0 <= distance_min < distance_max` を要求する。

基本形状には OpenCASCADE の曲面を使い、OBJ は元の平面多角形を CAD 面にする。
そのため基本形状は細分化によって曲面の表現も改善するが、**OBJ のファセット形状の
誤差は体積メッシュを細かくするだけでは消えない**。OBJ の元の形状解像度も変えて
比較する。頂点法線による見た目のスムージングは物理形状へ適用しない。

## OBJ の契約と検査

- `v x y z [w]`、三角形・平面の四角形・平面の凹多角形の `f` に対応する。
  `v` / `v/vt` / `v//vn` / `v/vt/vn` の面表記、負の相対 index、コメント、行継続を読める。
  面は参照する頂点より後に書く。色付き頂点などの拡張構文・曲線・自由曲面は対象外。
- `vt/vn`、`o/g/s`、`mtllib/usemtl` は形状・物理材料に使用しない。
  MTL の表示色を誘電率や表面則に読み替えない。
- 座標が完全一致する頂点は統合する。texture seam の頂点重複に対応するが、
  許容距離による隙間の結合や穴埋めは行わない。
- 各辺を共有する面が2つ、頂点まわりが多様体、表面が向き付け可能であることを検査する。
  面の向きは閉じた shell ごとに外向きへ揃える。重複面、退化面、平面多角形の自己交差、
  非平面多角形、未定義 index、非有限座標、開いた面を拒否する。
- 1ファイルの複数の離れた閉曲面は、複数の充填された誘電体として扱う。
  入れ子による中空物体、交差・接触した物体、領域外へ出る物体は受け付けない。
  非平面の四角形は、元のモデル作成ソフトで意図した方向に三角形化してから渡す。

物体同士を Boolean fragment で処理し、界面を共有する体積を構成する。
生成後には、各材料の四面体の存在、符号・退化、領域全体の体積を確認する。
任意の離れた面の自己交差について完全な幾何証明を行うものではなく、
複雑なモデルには元ソフトでの形状検査と Gmsh の meshing 検査も必要。

OBJ の各多角形を CAD 面にするため、巨大なスキャンデータの高速処理は未対応。
生成は1プロセス、外部 `.msh` の初回読込は solver の root に集中する。
大規模に繰り返し計算する場合は、一度 `-steps 0 -ppc 0 -balance_initial false` で
HDF5 化して、以降は `-mesh_state` の分散読込を利用できる。

## 出力と物理上の範囲

`output.msh` と `output.mesh.json` を生成する。既存ファイルは通常上書きせず、
明示的な `--force` の場合もメッシュ生成・検査の成功後に置き換える。
`--quiet` で Gmsh の進行表示を抑制できる。

JSON は展開済み設定、入力 TOML/OBJ とメッシュの SHA256、Gmsh バージョン、物体ごとの
体積・entity、材料別要素数、境界面数、最小 SICN 品質を保存する。
`reference_volume` は基本形状の解析式または OBJ 面の符号付き体積積分、
`mesh_volume` は四面体体積の和、`relative_volume_error` はその相対差。
`cad_volume` は Gmsh の CAD 積分値で、変換した曲面では積分自体の誤差も含む。
体積誤差の小ささだけで表面電場・電流の収束を判定しない。

すべての物体は material 2、プラズマは material 1、誘電体界面は tag 30。
この `make_geometry.py` の誘電体シーンには共通の `-epsilon` と
`-surface_30_*` が全物体へ適用され、局所自由電荷は各界面に蓄積する。
地面に接した誘電体には、後述の terrain generator または既存の slab generator を使う。
浮遊導体は後述の terrain generator の hole、または外部Gmshの穴と
`-floating_tags` で指定する（[浮遊導体](floating_conductors.md)）。
物体間・地形の光の遮蔽は、方向付き光源で既定の `-photo_shadowing true` により計算する。
面積標本・周期像・精度の仕様は [光電子の幾何学的遮蔽](photo_shadowing.md) を参照。

設計に用いた一次資料: [Gmsh の OCC API](https://gmsh.info/doc/texinfo/#Namespace-gmsh_002fmodel_002focc)、
[Boolean fragment による適合メッシュ](https://gmsh.info/doc/texinfo/#t16)。

検証コマンドと結果は [geometry_validation.md](geometry_validation.md) を参照。

## 実際のメッシュを可視化する

既存の生成器で作った球状誘電体のメッシュを示す。青はプラズマ、橙は誘電体。
1,115節点・5,738個の四面体を持つ、[保存済みの実データ](manuscript/figures/data/mesh_sphere.msh)である。

![球状誘電体の実メッシュ：3D表示と中央断面](manuscript/figures/generated/mesh_sphere.png)

| パネル | 表示しているもの |
| --- | --- |
| (a) 表面 | プラズマと誘電体が共有する元の三角形762枚 |
| (b) 3D切り開き | 重心が y≥0.5 にある四面体だけを残した露出面。凹凸は元の要素面 |
| (c) 中央断面 | 元の全四面体と平面 y=0.5 の交差。三角形573個と四角形162個 |
| (d) 界面の拡大 | (c) の破線枠。両材料の面が一致し、表面の近くで細かくなる |

三次元の四面体を切るため、断面には四角形も現れる。これは六面体要素や別に生成した
二次元メッシュではない。誘電体内部にも要素があるのは、内部の電位も FEM で解くため。
形状と格子分割を示す例で、電場・粒子・帯電を計算した結果ではない。

[単独の PDF](manuscript/figures/generated/mesh_sphere.pdf) と
[回転できる HTML](manuscript/build/mesh_sphere.html) も作成している。
HTML は生成物なので checkout のみでは存在しない場合がある。
手元のブラウザーで開くと、ドラッグで回転、スクロールで拡大でき、
「表面の三角形」「四面体の切り開き」「平面との交差」を切り替えられる。
JavaScript をファイル内に含め、外部 CDN に接続しない。

任意の一次四面体 Gmsh メッシュにも `scripts/plot_mesh.py` を使える。
対応する体積タグは1（プラズマ）と2（誘電体）、表示する共有界面は tag 30。
切断軸は `--slice-axis x|y|z`、位置は `--slice-value` で指定する。
位置を省略すると、その軸のメッシュ範囲の中央となる。
大規模なメッシュの全体を読むため、描画も計算ノードで実行する。

```bash
# リポジトリルートから、通常PCまたは計算ノード内で実行
# 静止画: requirements-tools.txt の gmsh / numpy / matplotlib を使用
.venv/bin/python scripts/plot_mesh.py runs/objects.msh \
  --output runs/objects_view --slice-axis y --slice-value 0.5
# -> objects_view.png / objects_view.pdf / objects_view.json
```

原稿の図を再生成する場合:

```bash
# 保存済みメッシュを使うなら生成器の呼び出しは不要。
# --force はこの例の既存メッシュ・JSONを明示的に更新する指定。
.venv/bin/python scripts/make_geometry.py \
  docs/manuscript/figures/data/mesh_sphere.toml \
  docs/manuscript/figures/data/mesh_sphere.msh --quiet --force
.venv/bin/python scripts/plot_mesh.py \
  docs/manuscript/figures/data/mesh_sphere.msh \
  --output docs/manuscript/figures/generated/mesh_sphere
```

HTML の生成には追加で `plotly` が必要。今回使用した版は7.1.0で、
既存の仮想環境を変えず、原稿の `build/` 内へ隔離した。

```bash
uv pip install --python .venv/bin/python \
  --target docs/manuscript/build/mesh-tools plotly==7.1.0
PYTHONPATH=docs/manuscript/build/mesh-tools .venv/bin/python scripts/plot_mesh.py \
  docs/manuscript/figures/data/mesh_sphere.msh \
  --output docs/manuscript/figures/generated/mesh_sphere \
  --html docs/manuscript/build/mesh_sphere.html
```

生成器の目標寸法は表面で0.045、遠方で0.18（いずれも規格化長さ）。
設定と元のメッシュを原稿に同梱し、Gmsh の版・入力と出力のハッシュを
[生成記録](manuscript/figures/data/mesh_sphere.mesh.json)へ保存している。
Gmsh の版や設定を変えると節点・要素数が変わりうるので、再生成時は図と本文の数値を
合わせて更新する。切り出しの面積と元メッシュの材料共有面は
[作図記録](manuscript/figures/generated/mesh_sphere.json)で確認できる。

## 地面・掘削・接地物体の terrain generator

`scripts/make_terrain.py` は地面 `z=0`、その下の固体、上方 reservoir を一体で作る。
`make_geometry.py` の入力と挙動は変えていない。長方形・円筒 pit、球冠 crater、
trench、段差、球/楕円体 boulder、閉じた OBJ に対応する。dust grain も小さな boulder
として置ける。OCC の cut / fuse / fragment で地面との接続と共有界面を作る。

```bash
# 計算ノード内、Python >=3.11 + numpy + gmsh
.venv/bin/python scripts/make_terrain.py cases/geometry/terrain_cavity.toml runs/cavity.msh
.venv/bin/python scripts/make_terrain.py cases/geometry/terrain_cavity_gmsh.toml runs/cavity_gmsh.msh
.venv/bin/python scripts/make_terrain.py cases/geometry/terrain_crater_boulder.toml runs/crater.msh
.venv/bin/python scripts/make_terrain.py cases/geometry/terrain_trench.toml runs/trench.msh
```

`terrain_cavity.toml` は Nakazono & Miyake (2023) cavity の寸法を用いる。
全体 16×16×128 m、固体は -30〜0 m、上端は 98 m、開口 5×5 m、深さ20 m、
横格子幅0.5 m、`lambda_D_m=10.5132`。Kuhn 版は床から z=5 m まで等間隔、
それより上と床の下を粗くする。Gmsh 版は同じ形状を非構造四面体化する。
これは幾何と短い動作確認の例で、論文の物理条件・収束計算全体を再現する入力ではない。

```toml
# 省略時はすべて lambda_D 単位。
lambda_D_m = 10.5132
length_unit = "m"

[domain]
x = [0.0, 16.0]
y = [0.0, 16.0]
z_bottom = -30.0
z_top = 98.0
periodic = [true, true]   # x, y。false の側面は tag 20
top_tag = 11             # 11=reservoir、50=open

[ground]
kind = "dielectric"     # dielectric または hole
eps_r = 1.0
bottom_tag = 10          # dielectric の底面: 10=接地電極、20=Neumann

[mesh]
mode = "gmsh"           # または kuhn
surface_size = 0.5
bulk_size = 2.0
distance_min = 0.5
distance_max = 5.0
z_grading = true
fine_height = 5.0
growth = 1.1
min_sicn = 0.05
max_tets = 5000000

[[features]]
name = "cavity"
shape = "rectangular_pit"
center = [8.0, 8.0]
size = [5.0, 5.0]
depth = 20.0
```

`lambda_D_m` だけを指定すると入力を m と解釈する。`length_unit` は `lambda_D`、
`m`、`cm`、`mm`、`um`、または入力長さを規格化長さへ変換する正の数。
SI 単位文字列には `lambda_D_m` が必要。長さ、格子幅、OBJ の元座標を同じ倍率で変換し、
`eps_r`・角度・比率は変換しない。`length_unit="lambda_D"` と `lambda_D_m` の併記では、
入力は既に規格化済みで、m 単位の診断情報だけ追加する。

### 材料と境界

プラズマは material 1、誘電体は material 2、共有界面は tag 30。
`eps_r=1` は EMSES の完全絶縁体比較用の誘電率であり、局所の表面電荷を保持する。
誘電率は `.msh` に格納されないため、JSON の `solver_options.epsilon` と同じ値を
solver の `-epsilon` に渡す。地面と全誘電体物体の誘電率は共通。

`ground.kind="hole"` は固体内部をメッシュから除く。この場合は
`boundary_tag=20`（壁）、`10`（固定電位面）、または非予約の正整数（浮遊導体）を指定する。
`bottom_tag` は使えない。
底面を含む固体体積自体が存在しないため、pit がなければメッシュ下端は z=0 となる。
誘電体地面では `boundary_tag` を指定せず、`bottom_tag=10` または `20` を選ぶ。
tag 10 の電位は `-voltage_bottom 0` で接地する。

`top_tag=11` だけでは粒子は流入しない。各 species に `-species_N_inflow_tags 11` を渡す。
tag 50 は粒子の開放面であり、FEM–BEM 自由空間設定を自動で有効化する指定ではない。
境界条件の組合せは solver の既存の制約にも従う。

周期面には `gmsh.model.mesh.setPeriodic` で並進対応を課し、生成後に節点の全単射と
三角形接続の一致を検査する。Kuhn 版は各直方体の対角線方向を揃えて同じ条件を満たす。
solver は `$Periodic` を参照せず、座標と三角形接続から周期面を再構成する。
出力 `.msh` に周期側面の三角形は書かず、実行時には **必ず JSON に対応する
`-periodic 1,1,0` などを渡す**。非周期側面は tag 20 を出力する。

### feature の指定

`[[features]]` を追加して複数形状を作る。共通キーは一意な `name`、`shape`、
水平中心 `center=[x,y]`。掘削は地面から下向き、段差は z=0 からの相対高さ。

| shape | 形状のキー | 定義 |
|---|---|---|
| `rectangular_pit` | `size=[幅x,幅y]`, `depth`, 任意 `rim_radius` | 長方形開口の垂直壁 pit |
| `cylindrical_pit` | `radius`, `depth`, 任意 `rim_radius` | 円形開口の垂直壁 pit |
| `trench` | `size=[幅x,幅y]`, `depth`, 任意 `rim_radius` | 長方形 trench、長辺で方向を指定 |
| `crater` | `radius`, `depth`, 任意 `rim_height`, `rim_width` | 開口半径 a、深さ d の球冠、d≤a |
| `step` | `size=[幅x,幅y]`, `height` | 正の高さは mesa、負は低い terrace |
| `boulder` | `radius` または `radii=[rx,ry,rz]` | 球または軸方向の楕円体 |
| `obj` | `path`, 任意 `scale`, `rotation_deg` | OBJ を回転後の水平 bbox 中心で配置 |

pit の `rim_radius` は地面側の開口縁を OCC fillet で丸める。0 は鋭い縁。
深さ・半幅のそれぞれ半分未満とし、CAD が作れない場合も名前付きエラーで終了する。
丸めると開口近傍の形状と体積が変わる。
crater は半径 `(a²+d²)/(2d)` の球で地面を切り取る。
raised rim は開口半径 a から外側 a+w まで、高さ h から0へ直線的に下がる回転体。
`rim_height` と `rim_width` は両方0、または両方正にする。

boulder/OBJ の `material="dielectric"` が既定。`material="hole"` は内部を除き、
`boundary_tag=10`（既定、固定電位）、20（反射壁）、または12/13/123などの
非予約タグ（浮遊導体）を付ける。1,2,11,30,40,50はholeタグとして拒否する。
浮遊タグは診断JSONの `solver_options.floating_tags` とCLI案内へ出力される。
solverにも `-floating_tags 12,13` を渡す。初期電荷は `-floating_12_charge Q0`（既定0）。
同じタグの全表面が単一の等電位導体になるため、独立した物体には別のタグを使う。
誘電体に一部埋まった例は `cases/geometry/floating_boulder.toml`。
固定電位面と浮遊導体、または異なる浮遊導体が同じ節点を共有するとsolverは拒否する。
`burial_fraction` は鉛直全高のうち支持面下に入れる割合（0以上1未満）。
`on="crater_name"` または正の step の名前を指定すると、水平中心での支持面の高さを使う。
支持 feature は先に定義する。その他は z=0 に置く。

**暫定:** 理想的な球と平面の一点接触はゼロ幅のプラズマ隙間を作るため、
`contact_depth` の既定値を物体全高の1%とし、埋没深さを
`max(全高*burial_fraction, contact_depth)` にする。0% burial でもこの小さい接触域を作る。
実際の値は JSON の `effective_burial` に記録する。埋没した球では `contact_depth=0` も可。
平らな底の OBJ は0で完全接触できる。球で両方0は明示的に拒否する。
接触域の大きさへの依存は必要に応じて別途収束確認する。

OBJ は既存の閉曲面検査と OCC 面構築を共有する。`scale` → x/y/z 回転 →
水平 bbox 中心の移動 → 最下点を支持面に合わせて埋没、の順。
物体専用 generator の `position` とは配置基準が異なる。

**暫定:** 全 feature の水平 bbox が側面に触れる/越える入力を拒否する。
周期端の自動 wrapping は行わない。`terrain_trench_rejected.toml` は意図した失敗例。
別 feature 同士の bbox の重複/接触も保守的に拒否し、`on` で明示した支持 feature と
物体の重複だけを許す。実形状が離れていても bbox が重なれば拒否する。
地面との重複は Boolean で処理する。

### 格子幅と Kuhn mode

Gmsh mode は地表・界面からの距離で `surface_size` から `bulk_size` へ成長させる。
`distance_min/max` はその遷移距離。`z_grading=true` では地面上の `fine_height` まで細かくし、
その上で高さに対して目標格子幅を成長させる。サイズは目標値であり全辺長の保証ではない。

Kuhn mode は `dx`（既定 `surface_size`）の水平等間隔格子を6四面体/直方体に分割する。
対応する feature は `rectangular_pit`、`trench`、`step`、丸めなし。
壁・床・地面は格子節点に厳密に一致させる。丸めたり最寄り格子へ移したりせず、
非整合な寸法はエラーにする。`z_grading=false` は z も `dx` 等間隔。
true は最深 feature 床から `fine_height`（または最も高い step）まで `dx`、
上方は `growth`、床より下は `solid_growth`（既定1.2）の比率で `bulk_size` まで成長。
最終層は極端に薄くならないよう調整する。`distance_min/max` は OCC mode のみで使用する。

未知キー、型の誤り、非有限値、不正な比率・寸法・tag、重複、領域外配置を拒否する。
生成後に正の四面体体積、周期一致、最小 SICN を確認する。
`min_sicn` は既定0.05、`max_tets` は既定500万。Kuhn の上限は格子確保前、
OCC の上限はメッシュ生成後に検査するので、巨大な OCC 入力のメモリ上限ではない。

### JSON と solver の確認

出力は `name.msh` と `name.json`。cavity 実験と同じトップレベルの `nodes`、`tets`、
`plasma_tets`、`solid_tets`、`plasma_volume`、`opt_probe_points`、`opt_probe_boxes`、
`opt_count_boxes` を含む。SICN、材料別体積・要素数、tag 別三角形面積、周期一致誤差、
入力/メッシュ SHA256、展開済み入力、必要な `solver_options` も保存する。
曲面の CAD 体積と線形四面体での体積は一般に一致しない。
`analytic_excavation_volume` は丸めなし pit と球冠の解析体積で、raised rim の体積は別に記録する。

probe は床、壁の中間高さ、feature から離れた平面を提案し、実際の表面節点へ合わせる。
目標位置は `probe_targets`、用途は `probe_labels`、節点位置は `probe_points`。
`probe_boxes` はその節点の周囲の小さい node-average box。曲面で平面平均とは解釈しない。
`count_boxes` は掘削の外接直方体で、円形 pit/crater では固体部分も含む。
`lambda_D_m` があれば `probe_points_m` 等と `count_box_volume_m3` を追加する。

```bash
# 計算ノードで baseline/build binary の mesh 読込と短い PIC を別々に実行
./build/plasmasim -mesh runs/cavity.msh -periodic 1,1,0 -epsilon 1 \
  -ppc 0 -steps 0 -balance_initial false -output runs/cavity_load
./build/plasmasim -mesh runs/cavity.msh -epsilon 1 \
  -options_file cases/geometry/terrain_smoke.opts -output runs/cavity_smoke
# crater の例は -epsilon 4。JSON の値に合わせる。
.venv/bin/python -m unittest discover -s tests -p test_terrain.py -v
.venv/bin/python -m unittest discover -s tests -p test_geometry.py -v
```

KUDPC では上記それぞれを `tssrun -p gr20001c -t 0:30:00 --rsc p=1:t=2:c=2`
などで計算ノードへ送る。Intel MPI の当該環境で直接起動が PMI2 エラーになる場合は
確認済みの `-sopt srun --mpi=pmi2` を使う。複数回の MPI_Init を同じ job step で実行しない。
`--quiet`、`--force` の扱いは物体専用 generator と同じで、検査失敗時に既存出力は変更しない。
