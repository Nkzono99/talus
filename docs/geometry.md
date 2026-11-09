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
この generator は周期対応面の三角形一致を設定しない。周期計算には組込 slab などを使う。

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
**物体ごとの誘電率・表面則、浮遊導体はまだない**。共通の `-epsilon` と
`-surface_30_*` が全物体へ適用され、局所自由電荷は各界面に蓄積する。
領域境界に接した誘電体には、既存の slab generator または別途作った適合メッシュを使う。
物体間の光の遮蔽は既存の光電子モデルにも未実装。

設計に用いた一次資料: [Gmsh の OCC API](https://gmsh.info/doc/texinfo/#Namespace-gmsh_002fmodel_002focc)、
[Boolean fragment による適合メッシュ](https://gmsh.info/doc/texinfo/#t16)。

検証コマンドと結果は [geometry_validation.md](geometry_validation.md) を参照。
