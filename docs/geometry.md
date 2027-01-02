# 形と格子

計算する空間は直方体の箱で、その中に地面と物体を部品として置く。空間は四面体に分ける。粒子はプラズマの四面体の中だけを動き、
電位は誘電体の内部も含めて解く。導体の内部は穴になる。

## 箱

| キー（`[domain]`、`[mesh]`） | 意味 |
|---|---|
| `domain.box_min[_m]`、`box_max[_m]` | 箱の下端と上端。地面を置くとき、地表は z = 0 |
| `domain.periodic_axes` | 周期にする軸。`["x", "y"]` など |
| `domain.boundary` | `electrodes`（既定。上下が固定電位、側面が絶縁の壁）か `open`（全部の面が開いている） |
| `mesh.boundary_models.bottom`、`top`、`sides` | 面ごとに `fixed`（固定電位。上下だけ）、`wall`（壁）、`open`（開いた面）。Gmsh の地形では、上は `wall`、下は `open` にできない |

固定電位の値は `fields.voltage_bottom[_v]`、`fields.voltage_top[_v]`（既定 0）。境界の意味は [plasma.md](plasma.md#領域の境界) にある。

## 部品

`[[mesh.parts]]` を並べる。長さのキーには `_m` を付けられる。

| `kind` | 主なキー | 形 |
|---|---|---|
| `ground` | `profile_x`、`profile_z`、`profile_axis`（省略可） | 地面。z = 0 から箱の下端まで。断面を折れ線で与えると斜面や溝になる |
| `rectangular_pit`、`trench` | `center`（x, y）、`size`（x, y）、`depth`、`waist` | 四角い穴、溝 |
| `cylindrical_pit` | `center`、`radius`、`depth`、`rim_radius` か `waist` | 円い穴。縁を丸められる |
| `crater` | `center`、`radius`、`depth`、`rim_height`、`rim_width` | クレーター |
| `step` | `center`、`size`、`height`（負も可） | 段 |
| `boulder` | `center`（x, y）、`radius` か `radii`、`burial_fraction`、`contact_depth`、`on` | 地面に埋まった、または載った石 |
| `sphere`、`ellipsoid` | `center`（x, y, z）、`radius` / `radii` | 球、楕円体 |
| `cylinder`、`box` | `center`、`radius` と `height` / `size` | 円柱、直方体 |
| `tube` | `center`、`radius`、`inner_radius`、`height` | 両端が開いた管。`height` を小さくすれば輪 |
| `plate` | `center`、`axis`、`thickness`、`hole_radius`（省略可） | 箱を端から端まで横切る板。`center` を中心に円い穴を開けられる |
| `obj` | `path`、`center`、`scale` | OBJ file の閉じた面 |
| `slab` | `n`、`surface_amplitude`、`grading`、`dielectric` | 単位箱の下側に置く、波打つ誘電体。小さい試験用 |

穴、溝、段は箱の側面に届かない大きさにする。側面まで続く形は、地面の断面で作る。

### 地面の断面

`profile_axis`（既定 `x`）に沿った折れ線で地表の高さを与える。もう 1 つの横軸の方向には一様になる。

```toml
[[mesh.parts]]
kind = "ground"
name = "slope"
profile_x_m = [0.0, 32.0, 40.0, 75.0, 160.0]   # 箱の端から端まで。同じ x を 2 回書けば垂直な崖
profile_z_m = [0.0, 0.0, 5.0, -5.0, -5.0]
```

`profile_axis` が周期の軸なら、両端の高さをそろえる。穴、段、クレーター、石とは一緒に使えず、球や箱などの物体は置ける。

### 深さで広さが変わる穴

`waist` は、深さの真ん中の広さと口の広さの比である。底は口と同じ広さに戻る。円い穴は `waist` < 1 で双曲面、`waist` > 1 で楕円体の壁になり、
四角い穴の壁は平面のまま折れる。

### 部品をつないで 1 つにする

物体（球、楕円体、円柱、管、箱、板）の `body` に同じ名前を書くと、1 つの立体になる。導体なら 1 つの浮遊導体で、`fields.floating_surfaces` には `body` の名前を書く。
`surface_model`、`epsilon_r`、導電率は、つなぐ部品でそろえる。

名前を分けた物体どうしは、点だけの接触も含めて、すき間を空ける。別々の浮遊導体も同じで、導体の石と地面も含む。破っていれば `talusx lint` が止まる。
ただし、球でない楕円体では、点だけの接触と、ごく薄いものの重なりが見つからないことがある。
物体が地面や石と重なるのはかまわない（地面のあるケースでは `obj` も石として扱う）。重なった所は物体になる（両方が誘電体なら、物体の `epsilon_r`）。

```toml
[fields]
floating_surfaces = ["spacecraft"]
[[mesh.parts]]
kind = "box"
name = "bus"
body = "spacecraft"
surface_model = "conductor"
center_m = [0.0, 0.0, 0.0]
size_m = [1.0, 1.0, 1.0]
[[mesh.parts]]
kind = "cylinder"
name = "boom"
body = "spacecraft"
surface_model = "conductor"
center_m = [-1.5, 0.0, 0.0]
radius_m = 0.05
height_m = 2.0
rotation = [0.0, 90.0, 0.0]
```

### MPIEMSES3D の境界との対応

| MPIEMSES3D | TALUS |
|---|---|
| `flat-surface` | `ground` |
| `rectangle-hole`、`cylinder-hole` | `rectangular_pit`、`cylindrical_pit` |
| `dent-rectangle-hole`、`hyperboloid-hole`、`ellipsoid-hole`（`rcurv`） | 上の 2 つと `waist` |
| `rectangle-corners` を並べた斜面 | `ground` の `profile_x`、`profile_z` |
| `cuboid`、`sphere`、`cylinderx/y/z` | `box`、`sphere`、`cylinder`（向きは `rotation`） |
| `open-cylinderx/y/z`、`diskx/y/z` | `tube` |
| `plane-with-circlex/y/z`、`plane-with-circle-hole` | `plate` |
| `rectangle`、`circlex/y/z`（厚さ 0 の面） | 薄い `box`、`cylinder`。厚さは 0 にできない |
| `conductor_object` でまとめた境界 | `body` |

共通のキーは `name`、`surface_model`、`material`、`generator`、`surface_size`（その部品の表面の格子幅）。
物体の `rotation = [rx, ry, rz]` は度で、x、y、z の順に回す。`on` には、載せる先の段やクレーターの `name` を書く。

OBJ は閉じた面でなければならない。辺の共有、面の向き、自己交差、重なり、入れ子を検査し、通らなければ止まる。

## 材料

| `surface_model` | 扱い |
|---|---|
| `insulator`（既定） | 誘電体。内部の電位も解き、当たった場所に電荷がたまる |
| `conductor` | 浮遊導体。内部は穴。`fields.floating_surfaces` にも名前を書く（[surfaces.md](surfaces.md#浮遊導体)） |
| `wall` | 絶縁した壁。内部は穴 |

誘電体の比誘電率は `fields.epsilon_r`（既定 4）で、地面と物体は部品の `epsilon_r` で別の値を持てる。

```toml
[fields]
epsilon_r = 4.0       # 部品に epsilon_r が無い誘電体すべて
[[mesh.parts]]
kind = "ground"
[[mesh.parts]]
kind = "boulder"
center_m = [4.0, 4.0]
radius_m = 0.5
burial_fraction = 0.25
epsilon_r = 7.5       # 地面に埋まった部分も含めて、この石の値
```

穴やクレーターは地面の一部なので、値は `ground` に付ける。違う誘電体が接する面は表面にならず、粒子の電荷はたまらない。

### 導電率

誘電体は、何も書かなければ完全な絶縁体で、電荷は当たった場所から動かない。導電率を書くと、電荷が電場に沿って漏れる。
値は `[fields]` に書けば誘電体すべてに、部品に書けばその部品だけに効く。

| キー | 意味 |
|---|---|
| `conductivity_s_m` | 内部を流れる電流 J = σE の導電率 [S/m]。下の電極、浮遊導体、別の誘電体へも流れる |
| `surface_conductivity_siemens` | プラズマに面した表面に沿って流れる電流の導電率 [S]。正方形の面の抵抗の逆数 |

```toml
[[mesh.parts]]
kind = "ground"
epsilon_r = 4.0
conductivity_s_m = 1.0e-9
surface_conductivity_siemens = 1.0e-11
```

- 目安は、電荷が抜ける時間 ε/σ と、計算する時間との比である。計算の開始時に `dielectric_<タグ>_charge_relaxation_time` として表示し、
  `run_config.txt` にも残す。`charging_factor = k` では、計算の中の時間で 1/k になる
- 月の暗いレゴリスは 1e-14 S/m 程度で、ε/σ は 1 時間ほどになる。日光の下では 10⁶ 倍以上に上がる
  （Carrier et al. 1991, Lunar Sourcebook 9 章）
- ε/σ が `dt` より短くても安定に解ける。その場合、落ち着いた電位は正しいが、落ち着くまでの変化は追えない。
- 値は部品の中で一様で、時間によっても変わらない。光が当たった所だけ、電場が強い所だけ上げることはできない

`cases/leaky_ground.toml` は、電子ビームが当たり続ける地面の例である。

## 格子の作り方

`mesh.mode` が決める。既定の `auto` は、形に合う方法を選ぶ（`builtin` は `auto` からだけ選ばれるので、`mode` には書かない）。

| 方法 | 向いた形 | 作られる場所 |
|---|---|---|
| `builtin` | 平らな地面と、離れた球・楕円体・軸に平行な円柱と直方体 | 計算の開始時（Python は要らない） |
| `kuhn` | 平らな地面と、四角い穴・溝・段 | 計算の開始時 |
| `gmsh` | 円い穴、クレーター、石、OBJ、回した円柱と直方体、地形と物体の組み合わせ | 計算の前に `talusx mesh` で作る |
| `slab` | 部品なしの単位箱（一辺 1。箱の大きさと境界の種類は変えられない） | 計算の開始時（rank ごとに分散） |

`auto` は、`builtin` では作れない配置（物体どうしの重なり、地面との狭い隙間、点や線での接触、要素数の上限を超えるもの）を `gmsh` に回す。
格子が小さいか、物体どうしや箱の壁とのすき間が要素の幅くらいに狭いときは、`builtin` の格子を実際に作ってみて、できなければ `gmsh` に回す。
すき間が狭く、格子が大きい（四面体が約 120 万を超える）ときは、試さずに `gmsh` に回す。
選ばれた方法と理由は、出力先の `case.resolved.toml` の `generator_used`、`generator_reason` に残る。
部品に `generator = "builtin"` か `"gmsh"` と書けば固定でき、作れないときはエラーで止まる（`mode` に `builtin` は書けない）。

## 格子の細かさ

幅のキー（`surface_size`、`bulk_size`、`dx`）を 1 つも書かなければ、プラズマの条件と形から決まる。決めた値と理由は `talusx lint` が表示し、
出力先の `case.resolved.toml` の `[mesh_sizing]` に残る。

```text
$ talusx lint case.toml
mesh (gmsh): about 987,360 tetrahedra; bulk size 4 m, reached 18.7 m from a surface; Debye length 10.48 m
  meshed again with other sizes until the field error is below 2 % (mesh.field_error); the sizes of the first mesh:
  ground: 0.2591 m (Debye length of the emitted particles)
  probe: 0.25 m (shape)
```

| 場所 | 幅 |
|---|---|
| 表面 | 次の小さい方: プラズマのデバイ長の 1/4、放出する粒子のデバイ長の 1/4、形から決まる幅（球の半径の 1/8、穴の幅の 1/10 など。`builtin` の円柱と楕円体は半径の 1/4）、箱の横幅の 1/10。`builtin` は、直方体の稜と円柱の縁をさらに半分にする |
| 物体どうし、物体と地面のすき間 | すき間の半分（上の幅の 1/4 まで） |
| 離れた所 | デバイ長の 1/2 と箱の横幅の 1/4 の小さい方 |
| その間 | 表面からの距離に 0.2 をかけて広げる（地面も放出も無い `builtin` では 0.4）。プラズマの側も誘電体の中も同じ |

放出する粒子のデバイ長は、放出の流束 F と温度 T から、出て戻る半マクスウェル分布の密度 n = 2F / √(2T/πm) を使って求める。
月面の光電子（4.5 µA/m²、2.2 eV）では 1.04 m になる。

- **収束を確かめるには `mesh.refine = 2` と書く。** 自動で決めた幅が全部 1/2、下の誤差の目標が 1/4 になる
- 書いた幅はそのまま使う。一部だけ書いて残りを自動にするには `mesh.sizing = "auto"` を足す
- 要素数が `max_tets` を大きく超えそうなら、作る前に止まる
- `kuhn` では、穴の壁と深さがすべて格子の線に乗る最大の `dx` を選ぶ。無いか、100 万個を超えるなら `gmsh` に替わる

粒子なしで解いて比べた誤差は、5 m 角・深さ 20 m の穴の床の電位（一様な表面電荷）で −0.4 %、半径 1 m の導体球の静電容量で +0.9 %
（`refine = 2` で +0.3 %）。

### 電場の誤差を見て作り直す

電場は縁や角、細い棒の先に集まり、そこが粗いと誤差のほとんどがそこから出る。`gmsh` では、上の幅で作った格子で電場を解き、
**誤差が目標（`mesh.field_error`、既定 0.02）を超えていれば、要素の幅を配り直して作り直す**（3 回まで）。

- 解くのは、導体どうしに違う電圧をかけた場と、地面の起伏や誘電体の物体に電荷を置いた場（デバイ長で遮蔽する。誘電体の比誘電率は 4 とする）
- 誤差は、場のエネルギーに対する比で、各要素を 2 次の要素に替えたときとの差から見積もる。導体 1 つなら静電容量の誤差にあたる
- 幅は、どの要素も同じだけの誤差を持つように決める。誤差の小さい所は表の値より広げるが、デバイ長と箱から決まる幅、すき間の幅は
  超えず、形から決まる幅は 2 倍までにする
- 幅のキー（`distance_max` も）を 1 つでも書いたケースでは、作り直さない。`mesh.sizing = "auto"` と `mesh.field_error` の両方を書けば、
  書いた幅を上限にして作り直す
- `field_error = 0` で作り直しを止める。`builtin` や `kuhn` に回る形でも、`mesh.field_error` を書けば `gmsh` で作る
- 目標に要る要素数が `max_tets` を超えるなら止まる。3 回作り直しても目標に届かないときは、最後の格子を使い、そう表示する

最後に、表面の三角形を変えずに四面体の形を整える（幅を自分で書いた格子も同じ）。10 万要素で 10 秒、100 万要素で 2 分ほどかかり、
作り直しの分の時間はこれに加わる（25 万要素で合わせて 2 分ほど）。
`talusx mesh` は、要素数、誤差、二面角の範囲を標準エラー出力に出す。

```text
$ talusx mesh case.toml          # 内半径 1 m、外半径 2 m、厚さ 0.2 m の導体の環
.talus-mesh-cache/3a97….msh
63,021 tetrahedra; dihedral angles 23 to 143 degrees; field error 1.7 % (mesh.field_error 2 %, meshed 3 times)
```

誤差は粒子なしの電場のもので、粒子の数や `dt` による誤差と、曲面を三角形で近似した誤差は含まない。

### 幅を自分で決める

表面からの距離 d に応じて、`surface_size` から `bulk_size` へ直線的に広げる。

```text
幅(d) = surface_size                                    d ≤ distance_min
      = bulk_size                                       d ≥ distance_max
      = その間は直線                                      （既定: distance_min = 0、distance_max = 箱の横幅の 0.4 倍）
```

| キー | 意味 |
|---|---|
| `surface_size[_m]`、`bulk_size[_m]` | 表面と、離れた所の幅。部品にも `surface_size` を書ける（`ground` に書いた値は、値を書かない部品には移らない） |
| `distance_min[_m]`、`distance_max[_m]` | 広げ始める距離と、広げ終わる距離 |
| `growth` | `builtin` では、隣り合う幅の比の上限（1〜2）。省略すると上の直線だけ |
| `max_tets` | 四面体の数の上限（既定 500 万）。超えたら止まる |
| `min_sicn` | `gmsh` の四面体の形（SICN。正四面体で 1、つぶれると 0）の下限（既定 0.05）。下回ると、その場所を示して止まる |

面がほとんど重なる 2 つの部品（すき間や段差が幅よりずっと小さい）や、鋭い角で交わる面では、四面体がつぶれて `min_sicn` で止まる。
部品を離すか、面をそろえる。数度の角がもともとある形なら、`min_sicn` を下げてよい。

`builtin` は、離れた所の幅で箱を等分し、その 1/2、1/4、… の幅から選ぶ。要素の辺は、書いた幅の 0.7〜1.6 倍になる。
直方体の面や円柱の上下の面は格子の線に合わせるので、その近くではさらに細かくなることがある。

同じ幅を書くと、`builtin` の要素は Gmsh の 4〜7 倍になる（単位箱の球、16×16×160 の箱の半径 1 の球）。その分だけ電場の誤差は小さく、
同じ誤差で比べると 1.3〜1.4 倍（16 m の箱の半径 1 m の球と、2×1×1 m の直方体）。

### 誘電体の中も細かくする

プラズマの側だけでなく、**穴や縁を囲む地中の格子も、電位を決める。** 表面の幅だけを細かくしても、地中が粗ければ誤差は残り、
表面の幅を変えた収束の試験では見えない。5 m 角・深さ 20 m の穴の床に一様な電荷を置き、粒子なしで解いた床の中心の電位の誤差は次のとおり。

| 格子 | 表面の幅 | 穴の周りの幅 | 誤差 |
|---|---:|---:|---:|
| Gmsh | 0.5 → 0.0625 m | 3 m | −2.2 〜 −2.8 % |
| Gmsh | 0.25 m | 1 m | −0.6 % |
| Gmsh | 0.25、0.125 m | 0.7 m | −0.3 % |
| Kuhn（一様） | 0.5 m | 0.5 m | −0.2 % |

帯電の計算では、この誤差がたまる電荷を通して数 % の電位の違いになる。

- `distance_max` を穴の寸法より大きく取り、`bulk_size` を穴の幅の 1/5〜1/7 までにする
- 長い計算の前に、`bulk_size` と `distance_max` を変えた短い計算を並べ、同じ時刻の電位を比べる
- プラズマの側では、デバイ長より細かくする。光電子を出す面の近くでは、光電子のデバイ長（月面で約 1 m）が目安になる

## `builtin` の検査

出力する全四面体について、体積が正であること、内側の面がちょうど 2 つの四面体に共有されること、二面角が 5〜175 度に入ることを確かめる。
通らなければ止まるので、格子幅を小さくするか、部品に `generator = "gmsh"` と書く。`talusx lint` も格子を試しに作って確かめる。

- 箱の面と地面は正確に平らで、周期の面では両側の分割が一致する。できる格子は rank の数によらない
- 直方体は面・稜・角を保つ。円柱は上下の面を保ち、円弧は直線の辺で近似する
- 回した円柱・直方体に `generator = "builtin"` を指定すると、稜が丸くなる

## `kuhn` のキー

直方体の格子を 6 つずつの四面体に分ける。穴の壁は、格子の線に合わせる。

| キー | 意味 |
|---|---|
| `dx[_m]` | 横の幅（既定は `surface_size`） |
| `z_grading`、`fine_height[_m]` | 上下に離れるほど粗くするか、細かいままにする高さ |
| `growth`、`solid_growth` | 上側と地中側の、隣り合う幅の比（既定 1.1、1.2） |
| `insert_feature_nodes` | 壁が `dx` の格子点に乗らないとき、その座標に節点を足す |
| `grid_in_metres` | m 単位で格子を作ってから規格化する。格子の幅は自分で決める |

## Gmsh の格子を先に作る

`gmsh` を使うケースでは、計算の前に格子を 1 回だけ作る。

```bash
pip install -e '.[mesh]'          # Gmsh を使う道具
talusx mesh case.toml             # .talus-mesh-cache/<鍵>.msh を作る。すでにあれば何もしない
mpiexec -n 4 talus -case case.toml -o runs/example
```

鍵は箱、部品、格子の設定、OBJ の中身から決まるので、形を変えれば別の file になる。置き場は `mesh.cache` で変えられる。
格子が無いまま計算を始めると、実行すべき `talusx mesh` のコマンドを表示して止まる。

KUDPC では、1 つの job の中で続けて実行する。`talusx mesh` には `srun` を付けない。

```bash
#!/bin/bash
#SBATCH -p gr20001b
#SBATCH -t 1:00:00
#SBATCH --rsc p=56:t=1:c=1
source /path/to/talus/scripts/kudpc_env.sh
source /path/to/venv/bin/activate
talusx mesh /shared/case.toml
srun --mpi=pmi2 talus -case /shared/case.toml -o /shared/runs/example
```

## ほかで作った格子を使う

`mesh.file`（`-mesh FILE`）で、Gmsh 2.2 ASCII の file を読む（`gmsh model.geo -3 -format msh2`）。ケースの形の指定より優先される。

- 一次の四面体（type 4）と三角形（type 2）だけを使う。点と線は無視し、ほかの要素があれば止まる
- プラズマと誘電体は、境の面で節点を共有する。片側だけに節点がある格子は使えない
- 周期にする面は、軸に垂直で、向かい合う節点と三角形が一致していること
- 物理グループの番号（Physical tag）で材料と境界を示す。外側の面にはすべて番号を付ける

| 番号 | 次元 | 意味 |
|---|---|---|
| 1 | 3 | プラズマ |
| 2 | 3 | 誘電体（`fields.epsilon_r`） |
| 3〜999 | 3 | 別の材料の誘電体。`fields.material_epsilon_r = [7.5, 11.0]` を 3、4、… の順に当てる。導電率は `fields.material_conductivity_s_m`、`fields.material_surface_conductivity_siemens`（省けば番号 2 と同じ） |
| 10、11 | 2 | 下と上の固定電位の面 |
| 20 | 2 | 絶縁した壁 |
| 30 | 2 | プラズマと誘電体の境。書かなくても、体積の接続から分かる |
| 50 | 2 | 開いた面 |
| ほかの正の整数 | 2 | 浮遊導体の面。`-floating_tags` で宣言する |

重なった要素、使われない節点、向きや番号の食い違いは起動時に見つけて止まる。離れた四面体どうしの重なりまでは調べない。

## 計算済みの格子を使い回す

`mesh.state`（`-mesh_state FILE`）に前の計算の `state_*.h5` を渡すと、形、材料、境界、周期の対応だけを引き継ぎ、粒子と電荷は新しく始める。
Gmsh の file と違って rank ごとに分けて読むので、大きな格子では一度この形にしておくと、読み込みで 1 rank のメモリに頼らずに済む。

```bash
mpiexec -n 4 talus -case case.toml -steps 0 -o runs/prepared
mpiexec -n 64 talus -case case.toml -mesh_state runs/prepared/state_00000000.h5 -o runs/main
```

## 格子を図にする

`scripts/plot_mesh.py` は、Gmsh の file から表面、切り開いた図、断面を描く。`--html FILE` を付けると、回して見られる頁も書く（Plotly が要る）。

```bash
python scripts/plot_mesh.py .talus-mesh-cache/<鍵>.msh --output mesh --slice-axis y     # mesh.png、mesh.pdf、mesh.json
```
