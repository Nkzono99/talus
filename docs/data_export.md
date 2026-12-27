# 計算中に別のプログラムとデータを受け渡す

計算が進む間に、電位、表面、粒子などを、同じ MPI ジョブの中の別のプログラム（Python、C、Fortran）へ直接送る。
表面の電位を画像にする、最大値の時系列を取る、条件に合う粒子だけを残す、といった処理を、大きな HDF5 を書かずに行える。
逆に、別のプログラムが計算した[外部の電場と磁場を、計算に入れる](#外部の電場と磁場を受け取る)こともできる。

- 書くのはケースの `[export]` と、受け手のプログラムだけである
- 送る部分は、それを持つ rank が受け手へ直接送る。1 つの rank に全体を集めない
- `[export]` を書かなければ、計算は変わらない

送る仕組みは [CoToCoA](https://github.com/Nkzono99/cotocoa) で、`[export]` の書き方は、CoToCoA を使うほかのシミュレータと共通である。
この文書には TALUS に固有のことと、最小の使い方だけを書く。書式は CoToCoA の
[入力ファイルに書く [export]](https://github.com/Nkzono99/cotocoa/blob/main/docs/EXPORT-TABLE.md) にある。

## 用意

TALUS を、CoToCoA の source を指して build する。

```bash
git clone https://github.com/Nkzono99/cotocoa.git
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
  -DTALUS_COTOCOA="$PWD/cotocoa"
```

指さずに build した実行ファイルは、`[export]` のあるケースを、始める前にエラーで止める。

Python の受け手には、同じ source の Python package を、同じ MPI で入れる。版が違うと、起動したときに止まる。

```bash
MPICC=mpicc python -m pip install ./cotocoa
```

## 例

地面の電位を、100 step ごとに画像にする。ケースに足すもの:

```toml
[export.programs.viewer]
command = "python viewer.py"

[[export.connections]]
from = "surface"                      # 送る量
to = "viewer.ground"                  # プログラム名.受け手での名前
every = 100                           # 100 step ごと
selection = "tag == 30"               # 誘電体の表面だけ
columns = ["x1", "y1", "x2", "y2", "x3", "y3", "potential"]
```

`viewer.py`:

```python
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from cotocoa import Context

with Context("viewer") as ctx:                    # [export.programs.viewer] の名前
    for message in ctx.receive("ground"):         # to に書いた名前。計算が終わるとループも終わる
        with message:
            x, y = (np.stack([message.column(f"{axis}{k}") for k in (1, 2, 3)], axis=1) for axis in "xy")
            triangles = np.arange(x.size).reshape(-1, 3)
            plt.tripcolor(x.ravel(), y.ravel(), triangles, facecolors=message.column("potential"))
            plt.colorbar(label="potential [T0/e]")
            plt.title(f"t = {message.time:g}")
            plt.savefig(f"ground_{message.step:08d}.png")
            plt.close()
```

MPI の process 数は、**計算の rank 数に受け手の分を足した数**にする。計算が 32 rank で、受け手が 1 なら 33 である。

```bash
mpiexec -n 33 talus -case case.toml -o runs/live
srun --kill-on-bad-exit=1 talus -case case.toml -o runs/live      # Slurm
```

末尾の process は計算に加わらず、`command` を始める。`command` は、ジョブを始めた directory で動く。
`--kill-on-bad-exit=1` は、計算と受け手の片方が異常終了したときに、もう片方も止めるために付ける。

## 送れる量

値と単位は、同じ step の [HDF5](outputs.md#state-の-hdf5) と同じで、規格化した値である。時刻は 1/ω_pe、長さは L0、電位は T0/e を単位にする
（[cases.md](cases.md#単位)）。

| `from` | 形 | 内容 |
|---|---|---|
| `potential` | 1 次元の格子（軸は `node`） | 節点の電位。全 rank の節点を番号の順に並べたもの |
| `mesh` | 行の表 | 節点の座標。計算の初めに 1 回だけ、番号の順に送る |
| `nodes` | 行の表 | 節点の座標と電位 |
| `cells` | 行の表 | 四面体の形、電場、電荷密度 |
| `surface` | 行の表 | プラズマに接する面。HDF5 の `/surface` と同じ面と順 |
| `particles` | 行の表 | 全種の粒子 |

| 表 | 列 |
|---|---|
| `mesh` | `id`（節点の番号）、`boundary`、`x`、`y`、`z` |
| `nodes` | `mesh` の列と `potential` |
| `cells` | `id`、`material`、`x`、`y`、`z`（重心）、`volume`、`x1`、`y1`、`z1`、…、`z4`（頂点）、`node1`〜`node4`（頂点の節点の番号）、`potential1`〜`potential4`、`ex`、`ey`、`ez`、`charge_density`（プラズマの電荷密度） |
| `surface` | `id`、`tag`、`x`、`y`、`z`（重心）、`area`、`x1`、`y1`、`z1`、…、`z3`（頂点）、`node1`〜`node3`、`sigma`、`charge`、`potential`、`normal_electric_raw`、`normal_electric_flux`、`lit_fraction` |
| `particles` | `id`、`species`（0 から数えた種の番号）、`x`、`y`、`z`、`vx`、`vy`、`vz`、`weight` |

- 面と四面体は、1 行が自分の頂点の座標を持つ。`selection` で一部だけを選んでも、そのまま描ける
- `potential` は格子なので、`reduce = "max"` のような縮約と、`trigger = "max(potential) > 5"` のような条件に使える。
  `mean` は節点の値の単純な平均で、体積の重みは付かない。行の表には `reduce` を付けられず、
  `trigger` の条件に行の表の値も書けない（条件に `potential` を使って行の表を送ることはできる）
- 複数の rank では、`surface` の `sigma`、`charge`、`normal_electric_flux` の最後の桁が HDF5 と違うことがある。
  rank 間の和を、送るときと書くときに別々に求めるためである
- 行の順は、選ばれる行が同じなら step によらない。粒子の順は変わるので、`id` で対応させる
- 種ごとの密度と電流、時間平均は送れない。HDF5 と `surface.csv` を使う
- 節点と四面体の番号は、計算の rank 数を変えると変わる。前のジョブで受け取った形は使わず、ジョブごとに受け取る
- `mesh` の接続には、`every`、`start`、`stop` を書かない。始めの step がそれに合わないと送られない

## 形を 1 回だけ送る

格子は動かないので、体積の電位を何度も送るときは、形と節点の番号を初めに 1 回だけ、電位だけを毎回送ると軽い。

```toml
[[export.connections]]
from = "cells"
to = "viewer.shape"
stop = 0                              # step 0 だけ
columns = ["x1", "y1", "z1", "x2", "y2", "z2", "x3", "y3", "z3", "x4", "y4", "z4", "node1", "node2", "node3", "node4"]

[[export.connections]]
from = "potential"
to = "viewer.potential"
every = 10
```

```python
import numpy as np
import cotocoa

app = cotocoa.App("viewer")

@app.register
class Volume:
    @app.on("shape")
    def keep(self, message):
        self.points = np.stack([message.column(f"{axis}{k}") for k in (1, 2, 3, 4) for axis in "xyz"], axis=1)
        self.nodes = np.stack([message.column(f"node{k}") for k in (1, 2, 3, 4)], axis=1).astype(int)

    @app.on("potential")
    def save(self, message):              # 四面体ごとの 4 頂点の電位
        np.savez(f"volume_{message.step:08d}.npz", points=self.points, potential=message.array[self.nodes])

app.run()
```

TALUS は、同じ step の表を先に、`potential` を最後に送る。[`App`](https://github.com/Nkzono99/cotocoa/blob/main/docs/APP.md) は送った順に
渡すので、形が先に届く。`Context.receive()` では、違う `to` の間の順は決まっていない。`dtype = "float32"` では 1677 万より大きい番号が丸められるので、
番号の列には付けない。

## いつ、どこを送るか

`every`、`start`、`stop`、`selection`、`columns`、`sample`、`reduce`、`trigger`、`delivery` の意味は、
CoToCoA の[設定で選べること](https://github.com/Nkzono99/cotocoa/blob/main/docs/EXPORT.md#設定で選べること)にある。TALUS では次の点に注意する。

- 送るのは、始めの状態（step 0）と、各 step の終わりの状態である。HDF5 に書く状態と同じ時点になる
- 再開した計算は、次の step から送る。番号は通算の step 数で、読み込んだ状態は前の計算が送ったものとして送らない。
  step 450 から再開するとき、形を 1 回だけ送るには `start = 451`、`stop = 451` にする
- 受け手が遅いと、計算が待つ。待った時間は終わりに `data export: waited … s` と出る。[値を受け取る](#外部の電場と磁場を受け取る)のに待った時間も含む。`delivery = "latest"` にすると、
  受け手が追いつかない step を送らずに進む
- `surface` の `sigma`、`charge`、`normal_electric_flux` を送る step では、面の値を求めるための通信が加わる
- `particles` の `vx`、`vy`、`vz` を使う step では、step の終わりの加速を次の移動と分けて行うので、粒子を 1 回多くたどる。
  `columns` で送るときも、`selection` で選ぶのに使うだけのときも同じで、`trigger` の条件に合わず送らない step も含む。
  結果は変わらない。`columns` を書かないと全部の列を送るので、位置だけでよければ `columns` に位置だけを書く
- 書いた接続は、受け手がすべて受け取る。受け取らない接続があると、計算がそこで待つ

## 外部の電場と磁場を受け取る

別のプログラムが計算した一様な電場・磁場と、外部の電位を、step ごとに計算に入れる。時間で変わる惑星間空間磁場、外から来る波、
計算中の電位を見て決める電圧などを、TALUS を書き換えずに試せる。

ケースには、送る接続の代わりに（または一緒に）`[[export.inputs]]` を書く。

```toml
[export.programs.model]
command = "python model.py"

[[export.inputs]]
from = "model.imf"                    # プログラム名.値の名前
to = "b0"                             # 使う場
```

`model.py`:

```python
import numpy as np
import cotocoa

app = cotocoa.App("model")

@app.provide("imf")                   # from に書いた値の名前
def rotating(now):                    # now.time は、値を使う時刻
    return [0.2 * np.cos(0.05 * now.time), 0.2 * np.sin(0.05 * now.time), 0.0]

app.run()
```

| `to` | 形 | 単位 | 内容 |
|---|---|---|---|
| `b0` | 3 成分 | me/(e t0) | 一様な磁場。`fields.magnetic` に足す |
| `e0` | 3 成分 | T0/(e L0) | 一様な電場 |
| `potential` | 節点の数 | T0/e | 外部の電位の、すべての節点での値。並びは送る `potential` と同じ |

`e0` と `potential` には、プラズマも物体も無いときの外部の場を与える。TALUS が求める場に足すので、0 を返せば、与えない計算と同じ結果になる。

- step n の値は、step n の電位を解くときと、その時刻の前後の加速に使う。モデルが値を決めるときに見ているのは、step n − 1 までに送ったデータである
- 誘電体は分極し、導電率があれば電荷が動く。浮遊導体は、全電荷を保ったまま、表面の電位がそろうように応答する
- 電極と流入面の電位は、ケースに書いた値に、その場所の `potential` の値を足したものになる
- `potential` は、HDF5 と送る `potential` に含まれる。`e0` は電場にだけ入り、電位には入らない
- 周期境界の方向に掛かる一様な電場は、電位では表せないので `e0` で与える。`e0` は浮遊導体のある計算には使えない。
  周期でない方向の電場なら、`potential` に −E·x を返す
- `e0` は電極の電位を変えない。電極に沿う `e0` はその表面にも残り、垂直な `e0` は、電位の出力には出ない電圧を電極の間に足したのと同じになる
- 壁と開いた面では、法線方向の電場（誘電体の中では ε を掛けたもの）が、外部の電場と同じになる。自由空間境界では、電位から `potential` を除いた分が無限遠で 0 になる
- [外側のシースにつなぐ](reservoirs.md#上端を外側のシースにつなぐ)計算で使えるのは `b0` だけである
- 磁場の時間変化が作る電場は計算しない。要るなら `e0` でも与える
- 再開した計算は、読み込んだ step の値から尋ねる。モデルが中に持つ状態は checkpoint に入らない。時刻だけで決まる値なら、止めずに続けた計算と同じ結果になる。
  再開で `potential` を足したり変えたりしたときは、次の step の電位から効く

`every`（何 step ごとに新しい値にするか）と `ahead`（何 step 前に尋ねるか）も書ける。`ahead = 0` では毎 step、モデルの答えを待つ。
時刻だけで決まる値なら、`ahead` を大きくすると待たずに済む。このとき `now.time` の最後の桁は、尋ねた step によって変わることがある。
再開した計算や `ahead = 0` の計算とビット単位でそろえるなら、時刻を `now.step` と `dt` から求める。意味は CoToCoA の
[受け手の値を計算に入れる](https://github.com/Nkzono99/cotocoa/blob/main/docs/INPUTS.md) にある。

### 一部の成分だけを受け取る

`e0` と `b0` は、`selection` で選んだ成分だけを受け取れる。選ばない成分は 0 のままで、`b0` ならケースに書いた磁場だけが残る。
`e0` と `b0` のそれぞれに書ける `[[export.inputs]]` は 1 つなので、成分ごとに別のプログラムから受け取ることはできない。

```toml
[[export.inputs]]
from = "model.bz"
to = "b0"
selection = {axis_0 = 2}              # z 成分だけ。[0, 1] なら x と y
```

```python
import numpy as np
import cotocoa

app = cotocoa.App("model")

@app.provide("bz")
def swinging(now):                    # 選んだ成分だけを返す。1 つなら数値 1 つ
    return 0.2 * np.cos(0.05 * now.time)

app.run()
```

`potential` に `selection` を書くと、エラーで止まる。選べるのは節点の番号だけで、番号は場所を表さず、計算の rank 数でも変わるからである。
箱の一部だけに掛かる電位も、すべての節点での値を返す。掛からない所へは滑らかに 0 へ近づける。急に 0 にすると、その層に電荷を置くのと同じになる。

### 電位を返すモデル

`potential` を与えるモデルは、節点の座標を `mesh` で受け取る。最初の値を尋ねられる前に届く。次の例は、箱の上（高さ 1）から来て、下へ弱まる波を与える。

```toml
[[export.connections]]
from = "mesh"
to = "model.mesh"

[[export.inputs]]
from = "model.wave"
to = "potential"
ahead = 10
```

```python
import numpy as np
import cotocoa

app = cotocoa.App("model")

@app.register
class Wave:
    @app.on("mesh")
    def keep(self, message):
        self.x, self.z = np.array(message.column("x")), np.array(message.column("z"))

    @app.provide("wave")
    def potential(self, now):         # 節点の番号の順に並べた配列を返す
        return 0.1 * np.sin(2 * np.pi * self.x - 0.5 * now.time) * np.exp(2 * np.pi * (self.z - 1))

app.run()
```

返すのは、箱の中のすべての節点での、真空の電位である。TALUS は値が正しい形かどうかを調べない。

- 電極の節点の値だけを変えて、ほかを 0 にしない。電圧の変化が、電極に接する 1 層の四面体だけに掛かってしまう。平らな電極の間の電圧を変えるには、
  一方の電極から他方まで直線で変わる値を返す
- 一定の電位に保つ電極があるときは、その電極の応答まで含めた、電極の上で 0 になる電位を返す。電極の節点の値だけを 0 に書き換えると、同じ誤りになる
- プラズマの中に波を起こす電位や、箱の一部だけに掛かる電位のように、真空の式 ∇²φ = 0 を満たさないものも足せる。箱の中に、粒子とは別の電荷 −∇²φ を置くのと同じである。
  面に接する四面体や物体の中のこの電荷は、`normal_electric_flux` と、浮遊導体の `sigma` と `charge` にも入る。このときの法線電場は `normal_electric_raw` で見る

## 起動とエラー

`-check_case`、`-mesh_only`、`-help`、`-version` を付けた起動は、受け手を始めない。計算の分の process だけで起動する。

`[export]` の誤りは、`talusx lint case.toml` と `talus -case case.toml -check_case` で、計算の前に分かる。
