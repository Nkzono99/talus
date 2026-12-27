# 計算中のデータを別のプログラムへ送る

計算が進む間に、電位、表面、粒子などを、同じ MPI ジョブの中の別のプログラム（Python、C、Fortran）へ直接送る。
表面の電位を画像にする、最大値の時系列を取る、条件に合う粒子だけを残す、といった処理を、大きな HDF5 を書かずに行える。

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
| `nodes` | 行の表 | 節点の座標と電位 |
| `cells` | 行の表 | 四面体の形、電場、電荷密度 |
| `surface` | 行の表 | プラズマに接する面。HDF5 の `/surface` と同じ面と順 |
| `particles` | 行の表 | 全種の粒子 |

| 表 | 列 |
|---|---|
| `nodes` | `id`（節点の番号）、`boundary`、`x`、`y`、`z`、`potential` |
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
- 受け手が遅いと、計算が待つ。待った時間は終わりに `data export: waited … s` と出る。`delivery = "latest"` にすると、
  受け手が追いつかない step を送らずに進む
- `surface` の `sigma`、`charge`、`normal_electric_flux` を送る step では、面の値を求めるための通信が加わる
- `particles` の `vx`、`vy`、`vz` を使う step では、step の終わりの加速を次の移動と分けて行うので、粒子を 1 回多くたどる。
  `columns` で送るときも、`selection` で選ぶのに使うだけのときも同じで、`trigger` の条件に合わず送らない step も含む。
  結果は変わらない。`columns` を書かないと全部の列を送るので、位置だけでよければ `columns` に位置だけを書く
- 書いた接続は、受け手がすべて受け取る。受け取らない接続があると、計算がそこで待つ

`-check_case`、`-mesh_only`、`-help`、`-version` を付けた起動は、受け手を始めない。計算の分の process だけで起動する。

`[export]` の誤りは、`talusx lint case.toml` と `talus -case case.toml -check_case` で、計算の前に分かる。
