# 時間平均

細かいセルでは、1 step の値は粒子の出入りで大きく揺らぐ。TALUS は計算しながら 2 種類の平均を取れる。どちらも結果を見るためのもので、粒子の運動と場の計算には影響しない。

| | 指数平均 | 表面の窓平均 |
|---|---|---|
| 設定 | `[output.ema]` | `output.surface_average_*` |
| 対象 | 電位、電場、表面、粒子の密度・速度・温度 | 表面だけ |
| 重み | 新しいほど大きい。時定数 τ で古い値を忘れる | 窓の中は一様 |
| 保存先 | `/averages` | `/surface/*_average` |
| 向いた使い方 | 帯電の推移を追いながら揺らぎを減らす | 定常に近い区間の平均 |

## 指数平均

```toml
[output.ema]
tau = 50.0        # 時定数。0 なら取らない
start = 0.0       # 平均を始める時刻
every = 10        # 何 step ごとに標本を取るか
```

標本を取るたびに S ← (1 − α)S + αx と更新し、α = 1 − exp(−every·dt/τ) とする。始めたばかりのときの偏りは、同じ重みで足した W で割って除く。

| 量 | 取り方 |
|---|---|
| 電位、電場、面電荷密度、法線電場 | `every` step ごとの瞬時の値 |
| 密度、平均速度、温度（セルごと、種ごと） | `every` step ごとの粒子のモーメント。温度は、平均した間の流れの変化も含む分散 |
| 表面の吸収と放出の流束 | 毎 step の出来事をすべて足すので、`every` を大きくしても取りこぼさない |

τ は、プラズマ振動の周期 2π より十分長く、表面が帯電する時間より短く取る。2 つの時間が近いときは、τ をいくつか変えて比べる。
最初の過渡を除くには `start` を使う。続けて取った標本どうしは相関があるので、平均の誤差は、乱数の種を変えた計算か、区間に分けた平均のばらつきから見積もる。

粒子の速度のモーメントは、最後の半 step の加速の前に取る。強い電場の中では、保存された粒子の速度から計算した値とわずかに違う。

メモリは、2 種の計算でセルあたり約 250 byte 増える。`every = 1` では計算時間が 3〜5 %、`every = 10` では 1 % 未満増える。

## 表面の窓平均

```toml
[output]
surface_average_start = 100.0        # 平均を始める時刻
surface_average_reset_every = 50.0   # この時間ごとに区切る。省略すると区切らない
```

電位、法線電場、種ごとの吸収・放出の電流を、時間で重み付けして平均する。区切りの時刻の出力には、終わったばかりの窓の平均が入る。
`/surface/window` は窓の始まり、平均した時間、最後の標本の時刻である。

## 再開したとき

同じ設定なら、平均は途切れずに続く。設定を変えると、それまでの平均を捨てて再開の時刻から取り直す。2 つの平均は互いに影響しない。

## 使う

```python
state = talus.open("runs/example").states[-1]
state.averages.valid                        # 標本があるか
state.averages.phi, state.averages.density  # 節点の電位、[セル, 種] の密度
state.slice(field="phi", average=True, axis="y", value=4.0).plot()
state.averages.surface.select(30)["sigma"]
```

```bash
talusx slice runs/example --average --field phi --axis y -o phi_mean.png
talusx surface runs/example --average --field absorbed_flux --species 0 --tag 30 --top -o flux.png
```

平均の無い state に平均を求めるとエラーになる（瞬時の値で代用しない）。配列の一覧は `state.inventory()` で見られる。
`/averages` の `W`、`tau`、`last_update_time` から、どれだけの時間を平均したかが分かる。
