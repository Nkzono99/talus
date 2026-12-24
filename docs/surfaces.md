# 表面

粒子が表面に当たると、吸収か反射のどちらかになり、二次電子が出ることもある。光電子と熱電子は、指定した量が毎 step 出る。
誘電体では当たった場所に電荷が残り、浮遊導体では物体全体の電荷が変わる。

性質は `[surfaces.<名前>]` に書く。名前は [cases.md](cases.md#表面の名前) のとおりで、**誘電体の表面の性質はすべての誘電体で共通になる**。

## 吸収と反射

| キー | 意味 |
|---|---|
| `specular` | 鏡面反射の確率 |
| `diffuse` | 拡散反射の確率。向きは法線からの角 θ の cos θ に比例 |
| `backscatter` | 来た向きに戻る確率 |
| `energy_loss` | 反射で失う運動エネルギーの割合（0〜1） |

3 つの確率の残りが吸収になる。既定は、誘電体、導体、固定電位の面が吸収、壁が鏡面反射。確率は入射の角度やエネルギーによらない。

## 電子の放出

`[surfaces.<名前>.emission]` に書く。`species` で出す粒子種を名前で指定する。

| 種類 | キー |
|---|---|
| 光電子 | `current_density_a_m2`（または `photo_flux`）、`temperature_ev`、`sun_direction` |
| 熱電子 | `thermal_current_density_a_m2`（または `thermal_flux`）、`thermal_temperature_ev` |
| 二次電子 | `yield_max`、`yield_peak_energy_ev`、`yield_threshold_ev`、`secondary_temperature_ev` |

光電子の電流密度は、光が面に垂直に当たるときの値である。`sun_direction` には **光が進む向き** を書く。真上からなら `[0, 0, -1]`。
各面からは、面と光の角度の余弦と、面のうち光が当たっている割合を掛けた量が出る。`sun_direction` を書かなければ、向きによらず同じ量が出る。

二次電子の個数は、入射する粒子 1 個のエネルギー E から

```text
δ = yield_max · x · exp(1 − x)、  x = (E − yield_threshold) / yield_peak_energy     （x ≤ 0 なら 0）
```

で決まる。どの種の粒子にも、反射した粒子にも、入射の角度によらず同じ式を使う。イオンだけ、電子だけに分けることはできない。

どの電子も、内向きの半 Maxwell 分布の流束に従う速度で出る。電子が出た場所には、同じ量の正の電荷が残る。
熱電子の量を温度や仕事関数から計算する機能は無い。

## 光の影

`sun_direction` を書いた面では、地形と物体の影を、面から太陽へ向けた光線で調べる。計算の開始時に 1 度だけ行う。

| キー（`[surfaces]`） | 既定 | 意味 |
|---|---|---|
| `shadowing` | `true` | 影を入れる。`false` なら面の角度だけで決まる |
| `shadow_samples` | 65 | 1 つの面で調べる点の数 |

- 周期境界では、光線は反対側から入り直し、隣の像の影も入る。上の面と開いた面は光を通す
- 光の当たる割合は、`state_*.h5` の `/surface/lit_fraction` で見られる
- 影の境目が面の途中を通るとき、出る量は当たる割合で減るが、出る位置は面全体に散る。境目を細かく見るには、表面の格子を細かくする
- 光の向きは計算の間は変わらない。回折、反射した光、太陽の大きさによるぼけは扱わない
- z 方向の周期とは一緒に使えない。すべての進む向きが周期になる水平な光も使えない

## 帯電を速める倍率

絶縁体の表面は、プラズマの振動よりずっと遅く帯電する。`surfaces.charging_factor = k`（`-surface_charging_factor k`、既定 1）は、
誘電体と浮遊導体が粒子から受け取る電荷と、放出で残す電荷の両方を k 倍して蓄える。EMSES の `grad_coef`（`grad_type = "constant"`、`smooth_coef = 1`）と同じ定義である。
固定電位の面には掛けない。

- 電流が 0 になる定常の状態は、k によらない。途中の経過は k によって変わりうるので、k = 1 の短い計算と比べて確かめる
- k が大きいと、1 step で変わる電位にプラズマの応答が追いつかない。光電子を出す面では特に、電位が保存ごとに振動していないかを見る
- 再開のときに変えられる。k を大きくして定常に近づけてから、`-surface_charging_factor 1` で続けられる
- 余分に蓄えた電荷 (k − 1)q は、外から来たものとして `q_external` に入る。`surface.csv` と平均の流束は、粒子が運んだ量のまま

## 浮遊導体

部品に `surface_model = "conductor"` と書き、`fields.floating_surfaces` に名前を並べる。

```toml
[[mesh.parts]]
kind = "sphere"
name = "probe"
center_m = [4.0, 4.0, 3.0]
radius_m = 0.5
surface_model = "conductor"

[fields]
floating_surfaces = ["probe"]
[fields.floating.probe]
charge_c = 0.0                        # 最初の電荷。既定 0
```

- 1 つの物体は 1 つの電位を持つ。吸収と放出で物体の全電荷が変わり、面の上の電荷の分布は電位の計算から決まる
- 電荷と電位は、`diagnostics.csv` の `floating_<タグ>_charge`、`floating_<タグ>_potential` に毎 step 出る
- 同じ名前の、離れた面は同じ電位になる。別々の物体には別の名前を付ける。物体どうし、固定電位の面と接することはできない
- 誘電体に触れていても、一部が埋まっていてもよい
- 物体の間の電圧、抵抗、外部の回路は扱わない。流入の面にもできない
