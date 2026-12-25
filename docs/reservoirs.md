# 流入と上流の境界

計算する箱の外には、プラズマの供給源があるとみなす。この文書は、境界から入れる粒子と、その境界の電位の決め方を説明する。

## 境界から粒子を入れる

```toml
[particles.species.inflow]
surfaces = ["top"]
```

`surfaces` に書いた面から、毎 step、その種の粒子を入れる。その面から出ていく粒子は供給源へ戻るものとして消す。

| キー（`particles.species.inflow`） | 既定 | 意味 |
|---|---|---|
| `surfaces` | なし | 粒子を入れる面 |
| `density` / `number_density_cm3`・`number_density_m3` | 初期の密度 | 供給源の密度 |
| `temperature[_ev]` | 初期の温度 | 供給源の温度 |
| `drift_velocity[_m_s]` | 初期の平均速度 | 供給源の平均速度 |
| `target_density` / `target_number_density_cm3` など | 供給源の密度 | 密度を合わせる場合の目標 |

供給源の密度は、境界を横切る前の **全速度空間で数えた** 密度である。単位時間・面積あたりに入る個数は、内向きの法線速度の平均 μ と標準偏差 s から

```text
Γ = n [ s exp(−a²/2)/√(2π) + μ Φ(a) ]、  a = μ/s
```

で決まり、入る粒子の速度は (法線速度) × (Maxwell 分布) に従う。斜めの面、冷たいビーム、流れに逆らう成分も同じ式で扱う。
位置は面の中で、時刻は step の中で一様に散らす。毎 step の個数は期待値の整数部と端数の抽選で決めるので、個数の Poisson 雑音は入らない。

入れる量は固定で、箱の中の密度がそれに一致する保証は無い。シースで跳ね返された粒子が加わる分、密度は変わる。

初期に粒子を置かずに流入だけで始めるには、`distribution` の密度と `ppc` を 0 にし、`inflow` に密度を、`sampling` に重みを書く。

## 境界の電位

`[particles.reservoir.<面の名前>]` の `potential[_v]` で、流入の面を固定電位にする。上下の面では `fields.voltage_top`・`voltage_bottom` と同じものなので、
両方に書くなら値をそろえる。自由空間境界の開いた面には使えない。

上の面が 0 V で、そこがまだシースの途中にあるときは、面の電位と入ってくる分布がその場所のものと合わない。
箱を高くするか、「[上端を外側のシースにつなぐ](#上端を外側のシースにつなぐ)」で合わせる。

## 密度を合わせる

`mode = "density_matched"` にすると、境界の近くの層で測った密度が目標になるように、入れる量をゆっくり変える。

```toml
[particles.reservoir.top]
mode = "density_matched"
layer_offset_m = 5.0
layer_width_m = 10.0
tau = 200.0
```

| キー | 既定 | 意味 |
|---|---|---|
| `mode` | `fixed_flux` | `fixed_flux`（量は固定）か `density_matched`。`outer_sheath` は次の節 |
| `layer_offset[_m]`、`layer_width[_m]` | 0、1 | 境界から測る層までの距離と、層の幅 |
| `tau[_s]` | 100 | 調整の時定数。10 dt 以上 |
| `max_scale` | 100 | 入れる量の倍率の上限。下限はその逆数 |

面は平面でなければならない。step ごとに、重心が層の中にある四面体の密度を測り、倍率 exp(I) を次の式で動かす。

```text
I ← I + (dt/τ)(1 − 測った密度 / 目標の密度)
```

- 合うのは測った層の密度だけである。温度、分布の形、イオンが音速で入る条件、境界での電場 0 は課さない
- `tau` は、イオンが層を通り抜ける時間と表面が帯電する時間より十分長くする
- 層は、表面のシースと境界のすぐ下を避けて、密度の平らな所に取る
- 種ごとに独立に調整するので、合計の電荷がほぼ 0 になっているかは別に確かめる

経過は `reservoir.csv` に出る。`saturated` が 1 なら、倍率が上限か下限に達していて、目標に届いていない。

## 上端を外側のシースにつなぐ

`mode = "outer_sheath"` にすると、箱の上に続く 1 次元の定常シースを計算の途中で解き直し、上端の電位、粒子が戻る条件、入れる量と速度を合わせ続ける。
箱がシースの途中で終わってよいので、背の低い箱で済む。外側は [sheath-model](https://github.com/Nkzono99/sheath-model) が解く。
この機能には `-DTALUS_SHEATH_MODEL` を付けた build が要る（[build.md](build.md#外側のシースを使う)）。

```toml
[particles.reservoir.top]
mode = "outer_sheath"

[sheath]                         # 省略したキーは既定値
outer_model = "zhao"
update_interval_steps = 2000
update_start_step = 4000
```

例は [cases/outer_sheath.toml](../cases/outer_sheath.toml)。次の条件がそろわないと、計算は始まらない。

- `[normalization]` がある。外側の解は物理単位で解く
- 流入の面にするのは 1 つの平面で、そこから入るのは電子（電荷 −1）とイオン（電荷 +1）の 2 種だけ。光電子など、ほかの負の種は流入を持たない
- 電子とイオンの `inflow`（省略すれば初期の分布）に、**未擾乱の太陽風**の密度・温度・平均速度を書く。面での値ではない
- 上端の電位（`fields.voltage_top`、`potential`）は書かない。電位の 0 は未擾乱の太陽風になる
- 光電子は表面の設定（`surfaces.<名前>.emission`）から出す

### 1 回の更新

`update_interval_steps` ごとに、次の順で進む。間の step では、面の状態を変えない。

1. 上向きに面へ来た電子を全部、法線方向のエネルギー K ごとに数える。戻される電子も数に入れる
2. 面のすぐ下の電場 E を、間の全 step で平均する
3. 外側のモデルに 1 の分布を渡し、いまの電位の上下（`scan_span`）で、とりうる解を並べる
4. E と正味の電流 J が観測に最も近い解（χ² = ((E 外 − E 内)/σ_E)² + (J/σ_J)² が最小）へ、電位を `potential_relaxation` だけ動かす
5. 新しい解から、電子とイオンが戻る K のしきい値と、入れる量・速度の分布を決める

戻される粒子は、面で鏡のように反射する（法線速度だけ逆になる）。それ以外の粒子は消える。入る粒子は未擾乱の分布から選び、面までの電位差だけ加速・減速する。

`closure = "zero_current"` では、3 と 4 の代わりに、J = 0 の解のうち E が最も近いものを使う。

### 外側のモデル

| `outer_model` | 使う所 | 制限 |
|---|---|---|
| `zhao` | 日の当たる面。電子の密度は、上流で準中性になるように決まる | 型は A、B、C |
| `crossflow` | 同じく日の当たる面。太陽風の電子の分布と密度を固定する | 電子とイオンの密度と、面に垂直な平均速度が等しい |
| `rarefaction` | 低い太陽、夜側。イオンの法線速度が音速より遅い、または逆向き | 電子とイオンの密度が等しい。面の電位は負 |
| `finite_column` | 面の上 `column_height` で 0 V になる柱 | `column_height[_m]` が要る |
| `presheath` | 太陽風の電子の分布を固定し、プレシースを含める | 電子とイオンの密度が等しい |

密度と速度は 0.1 % まで違ってよい。そのときはイオンの値を使う。

### 主なキー

全部のキーは [Parameters.md](reference/Parameters.md) の `sheath` にある。

| キー（`[sheath]`） | 既定 | 意味 |
|---|---|---|
| `update_interval_steps` | 2000 | 更新の間隔。面を通る電子の数と電場の雑音が十分に小さくなる長さにする |
| `update_start_step` | 0 | この step まで面を動かさない。初期の配置が落ち着くまでの時間にする |
| `init_from_profile` | true | 初期の状態を、放出面から解いた解の、面の高さでの値にする |
| `height[_m]` | プラズマの体積 ÷ 面の面積 | 上の高さ。地形があるときは平均の高さになる |
| `initial_branch`、`initial_order` | `auto`、なし | 初期の解の型を 1 つに決める、または試す順を決める |
| `source_relaxation`、`field_relaxation`、`potential_relaxation` | 0.5、0.3、0.5 | 電子の分布、電場、電位を新しい値へ寄せる割合 |
| `max_step[_v]` | 0.1 V | 1 回に動かす電位の上限。流れ出る電子が急に変わって、その範囲に解が無くなったときは、いちばん近い解へ動く |
| `hold_chi_j` | 3 | 表面がまだ帯電の途中で J が大きい（雑音のこの倍率を超える）間は、電位を動かさずに待つ |
| `combined_max_chi2` | 10 | どの解も観測に合わない（χ² がこれを超える）間は、電位を動かさずに待つ。0 なら待たない |
| `hold_max_windows` | 10 | 上の 2 つで続けて待つ回数の上限。過ぎたら、いちばん近い解へ動き始める |

### 結果の見方

経過は `sheath.csv` に出る（[outputs.md](outputs.md#sheathcsv)）。

- `chi_field` と `chi_current` が 0 のまわりで ±2 くらいに収まり、`potential` が動かなくなれば、箱と外側がつながっている
- `gated` は、1 次元の解が箱の中と合わずに待っていること、`combined` で `chi2` が大きいのは、待つのをやめて合う解へ動いている途中であることを示す。
  地形があると、平らな地表から求めた初期の状態がずれるので、始めのうちに起きる。`combined_max_chi2 = 0` にすれば待たずに動く。`chi2` が下がらないときは、面の高さと型を見直す
- 面の高さを変えた計算で、表面の電位が変わらないことを確かめる

### 計算時間

外側の解は CPU だけで解き、rank で分担する（thread は使わない）。既定の `scan_span` と `scan_step` で、1 回の更新にかかる時間の目安は、
1 コアで `rarefaction` 0.3 秒、`crossflow` 8 秒、`zhao` 12 秒、`presheath` 80 秒、`finite_column` 180 秒である。rank が少ないときは `scan_step` を粗くする。

### 使うときの限界

- 外側は 1 次元で、定常で、衝突が無い。面は、地形の影響が横にならされた高さに置く。周期の幅 L の箱では、電位の横のむらは高さ z とともにおよそ exp(−2πz/L) で減る
- `closure = "zero_current"` は面の電場を合わせない。初期の状態がずれる地形の上では `combined` を使う
- 一様な磁場、太陽の動きは、外側の解に入らない
- `barrier_reflection = false` と `reservoir_injection = false` は、つなぎ方の一部を外して比べるためのもの

## 1 次元シースの解から設定を作る

箱の上端をシースの途中に置き、その電位と流入を計算の前に決めて固定するときは、`scripts/prepare_sheath_reservoir.py` を使う。外側の 1 次元の定常解から、
上端の電位と流入を求める。
Python の package [sheath-model](https://github.com/Nkzono99/sheath-model) を使う。

```bash
python scripts/prepare_sheath_reservoir.py upstream.opts --height 50 \
  --density 5e6 --electron-temperature 10 --ion-temperature 10 --ion-speed 4e5 --electron-drift 0 \
  --emission-current 4.5e-6 --emission-temperature 2.2 --branch A \
  --electron-species 0 --ion-species 1 --emitted-species 2 --metadata upstream.json
```

長さは m、密度は m⁻³、温度は eV、速度は m/s、電流は A/m² で渡す。`--height` は放出面から上端までの高さ、`--emission-current` は光の入射角を掛けた後の値。
書き出される option file には、上端の電位と、背景の電子・イオン・戻ってくる放出電子の流入が入る。
初期の配置、重み、壁の放出、`dt` は含まないので、ケースに書いて `-options_file upstream.opts` で重ねる。
規格化の基準は、イオンの密度と電子の温度で、`--reference-density`・`--reference-temperature` で変えられる。

使うときの限界は次のとおり。

- 平らな面の上の、定常で衝突の無い 1 次元の解である。上端は、地形の影響が横にならされた高さに置く
- 入ってくる粒子は、個数の流束を合わせた半 Maxwell 分布で近似する。密度、圧力、エネルギーの切れ目は一般に一致しない。
  電子にドリフトが無く、上端が電位の谷より上にある場合（Type A）だけ、形も一致する
- イオンは流体の密度と速度から作った分布で、もとの理論が速度分布を決めるわけではない
- 書き出した値は計算の間変わらない。箱の中に合わせて更新するには `mode = "outer_sheath"` を使う
- 光電子と二次電子を別々の温度で解くことはできない
