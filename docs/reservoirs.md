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
箱を高くするか、下の「1 次元シースの解から設定を作る」で合わせる。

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
| `mode` | `fixed_flux` | `fixed_flux`（量は固定）か `density_matched` |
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

## 1 次元シースの解から設定を作る

箱の上端をシースの途中に置くときは、`scripts/prepare_sheath_reservoir.py` が、外側の 1 次元の定常解から上端の電位と流入を求める。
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
- 計算を始めた後に、外側の解を更新することはしない
- 光電子と二次電子を別々の温度で解くことはできない
