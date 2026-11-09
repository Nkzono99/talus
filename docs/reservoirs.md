# 上流 reservoir とシース境界

初期ロード、境界から来る粒子分布、境界の電位を独立に指定できる。
領域の上端がシースの途中にある場合は、外部の1次元解に整合する電位と流束を与える。
密度だけを一定にしたい場合は、任意の平面流入タグに対する遅いフィードバックを選べる。
すべての solver オプションは[規格化単位](design.md)である。

## 流入と初期ロード

| 種ごとの suffix | 既定 | 意味 |
|---|---|---|
| `inflow_density` | `density` | 全 Maxwell 分布の密度規格化。非負 |
| `inflow_drift` | `drift` | Cartesian 平均速度、3成分 |
| `inflow_temperature` | `temperature` | Cartesian 温度、非負の3成分 |
| `inflow_target_density` | `inflow_density` | 制御層で測る入射・戻りの両方を含む全密度。正 |

例えば `-species_0_density 0 -species_0_ppc 0 -species_0_weight 0.001
-species_0_inflow_density 1 -species_0_inflow_tags 11` は空の領域へ注入する。
`density/temperature/drift` は初期ロードだけを決め、`inflow_*` の省略時には従来の挙動を保つ。
weight の自動決定は従来どおりロード密度・ppc・全プラズマ体積に基づくため、空から始める場合は
明示 weight を推奨する。流入速度は [Maxwell 入射流束](es_extensions.md)から標本化し、
面内位置と step 内出生時刻の規則、セルごとの出生 ID、粒子の152-byte構造は変わらない。

## 指定電位

`-reservoir_<tag>_potential V` は、そのタグの全節点に Dirichlet 値を与える。
少なくとも1種がそのタグを `inflow_tags` に含める必要がある。10/11/20/50 または非予約の正整数タグを使う。
電位指定面は外部プラズマ面に限る。非予約タグは Gmsh の外部面に指定する。
1/2/30/40 は流入タグにできない。

- tag10/11 は `-voltage_bottom/-voltage_top` の別名。両方指定した場合は数値が一致する必要がある。
  reservoir 側だけを指定すれば、対応する電極値も同じ値として保存する。
- 同じ節点を異なる固定電位で拘束する指定は拒否する。浮遊導体は流入に使えず、指定電位面との接触も拒否する。
- tag50 の Dirichlet と `-free_space true` の FEM–BEM は併用できない。
- 省略時は従来の場の境界条件を保持する。10/11 の既定電位は0、20/50は通常FEMでは自然境界。
- 電位を設定しても reservoir/open 面の光学的な透明性は変わらない。光電子の遮蔽判定は粒子境界の役割で決まる。

## 密度を合わせる mode（暫定）

| タグごとの suffix | 既定 | 意味 |
|---|---|---|
| `mode` | `fixed_flux` | `fixed_flux` または `density_matched` |
| `layer_width` | 1 | 測定層の幅、正の長さ |
| `layer_offset` | 0 | 境界から層までの内向き距離、非負 |
| `tau` | 100 | 積分制御の時間尺度、`tau >= 10 dt` |
| `max_scale` | 100 | 注入流束倍率の上限。下限はその逆数、`1 < max_scale <= 10^6` |

`layer_*`、`tau`、`max_scale` は density_matched 専用。設定したタグは同じ法線を持つ平面の
外部プラズマ境界でなければならない。測定対象は、境界からの距離 d が
`offset <= d < offset+width` を満たす**重心を持つプラズマ四面体全体**である。
そのセルに属する粒子の weight 総和を、対象セルの体積総和で割る。切断四面体の積分は行わないため、
層の端はメッシュ依存である。幅を何層か以上にし、cell center/実体積を確認する。
タグの面内射影によるマスクは行わず、その深さ帯の全プラズマセルを測る。
局所的な入口パッチに限定した制御層や曲面に沿った層は未実装である。
表面シースや source sheath を避けた plateau を目標とする場合には offset を明示する。

各流入タグ・種について、注入流束に掛ける正の倍率 `a=exp(I)` を持つ。
step k の開始時に step k−1 の完了粒子を測り、次の式で更新してから注入する。

```text
n_measured = sum(weight of species in selected cells) / V_layer
I_new = clip(I_old + dt/tau * (1 - n_measured/n_target), -log(max_scale), log(max_scale))
Gamma_new = exp(I_new) * Gamma_Maxwell(inflow_density, inflow_drift, inflow_temperature)
```

初期値は I=0。密度が目標の半分なら、時間 tau の間の log 倍率増分は0.5となる。
クリップは積分器の飽和防止も兼ねる。追加の低域フィルタや粒子削除・再重み付けは使わない。
時間尺度は層と領域のイオン通過・帯電応答より十分長く選ぶ。`10 dt` は数値的な最小条件であり、
動的安定性の保証ではない。暫定の既定 tau=100 は任意の系へ適合する値ではない。
同じ種を複数の制御タグへ注入する場合、目標密度は種ごとに共通、積分器はタグごとに独立である。

飽和しない定常状態では平均密度誤差が0になる。一方、分布の温度・形、Bohm入口速度、境界電場0、
シースの外の全領域の密度は拘束しない。層が不適切、ノイズが大きい、tauが短い、供給限界に達する場合は
振動や定常誤差が残る。各種は独立制御なので、多種の合計準中性も別途検査する。

### 浮遊壁の比較対象

放出なし、1次元、単調電位、ドリフトなし、イオンがすべて壁に届く場合は、定常の電流平衡が
`(phi_wall-phi_reservoir)/Te = log(Gamma_i/Gamma_e)` を与える。
同密度の固定流束・Ti=Te・mi/me=100 では **−log(10)=−2.302585**（レビュー BENCH-06）。
制御時は、最終的に得られた電子/イオンの倍率を流束へ含めてこの式と比較する。
元の倍率1の数値へ必ず一致する仕様ではない。

Bohm 流入＋presheath の教科書値 **−1.730220**（同条件の BENCH-05）は別の源条件である。
密度のフィードバックだけでその入口速度や presheath を作るわけではない。
Schwager–Birdsall 型（BENCH-07）の E(source)=0 も課していない。
壁電位だけでなく、実測密度、流束比、source sheath の電位差を併記する。

## 診断と restart

制御を使うと `reservoir.csv` を毎step出力する。tag/species、更新回数、測定時刻、測定/目標密度、
log倍率・倍率、層体積、飽和フラグを記録する。初期行は updates=0で未測定、以後の測定時刻は表示stepの1step前。
再開先の先頭行は保存状態をそのまま出し、更新しない。

checkpoint schema v2に optional な `/run/reservoir_schema`（1）、`reservoir_keys`（tag/speciesの組）、
`reservoir_values`（log倍率/測定密度/層体積の組）、`reservoir_updates` を追加した。
設定は `/configuration/physics_options` に保存する。制御状態は全rankに複製し、再分割では動かさない。
層の幾何を再構築して体積を照合し、保存した体積で再開する。更新回数・キー・配列長・非有限値・範囲も検査する。
制御が有効なのに状態が欠けている checkpoint は拒否する。
旧checkpointは既定の固定流束で読める。再開時に `species_*` や `reservoir_*` を上書きすることはできない。

等weight粒子の密度は整数個数のMPI和から計算し、rank/thread数に依存する総和丸めを避ける。
旧volume-weight粒子はlong doubleで総和する。任意の可変weightや場の丸めで変わる衝突を含む、
長時間の軌道までbit再現を保証するものではない。

## sheath-model から流入設定を作る

`scripts/prepare_sheath_reservoir.py` はインストール済みの `sheath_model`、または
`--sheath-model-path` で指定した読み取り専用checkoutを import する。パッケージの実装を複製しない。
現行 Python API の `FixedEntryParams/SheathSolver` を使い、J=0の1次元定常解をHで評価する。

```bash
# KUDPCではこのPython実行も計算ノードで行う。Hと速度はSI、温度はeV。
python scripts/prepare_sheath_reservoir.py upstream.opts \
  --sheath-model-path /path/to/sheath-model --height 50 \
  --density 5e6 --electron-temperature 10 --ion-temperature 10 \
  --ion-speed 4e5 --electron-drift 0 --ion-pressure-factor 3 \
  --emission-current 4.5e-6 --emission-temperature 2.2 --branch A \
  --electron-species 0 --ion-species 1 --emitted-species 3 --metadata upstream.json
```

既定はこの月面法線入射条件。`emission-current` は照射cosineを掛けた後の外向き電流の大きさ。
質量はkg、Hは放出面からのm。背景電子ドリフト・イオン速度は内向きを正とし、出力の速度は−zへ向ける。
出力は `phi(H)/T_ref` と、各集団の実際の**内向き数流束**に一致する半Maxwell流入。
背景電子はfree+reflected incoming、イオンは流体密度と速度から、放出電子はcaptured returningを使う。
Type Aの極小より上では戻り光電子の流入は0となる。全背景電子密度やambient ion densityを、
Maxwell分布の規格化 `N_e` と取り違えない。

規格化は既定 `n_ref=ion_density`、`T_ref=electron_temperature`、質量基準は実電子質量。
`v_ref=sqrt(e T_ref/me)`、`lambda_D=sqrt(epsilon0 T_ref/(n_ref e))`。
別の規格化には `--reference-density/--reference-temperature` を指定する。
フラグメントを読み込む前に、対応するmesh、nspecies、各種の初期density/ppc/weight、壁の放出設定を用意する。
出力には流入タグ・電荷・質量も含まれるが、初期ロード、surfaceの光/二次放出則、dt等は変更しない。
既存optsの後に生成した内容を追加するか、PETSc options fileを用いて結合する。
既存の出力ファイルへの上書きは拒否する。

### 適用限界（暫定）

- 平面・+z上端・1次元・定常・無衝突の準備処理。EMSESの窓ごとの外部シース更新や障壁反射を移植したものではない。
- **切断分布は半Maxwell流入で近似する。** 数流束を合わせても、密度、圧力、高次モーメント、エネルギーcutoffは一般に一致しない。
  無ドリフト電子・Type Aの上側・phi(H)<0では入射半Maxwellは厳密な形になる。
  極小の下やType B、ドリフト電子は近似誤差が大きくなりうる。
- 温かいイオンの1Dモデルは流体でありVDFを決めない。局所の流体速度と入力温度のdrift Maxwellianに近似し、
  密度規格化は半空間流束を保つように求める。
- 現行Pythonモデルの放出集団は1個の集約Maxwell源。`--emission-kind photoelectron|secondary` で由来を明記でき、
  戻る集団の流入も出す。異温度の光電子と二次電子を独立に解くAPIや自己無撞着なSEE yield closureは含まれない。
  この場合に架空の追加種を生成しない。
- Hがpackageの物理profile範囲外なら拒否する。ゼロ電位のtailを人工的に継ぎ足さず、探索失敗時も入力やbranchを勝手に変えない。
- Hは横方向の地形擾乱が十分小さく、切断分布の近似が妥当な位置に置く。月面Type Aの50 mでの検証は任意の短い列や3D地形の保証ではない。

## 検証

`-verify_reservoirs`（`-verify_extensions`にも含む）は非予約タグの線形電位解、ロードと独立の320個の冷たい流入、
密度誤差に対する積分器の応答・飽和脱出・checkpointの継続を検査する。
`tests/test_sheath_reservoir.py` は実packageとの単位/流束整合、戻る二次電子、範囲外・不正入力を検査する。
実行結果は [検証データ](results/reservoir_validation.json) を参照。

2026-11-09の準1次元試験では、Ti/Te=1、mi/me=100、H=25、dt=.05、tau=200、
制御層z=17..21、target=1としてt=2200..3000を平均した。

| 測定量 | 電子 | イオン |
|---|---:|---:|
| 制御層の平均密度 | 1.00743 | 1.00151 |
| 独立なplateau z=10..17の平均密度（8 snapshot） | 0.99849 | 0.99937 |
| 注入流束の平均倍率 | 5.09005 | 5.36499 |

壁電位の時間平均は−2.25174、制御後の流束比を使うBENCH-06は−2.24994（差−0.00180）。
BENCH-05の−1.73022との差は−0.52152である。
plateau電位は約−1.52663、全電位降下の約68%がsource側に残る。
この試験は密度の回復と流束平衡を検証し、source sheathの消失は示さない。

月面Type A、H=50 m、t=125..250の表面電位平均は、manual設定で7.048474 V、
生成設定で7.045508 Vとなり、差は−0.002965 V（要求の0.01 V以内）。
sheath-modelの7.047833 Vに対する生成設定の差は−0.002325 V。
同じ時刻区間の差から求めたblock標準誤差は約0.00165 Vであり、
長時間drift・h/dt/粒子数・半Maxwell近似による系統誤差の上限ではない。

前処理のPython検証は、計算ノードでpackageを参照できる環境を用い、
`python -m unittest discover -s tests -p test_sheath_reservoir.py` として実行する。
