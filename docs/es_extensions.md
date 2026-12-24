# 流入・表面物理・電位境界・並列 restart

2026-11-07 の静電 PIC 拡張。従来の P1 四面体 FEM と誘電体局所帯電に加え、
下記を実装した。いずれも規格化単位で入力する。材料の実測値や定常 sheath の
再現性を、数値試験の成功だけで保証するものではない。

## 粒子種、分布と継続流入

`-nspecies N` と `-species_0_*` … `-species_{N-1}_*` を使う。

| suffix | 意味 |
|---|---|
| `name` | 英数字、`_`、`-` からなる識別名 |
| `charge`, `mass` | q/e、m/me。非零電荷、正の質量 |
| `density` | 初期ロードの n/n0。0 なら初期粒子なし。inflow_density の既定値も与える |
| `ppc` | plasma tetra 当たりの平均初期粒子数。0 なら初期粒子なし |
| `temperature` | Cartesian 3 成分の温度 `Tx,Ty,Tz`、単位 kB T0 |
| `drift` | 平均速度 `ux,uy,uz`、単位 v0 |
| `weight` | 初期粒子・流入・放出の共通 weight（既定equal mode）。0 は自動決定 |
| `inflow_tags` | 連続供給する外部面タグ、例 `11` または `10,11` |
| `inflow_density` | 流入 Maxwell 分布の全空間密度規格化。既定 density |
| `inflow_temperature`, `inflow_drift` | 流入の3成分温度・ドリフト。既定は各ロード値 |
| `inflow_target_density` | density_matched mode の測定層の目標全密度。既定 inflow_density |

初期ロードは `-init_weight equal` が既定で、種ごとに共通weightを使う。
自動値は `density*plasma全体積/(plasma要素数*ppc)`、セルの個数は体積に応じた
確率的丸めで決める。`-init_weight volume` では従来の各セルppcと
`weight=density*cell_volume/ppc` を使い、明示weightは新生粒子だけに適用する。
密度0の放出専用種では明示weightの指定を推奨する。
[乱数・表面台帳・平均窓・追加HDF5 schema](surface_observables.md)を参照。
従来の `-ppc`, `-density`, `-ion_mass`, `-ion_temperature` は最初の2種の既定値を与える。

速度分布は平均 u、共分散 `C=diag(Tx,Ty,Tz)/mass` の Maxwell 分布。
任意の分布表や非対角共分散、非 Maxwell 分布は含まない。境界ではその分布の
入射流束をサンプリングする。内向き単位法線 n に対し、

```text
mu = n.u, s² = n.C.n, a = mu/s
Gamma = density * [s exp(-a²/2)/sqrt(2pi) + mu Phi(a)]
p(v at entry) proportional to (n.v) f(v), n.v > 0
```

斜め面でも法線速度と接線速度の条件付き相関を保持する。冷たいビームと流れに逆らう
tail も扱う。三角形上の位置と step 内の出生時刻は一様。
期待個数 `Gamma*area*dt/weight` の整数部と端数の Bernoulli 抽選を使う。
平均流束を満たす手法であり、個数の Poisson shot noise を模擬する設定ではない。
流入タグに指定した面から出る粒子は reservoir へ戻し、表面則は適用しない。
流入分布には `inflow_*` を使い、初期ロードには `density/temperature/drift` を使う。
固定流束が既定であり、入力密度は領域内の定常密度を保証しない。
`-reservoir_<tag>_potential`、密度制御、1次元シース解を使う前処理とその限界は
[上流 reservoir](reservoirs.md)を参照。10/11 の potential は voltage_bottom/top の別名で、
同時に異なる値を指定すると起動時に拒否する。

## 表面放出・反射・エネルギー損失

`-surface_30_*` のように面タグごとに指定する。既定タグ集合は 10,11,20,30,50。
`-floating_tags` のタグも自動的に表面則の対象へ加える。浮遊面からの光・熱・二次放出は
物体全電荷を更新し、節点局所電荷へ蓄積しない。設定は [浮遊導体](floating_conductors.md) を参照。
tag 20 は既定で鏡面反射、10/11/30 は吸収、50 は外部 reservoir への流出。
周期面は内部で tag 40 とし、表面則を適用しない。

| suffix | 意味 |
|---|---|
| `specular`, `diffuse`, `backscatter` | 鏡面、Lambert 拡散、入射方向への逆反射の確率 |
| `energy_loss` | 反射時に失う運動エネルギーの割合、0〜1 |
| `emitted_species` | 放出する負電荷種の index |
| `photo_flux`, `thermal_flux` | 光電子・熱電子の指定数流束、単位 n0 v0 |
| `photo_temperature`, `thermal_temperature` | 放出速度の温度、単位 kB T0 |
| `light_direction` | 光の進行方向。既定0ベクトルなら面によらない指定流束 |
| `yield_max`, `yield_peak_energy`, `yield_threshold` | 二次電子収量のパラメータ |
| `secondary_temperature` | 二次電子の放出温度 |

反射確率の和は1以下。残りは吸収。拡散方向は内向き法線から `cos(theta)` 分布、
反射後の速度の大きさは `sqrt(1-energy_loss)` 倍になる。これは表面散乱であり、
体積中の中性粒子衝突、Coulomb 衝突や電離は未実装。

光の進行方向を指定した場合、光電子流束に
`max(n_out_plasma . light_direction/|light_direction|, 0)` を掛ける。
さらに既定で、全境界・界面の遮蔽を ray tracing した `lit_fraction` を掛ける。
`-photo_shadowing false` で旧来の cosine のみへ戻せる。
標本数は `-photo_shadow_samples`（既定65）。0ベクトルの指定流束は影を適用しない。
周期境界・再開・精度の仕様は [光電子の幾何学的遮蔽](photo_shadowing.md) を参照。
熱電子は指定流束と温度から放出し、
Richardson–Dushman 則や仕事関数からの流束計算、材料の熱伝導は含まない。
放出速度は指定温度の内向き半 Maxwell **流束分布**。

二次電子収量は `x=(E-yield_threshold)/yield_peak_energy` に対し、
`delta=yield_max*x*exp(1-x)`（x>0、それ以外0）。E は入射粒子一個当たりの
運動エネルギー。マクロ粒子の weight 比で放出個数を換算し、反射した一次粒子にも
入射イベントとして適用する。この初版は入射角・入射種によらない指定曲線であり、
特定材料の経験式や ion-induced yield を校正済みという意味ではない。

吸収・放出は衝突点の P1 形状関数で面の自由電荷を増減する。
負電荷を放出すると表面に正の自由電荷が残る。10/11では電極収支へ記録し、
固定電位の load へ戻さない。20の絶縁外壁の吸収電荷も保持する。
外部面でのゼロ normal flux は自由表面電荷がない場合の自然境界であり、
20に電荷を置くと対応する境界 load が加わる。

### 帯電を速める倍率

絶縁体の表面は、プラズマの時間よりずっと遅く帯電する。`-surface_charging_factor k`（ケースでは `surfaces.charging_factor`、既定 1）は、
誘電体と浮遊導体が粒子から受け取る電荷と、放出で残す電荷の両方を k 倍して蓄える。EMSES の `grad_coef`（`grad_type = "constant"`、
`smooth_coef = 1`）と同じ定義。固定電位の電極には掛けない。

- 電流が 0 になる定常状態は k によらない。途中の時刻と経路は k で変わるので、時刻を k 倍して読み替えない
- k が大きいと、1 step に増える電位が粒子の応答より速くなる。1 と比べて、使う k の影響を確かめる
- 余分に蓄えた電荷 (k−1)·q は外から来たものとして `q_external` に入れ、`charge_defect` の検査は同じ厳しさで働く。
  `surface.csv` と指数平均の流束は、粒子が運んだ量のまま
- 再開のときに変えられる。速めて定常に近づけた state から `-surface_charging_factor 1` で続けると、残りを本来の速さで計算できる

## 一様固定磁場と時間積分

`-magnetic_field Bx,By,Bz` を指定する。B の単位は `me/(e*t0)`。
外部 B は一様・時間一定。磁場の格子データ入力、自己磁場、Maxwell 更新は含まない。

完了時刻の位置と速度を保持し、Lorentz 半 step → 軌跡追跡 → Poisson solve →
Lorentz 半 step の対称分割を行う。各 Lorentz 更新は Boris 回転を用いる。
B=0では従来の velocity Verlet に戻る。標準の半整数時刻速度を保持する
leapfrog と同一の格納規約ではない。
[Boris 回転の一次資料](https://docs.plasmapy.org/en/stable/api/plasmapy.simulation.particle_integrators.BorisIntegrator.html)。

新生粒子は出生後の残り時間だけ進める。衝突時速度は保持した局所 E/B を用いて
衝突時刻に補正し、反射後の残り区間を再開する。曲がった軌道を追跡区間内では
直線近似するため、gyro 半径、格子幅、衝突近傍について dt 収束を確認する。

## 周期境界

`-periodic 1,1,0` は x/y を周期、z を従来の境界とする。
軸に垂直な対向面で節点座標と三角形接続が対応している必要がある。
非一致・回転・非平面の周期面や mortar 補間は扱わない。

幾何頂点 ID と場の DOF ID を分離し、対向面の φ を同じ自由度に写す。
粒子は面交差で座標に周期長を加減し、対向 tetra の所有 rank へ渡す。
複数周回と途中の負荷分散を扱う。全周期の初期例では `-dielectric false` を使える。

Dirichlet 面がない場合は定数 nullspace を除き、φ の自由度の平均を0にする。
総 load が非零なら入力エラー。`-neutralizing_background true` を明示すると、
計算体積全体に一様な密度 `-Q/volume` を加える。この背景は粒子や面電荷を変更せず、
`q_background` へ記録する。誘電体を含む場合も体積全体への中和なので、
意図した物理モデルかを判断して使用する。

## 自由空間の電位境界

`-free_space true` は外側の閉境界を tag 50 に変え、外部の無電荷・真空 Laplace 問題と
結合する。無限遠 φ=0であり、計算箱の外壁に φ=0を課す方式ではない。
内部誘電体の分極も FEM の係数を通じて結合する。
内部の穴の導体タグ10/11と指定電位は保持する。周期方向との同時指定、対応する導体面のない
電極電位の指定は拒否する。境界の分類と捕捉反射の近似は [診断仕様](defect_fixes.md) を参照。

内部から外向きの法線 n、外部 `t=partial_n(phi)` とし、

```text
K phi - M t = load
(1/2 - K_BEM) trace(phi) + V t = 0
G(x,y) = 1/(4 pi |x-y|)
```

境界電位は体積 P1 の trace、t は三角形ごとの定数、collocation 点は面重心。
自己面の弱特異積分は Duffy 変換、他の面は Gauss 積分を使う。
PETSc MatNest と GMRES で連成解を求め、外部エネルギー
`-1/2 integral_Gamma(phi*t)` も場エネルギーに含める。
結合の符号・外部表現は [NG-BEM の FEM–BEM 例](https://weggler.github.io/ngbem/demos/FEMBEM_Capacitor.html)
を参照した。本実装の collocation を、その Galerkin 法と同じ安定性・精度とはみなさない。

**初版は境界密行列を用いる参照実装**。境界幾何は各 rank に複製し、行列行は分散する。
境界面数 Nb に対する行列記憶と matvec は O(Nb²)、組立にも面間積分の費用が掛かる。
`-bem_max_faces`（既定8192）は面数のガードであり、メモリ確保の保証ではない。
通常の CG/GAMG 経路の性能結果を、この GMRES 経路へ適用しない。
`-exterior_ksp_*` / `-exterior_pc_*` で solver を設定できる。
大規模な開放境界には FMM/H-matrix と適切な block preconditioner が後続課題。

後続拡張で `-bem_matrix_free true` を追加した。境界を rank 間で巡回し、密行列と
全境界幾何の複製をなくす。計算量は二乗のままで、反復ごとに積分する。
[設定と制約](hybrid_parallel.md)を参照。現行checkpointはPCG64のschema v2で、
`/run/schema_step_flags` はmatrix-free flagを含む6要素。

粒子は計算境界の外へ出ると reservoir へ移り、戻ってくる軌道は追跡しない。
外部電位の無限遠条件と粒子の計算領域の打切りは別の近似である。

## 電荷・エネルギー診断

毎 step、以下を検査する。

```text
Q_plasma + Q_surface + Q_electrode - Q_external = Q_initial
sum(FEM load) = Q_plasma + Q_surface
```

`Q_external` は流入で増え、流出で減る符号付き電荷。帯電の倍率を使うと、余分に蓄えた電荷もここに入る。
`external_energy` は同じ意味の運動エネルギー流入出、`emitted_energy` は表面から
新生した粒子の運動エネルギー、`reflection_heat` は反射時の損失、
`absorbed_kinetic_energy` は吸収した運動エネルギー。
これらは累積値。電極電源仕事や材料の内部エネルギーまで含む閉じたエネルギー収支ではない。
`drift_seconds` は流入・放出、最初の Lorentz 更新と軌跡追跡・移送を含む時間。

## 並列 HDF5 と checkpoint/restart

parallel HDF5 C library が必要。PETSc 自体の HDF5 有効化には依存しない。
全 rank が同じ順で metadata と hyperslab I/O を呼ぶ。
全粒子・全体積 mesh・全電位を root へ集約しない。
[HDF Group の parallel HDF5](https://support.hdfgroup.org/documentation/hdf5/latest/_intro_par_h_d_f5.html)。

`-output_format hdf5` が既定。`vtk` は従来形式、`both` は両方、`none` は最終 state も含めて書かない（計時用。`-checkpoint_every` の保存は残る）。
HDF5 は保存単位ごとに `state_00000020.h5` と ParaView 用 `.xdmf` を作る。
`-output_every N` で通常出力、`-checkpoint_every N` で追加の HDF5 保存を行う。
同じ step に重なる場合は一度だけ保存する。現行schema v2の完了したHDF5 stateは再開可能。
旧SplitMixのv1はPCG64として読み替えず拒否する。[乱数と互換性](random_numbers.md)を参照。

| dataset group | 内容 |
|---|---|
| `/configuration` | 種・表面則・seed、乱数方式・stream割当名、周期条件、mesh 規模・範囲 |
| `/run` | schema version、step/time/dt、誘電率・電位・初期電荷、累積収支、完了印 |
| `/partition` | 保存時のセル・場 DOF・粒子の rank 区間 |
| `/cells` | Morton 順の幾何・接続・場 DOF・隣接/周期 shift、材料・面タグ、面の節点 load、出生カウンタ、可視化場 |
| `/nodes` | 場 DOF 順の代表頂点・座標・境界タグ・電位 |
| `/particles` | ID、種、セル、位置・速度、weight/q/m、PCG64状態 `[Nparticles,2]` uint64 |
| `/surface` | plasma に接する物理面の三角形、タグ、自由電荷・平均面密度・法線 E |

ファイルには little-endian の float64/int64/uint64/int32 を使う。
Particle/Cell の C++ struct や padding を disk に保存しない。
幾何出力は四面体ごとに4頂点を並べるため座標は重複する。共有節点の field DOF と
周期の幾何頂点を混同しない形式であり、節点共有によるファイル圧縮は後続課題。

保存は完了 step のみ。`.tmp` を排他的に作成し、全 rank の close 後に rename する。
不完全な `.tmp` は resume 対象にならず、既存ファイルは上書きしない。
クラッシュ後の一時ファイルは、当該ジョブが停止済みと確認してから整理する。
完了した `.h5` は manifest が失われても再開できる。

```bash
# 計算ノード上の通常 MPI 環境での例
mpiexec -n 4 ./build/talus -options_file cases/driven_charging.opts
mpiexec -n 2 ./build/talus \
  -restart runs/driven_charging/state_00000100.h5 \
  -steps 400 -output runs/driven_resume -checkpoint_every 50
```

KUDPC ではそれぞれ別の `tssrun ... --rsc p=4:t=1:c=1` / `p=2:t=1:c=1` で起動する。
再開時の `-steps` は追加回数でなく**絶対最終 step**。省略時は保存 step +20。
元の physics options file を再指定しない。mesh、dt、種、表面則などの上書きは拒否し、
保存設定を復元する。出力先、保存間隔、最終 step、負荷分散、solver options は変更可能。
負荷分散と solver の実行制御は checkpoint の物理設定に含めず、再開時の指定または
既定値を使う。同じ rank 数の再開では保存した分割をそのまま使い、`-balance_every` の時点で調整する。
診断 CSV は再開先に新しく作り、保存時点を先頭行とする。累積収支は引き継ぐ。

同じ rank 数なら保存した分割を復元し、異なる rank 数なら Morton 区間と場 DOF を
再配分して分散読込する。粒子は新しいセル owner へ移送し、最初の step の前に粒子の仕事量で
分割し直す（`-balance_initial false` で止められる）。
Poisson 行列・preconditioner は再構築し、保存した粒子・面電荷から場を再度解く。
粒子 ID は元のセル ID とセル別32-bit出生カウンタの組合せ。負荷分散でカウンタも移す。
一セルの累積生成数が2^32に達した場合は継続せずエラーにする。

乱数状態を保存するが、異なる分割では衝突処理順や浮動小数の和の順が変わりうる。
任意の長時間・確率的二次電子増殖の軌道まで bitwise 一致するという契約ではない。
検証ケースでは全粒子 ID・乱数・出生カウンタの一致と物理状態の許容誤差を別々に比較する。

## 実行例と検証

- `cases/driven_charging.opts`: 異方的 drifting reservoirs、光・熱・二次電子、反射、B。
- `cases/periodic.opts`: 全周期、3粒子種、異方性、ドリフト、B。
- `cases/free_space.opts`: 球形誘電体と自由空間電位、全面 reservoir、光電子。

例の材料係数・密度・流束は動作例であり、特定の天体・材料を表す校正値ではない。
追加 suite は `-verify_extensions -verify_directory DIR`。境界単体や IO 単体、
解析解・rank 比較のコマンドと結果は [拡張検証記録](es_validation.md)に記載する。
