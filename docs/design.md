# 数値モデルと実装設計

## 物理モデルと単位

三次元の collisionless electrostatic Vlasov–Poisson 系を kinetic 電子・イオンで近似する。
磁場、Maxwell の時間発展、衝突、放出、体積電離、電気伝導、誘電体中の自由電荷輸送は含めない。
誘電体は線形・等方・時間一定の相対誘電率を持つ。吸収された自由電荷は衝突位置の
界面に留まり、誘電分極は Poisson 演算子の係数で扱う。

規格化基準を密度 n0、電子温度 T0、電子質量 me とする。
L0 = sqrt(epsilon0 kB T0 / (n0 e²))、t0 = sqrt(epsilon0 me / (n0 e²))、
v0 = L0/t0、phi0 = kB T0/e。入力座標は x/L0、時刻は t/t0、電位は phi/phi0。
電荷単位 Q0 = e n0 L0³、面密度単位 sigma0 = e n0 L0、
電場単位 E0 = phi0/L0、エネルギー単位 U0 = n0 L0³ kB T0。
コードの electron charge=-1、mass=1、ion charge=+1、mass=`-ion_mass`。
`-density` は n/n0、`-ion_temperature` は Ti/T0。電子の各速度成分は標準偏差 1。
マクロ粒子の `weight` は、その粒子が代表する物理粒子数を n0 L0³ で割った値。
出力はすべてこの規格化単位であり、SI への暗黙変換はしない。

初期状態は有限のプラズマ。外部から補充しない。上側電極と誘電体への吸収で
粒子数が減る transient charging ケースであり、定常 sheath の供給境界ではない。

## 誘電体界面と Poisson

プラズマ Ωp と誘電体 Ωs の両方で φ を解く。n は誘電体からプラズマへ向かう法線。

```text
-div(epsilon_r grad(phi)) = rho       in Ωp ∪ Ωs
E = -grad(phi)
[phi] = 0                            on Γ
n · (epsilon_p E_p - epsilon_s E_s) = sigma_free
phi = prescribed potential           on electrodes
n_outer · epsilon E = 0              on other outer walls
```

連続 P1 基底 Ni に対し、Dirichlet の試験関数を除いた弱形式は

```text
Kij = ΣT epsilon_T |T| grad(Ni) · grad(Nj)
bi  = Σparticles (charge * weight) Ni(xp) + Σsurface_hits (charge * weight) Ni(xhit)
K phi = b
```

体積分布を検証用に与える場合は ∫rho Ni dV を加える。
吸収自由電荷の項は **正符号**。界面電荷を Neumann の外部境界条件だけで近似せず、
誘電体側にも自由度を置いている。固定電位は列と行を対称に消去し、非零電位の
`K * phi_boundary` を RHS から引く。CG の対称性を維持する。

PETSc COO で要素行列を組み立て、CG + GAMG を既定とする。
マトリクスと AMG hierarchy は粒子 step ごとに作り直さない。
`-ksp_*`, `-pc_*` で変更できる。未収束は実行失敗とし、真の残差も毎 step 記録する。
pure Neumann、切り離された mesh component、無効・退化要素は MVP では拒否する。

## 粒子と表面電荷

要素内の barycentric 座標 λi が P1 形状関数になる。
電荷は `q w λi` を節点の **load** に置く。これを節点体積で割った density と
混同しない。力は同じ電位基底から `E = -Σ phi_i grad(Ni)` を計算する。
この組合せは離散ポテンシャルの粒子位置微分と一致する。有限 dt における厳密な
エネルギー保存や一般格子の自己力消失を主張するものではない。

初期場を解いた後、時間刻みは以下の velocity Verlet とする。

1. v(n+1/2) = v(n) + (q/m) E(x(n)) dt/2
2. x を v(n+1/2) で dt だけ進め、各要素面との最初の交差を順に処理する。
3. 残存粒子と蓄積した界面電荷を配置し直して φ(n+1) を解く。
4. v(n+1) = v(n+1/2) + (q/m) E(x(n+1)) dt/2

軌跡端点の内外判定だけで吸収を決めない。面交差パラメータを barycentric 座標の
線形変化から求め、長い step も複数要素・複数 rank に分割して辿る。
誘電体に衝突した粒子は除去し、衝突面の三節点へ衝突位置の形状関数で電荷を移す。
表面電荷は plasma 側の face owner が一度だけ保持する。全表面を各 rank に複製しない。
絶縁した外壁は specular reflection、固定電位電極は吸収とする。
固定電位電極で吸収された電荷は `q_electrode` に記録し、固定 φ の RHS へは戻さない。

`q_electrode` は粒子の吸収収支であって、電極の誘導電荷や電源電流の全量ではない。
検査する保存量は `Q_plasma + Q_surface + Q_electrode = Q_initial`。
この総電荷収支と毎 step の Poisson solve は、Maxwell PIC の離散連続の式を満たす
current deposition の代用にはならない。

吸収時の運動エネルギーは half-step の速度で記録する。連続時間の衝突時刻における
速度を再積分していないため、衝突エネルギーに全域で二次精度を保証しない。
二次電子放出の閾値・分布を追加する段階で改善する。

## メッシュ・材料の入力契約

Gmsh 2.2 ASCII (`gmsh geometry.geo -3 -format msh2`) を受け付ける。
一次 tetrahedron (type 4)、triangle (type 2)、任意の正の節点 ID を使える。
補助の line (type 1)、point (type 15) は無視する。
高次要素や他の体積要素、未定義タグは黙って読み替えず失敗させる。

| Physical tag | 次元 | 意味 |
|---|---|---|
| 1 | 3 | kinetic plasma、epsilon_r=1 |
| 2 | 3 | dielectric、epsilon_r=`-epsilon` |
| 10 | 2 | phi=`-voltage_bottom`、粒子吸収 |
| 11 | 2 | phi=`-voltage_top`、粒子吸収 |
| 20 | 2 | 電場の zero normal flux、粒子反射 |
| 30 | 2 | 1/2 材料間の界面。体積接続からも推定するため明示三角形は省略可 |

全外部面のタグが必要。メッシュは両材料間で節点を共有する conforming mesh であること。
重複要素、未使用節点、非多様体面、誤った内部面タグ、電位の競合を拒否する。
自己交差や離れた四面体同士の体積重複まで完全には検査しない。外部 mesher の
品質検査も必要。局所細分化は入力メッシュで指定し、hanging node は受け付けない。

組込 generator は [0,1]³、interface `z=.35 + amplitude sin(pi x)sin(pi y)`。
各格子箱を六四面体に分割し、界面付近へ z を `grading` 乗で寄せる。
動的 AMR ではない。generator は検証・例示用であり、solver/particle walk は
Cartesian の i,j,k を参照せず、一般の四面体接続だけを使う。

## 並列所有権と限界

初期読込では root が全 mesh を読み、cell centroid の Morton 順で均等な要素数に分割する。
節点の owner はその節点を参照する cell rank の最小値とし、rank ごとに連続番号を付ける。
partition 完了後、root の全体 mesh は破棄する。節点の代数的所有権は固定し、
初期粒子生成後および時間発展中に、要素と粒子の担当区間を重み付き Morton 順で
調整する。[負荷分散の仕様と検証](load_balancing.md)を参照。
実行中は各 rank が以下だけを保持する。

- 担当 tetra と、その四節点の座標・場参照、面を挟む隣接 cell の rank/local ID。
- 自 rank の粒子と界面 charge load。
- PETSc が所有する行列行・ベクトル成分と必要な halo。
- 固定した所有 DOF の座標・境界タグと、分割区間の境界 O(P)。

場の gather は必要な節点だけの `VecScatter`、電荷の scatter は PETSc の加算 assembly。
粒子は面で隣 rank へ渡し、残り drift 時間を受信側で継続する。
移送完了の reduction 以外で、全粒子・全 mesh・全電荷ベクトルの Allgather は行わない。
MPI 数に依存しない初期乱数は global cell ID、cell 内 particle index、seed から生成する。
浮動小数の reduction 順序は変わるため bitwise 一致は保証しない。

MVP の scalability 限界は次の通り。

- root での mesh 読込・接続構築は O(Nmesh) メモリ、map の構築は O(N log N)。
- root scatter と一回の移送は MPI int counts を使う。総 byte count が INT_MAX を超える場合は拒否。
- 毎回の移送は Alltoallv。drift payload は隣接 rank のみ、再分割は新 owner へ渡す。
  count metadata はどちらも O(P)。
- Morton は要素と粒子の推定コストを均衡させる。AMG の行所有権は固定し、
  通信量や実測時間の最適化は保証しない。一要素内の粒子分担は行わない。
- CPU の AoS 粒子。GPU、OpenMP、重なり領域は未実装。
- 同一実行内の raw struct MPI 転送は同一 ABI を持つ homogeneous nodes を前提とする。

次の大規模段階では DMPlex または PUMIPic/Omega_h を比較し、分散 mesh 読込、
graph partition、neighbor collective、SoA、parallel binary output/restart を導入する。
小規模 run の成功を「大規模 production ready」と呼ばない。

## 出力と検証契約

`diagnostics.csv` は step、電荷内訳、運動・場エネルギー、Poisson 残差、時間を記録する。
`field_*.pvtu` は φ と cell E、材料、epsilon。`surface_*.pvtp` は面の自由電荷と
`sigma_mean=Qface/area`、solid→plasma 法線で見た plasma 側 E。
`sigma_mean` は面の平均診断量であり、節点の point deposition を一様面電荷へ
置換して場を解いた意味ではない。`particles_*csv` は stable ID と位相空間。
rank 別ファイルの総和・結合で全体を読む。出力は restart 形式ではない。

MVP 検証は、線形 φ、誘電体平面の sheet charge、滑らかな Poisson manufactured
solution、曲がった界面での manufactured surface load、正確な面交差・反射・吸収、
冷たいプラズマの ωpe=1 振動、full PIC 電荷収支、rank 間一致を使う。
初期誤差、線形 solver tolerance、格子誤差、粒子統計、時間誤差を分けて評価する。
P1 の理想的な収束次数は滑らかな解で φ が二次、E が一次。
実形状の角・強い特異性ではこの次数を無条件に要求しない。
