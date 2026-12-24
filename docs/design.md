# 数値モデルと実装設計

## 物理モデルと単位

三次元の electrostatic Vlasov–Poisson 系を任意の複数 kinetic 粒子種で近似する。
一様固定 B、継続流入、表面放出・反射を設定できる。Maxwell の時間発展、体積衝突、
体積電離、電気伝導、誘電体中の自由電荷輸送は含めない。
誘電体は線形・等方・時間一定の相対誘電率を持つ。吸収された自由電荷は衝突位置の
界面に留まり、誘電分極は Poisson 演算子の係数で扱う。

規格化基準を密度 n0、電子温度 T0、電子質量 me とする。
L0 = sqrt(epsilon0 kB T0 / (n0 e²))、t0 = sqrt(epsilon0 me / (n0 e²))、
v0 = L0/t0、phi0 = kB T0/e。入力座標は x/L0、時刻は t/t0、電位は phi/phi0。
電荷単位 Q0 = e n0 L0³、面密度単位 sigma0 = e n0 L0、
電場単位 E0 = phi0/L0、エネルギー単位 U0 = n0 L0³ kB T0。
既定の electron charge=-1、mass=1、ion charge=+1、mass=`-ion_mass`。
`-density` は n/n0、`-ion_temperature` は Ti/T0。種ごとの電荷・質量・温度・
ドリフトを上書きできる。B の単位は me/(e t0)、数流束は n0 v0。
マクロ粒子の `weight` は、その粒子が代表する物理粒子数を n0 L0³ で割った値。
出力はすべてこの規格化単位であり、SI への暗黙変換はしない。

既定の `cases/dielectric.opts` は有限のプラズマ。外部から補充しない。上側電極と誘電体への吸収で
粒子数が減る transient charging ケースであり、定常 sheath の供給境界ではない。
継続流入・放出を使う拡張例と数式は [es_extensions.md](es_extensions.md)。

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
全周期/pure Neumann は中性条件を検査して定数 nullspace を除く。明示的な一様中和背景も選べる。
自由空間は外部 Laplace の境界積分を結合する GMRES 経路を使う。
切り離された mesh component、無効・退化要素は拒否する。

## 粒子と表面電荷

要素内の barycentric 座標 λi が P1 形状関数になる。
電荷は `q w λi` を節点の **load** に置く。これを節点体積で割った density と
混同しない。力は同じ電位基底から `E = -Σ phi_i grad(Ni)` を計算する。
この組合せは離散ポテンシャルの粒子位置微分と一致する。有限 dt における厳密な
エネルギー保存や一般格子の自己力消失を主張するものではない。

初期場を解いた後、B=0 の時間刻みは以下の velocity Verlet とする。

1. v(n+1/2) = v(n) + (q/m) E(x(n)) dt/2
2. x を v(n+1/2) で dt だけ進め、各要素面との最初の交差を順に処理する。
3. 残存粒子と蓄積した界面電荷を配置し直して φ(n+1) を解く。
4. v(n+1) = v(n+1/2) + (q/m) E(x(n+1)) dt/2

B≠0 では両半 step に Boris 型 Lorentz 更新を使う。新生粒子は出生後の残り時間で
同じ処理を行う。[時間積分と表面則の詳細](es_extensions.md)。

軌跡端点の内外判定だけで吸収を決めない。面交差パラメータを barycentric 座標の
線形変化から求め、長い step も複数要素・複数 rank に分割して辿る。
誘電体に衝突した粒子は除去し、衝突面の三節点へ衝突位置の形状関数で電荷を移す。
表面電荷は plasma 側の face owner が一度だけ保持する。全表面を各 rank に複製しない。
絶縁した外壁は既定で specular reflection、固定電位電極は既定で吸収とする。
表面則で反射確率・散乱・損失・放出を設定でき、絶縁外壁への自由電荷も保持する。
固定電位電極で吸収された電荷は `q_electrode` に記録し、固定 φ の RHS へは戻さない。

`q_electrode` は粒子の吸収収支であって、電極の誘導電荷や電源電流の全量ではない。
検査する保存量は `Q_plasma + Q_surface + Q_electrode - Q_external = Q_initial`。
電極・外部・浮遊導体の電荷の累計は `ChargeSum`（補正付きの和）で持つ。粒子 1 個の電荷は種ごとに一定なので、
ただの倍精度の和では丸めが毎回同じ向きに出て、10 億回の出入りで 1e-8 までずれ、検査が正しい計算を止める。
この総電荷収支と毎 step の Poisson solve は、Maxwell PIC の離散連続の式を満たす
current deposition の代用にはならない。

衝突エネルギーは局所 E/B を固定した Lorentz 更新で衝突時刻へ補正する。
軌跡を区間内で直線近似するため、衝突近傍での時間収束を個別に確認する。

## メッシュ・材料の入力契約

基本形状と OBJ からの前処理は [geometry.md](geometry.md)。TOML で複数の誘電体を配置し、
Gmsh/OpenCASCADE で界面を共有する plasma/dielectric 領域を生成する。
OBJ は閉じた平面多角形の shell として読み、配置変換と静的局所細分化を適用する。
各物体は共通の誘電材料と表面則を使用する。C++ solver への入力契約は次のとおり。

Gmsh 2.2 ASCII (`gmsh geometry.geo -3 -format msh2`) を受け付ける。
一次 tetrahedron (type 4)、triangle (type 2)、任意の正の節点 ID を使える。
補助の line (type 1)、point (type 15) は無視する。
高次要素や他の体積要素、未定義タグは黙って読み替えず失敗させる。

| Physical tag | 次元 | 意味 |
|---|---|---|
| 1 | 3 | kinetic plasma、epsilon_r=1 |
| 2 | 3 | dielectric、epsilon_r=`-epsilon` |
| 3〜999 | 3 | 別の誘電率を持つ dielectric、epsilon_r=`-material_epsilon` の順。表面（30）になるのは plasma との境だけ |
| 10 | 2 | phi=`-voltage_bottom`、粒子吸収 |
| 11 | 2 | phi=`-voltage_top`、粒子吸収 |
| 20 | 2 | 電場の zero normal flux、粒子反射 |
| 30 | 2 | 1/2 材料間の界面。体積接続からも推定するため明示三角形は省略可 |
| 50 | 2 | 粒子が流出する外部面。`-free_space` は外側の閉境界だけをこのタグへ変更し、内部の穴を維持 |
| 非予約の正整数 | 2 | `-floating_tags` で宣言した穴の導体面。タグごとに単一電位・全自由電荷 |

粒子の振舞いは表面則・reservoir 指定で上書きできる。周期面は接続後に内部タグ40となる。
`-periodic` は軸に垂直な対応面の節点・三角形一致を要求する。場 DOF と幾何頂点を
別に管理し、周期の節点同一視と座標 wrap を行う。

全外部面のタグが必要。メッシュは両材料間で節点を共有する conforming mesh であること。
重複要素、未使用節点、非多様体面、誤った内部面タグ、電位の競合を拒否する。
導体の内部体積を除外する。浮遊導体は `P^T K P` に相当する縮約行列へ直接COO組立し、
物体行のRHSに全自由電荷を加える。通常の節点体積負荷も `P^T b` として残す。
固定電位による基準があると対称正定値、周期/Neumannだけなら定数の零空間を保持する。
導体殻で分離した体積領域は同じ物体DOFを通じて接続できる。
幾何節点と未縮約の診断ベクトルは保持し、面電荷は節点consistent fluxから再構成する。
詳細は [floating_conductors.md](floating_conductors.md)。
自己交差や離れた四面体同士の体積重複まで完全には検査しない。外部 mesher の
品質検査も必要。局所細分化は入力メッシュで指定し、hanging node は受け付けない。

組込 generator は [0,1]³、interface `z=.35 + amplitude sin(pi x)sin(pi y)`。
各格子箱を六四面体に分割し、界面付近へ z を `grading` 乗で寄せる。
動的 AMR ではない。generator は検証・例示用であり、solver/particle walk は
Cartesian の i,j,k を参照せず、一般の四面体接続だけを使う。

## 並列所有権と限界

組込 mesh は各 rank が一部を生成し、分散 Morton sort、面・節点 directory によって
root に全体を集めず接続と所有権を決める。外部 Gmsh の初回は root が全 mesh を読む。
HDF5 の `-mesh_state` なら新規計算でも分散読込できる。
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
全粒子・全体積 mesh・全電荷ベクトルの Allgather は行わない。
自由空間の dense 参照方式は外部境界三角形を全 rank に保持し、境界密行列行を分散する。
matrix-free 方式は各 rank の境界データを巡回し、行列保存と全境界の複製をなくす。
rank 内の初期化、粒子運動、電荷配置、要素電場、境界積分は OpenMP を使う。
MPI/PETSc/HDF5 は初期 thread だけが呼ぶ。表面電荷・出生 ID の更新順は固定する。
MPI 数に依存しない初期乱数は global cell ID、cell 内 particle index、seed から生成する。
本家 `pcg-cpp` のPCG64を使い、粒子と境界源にrank/threadに依存しないstreamを割り当てる。
粒子の128-bit状態を移送・保存する。[streamとschema v2の仕様](random_numbers.md)を参照。
浮動小数の reduction 順序は変わるため bitwise 一致は保証しない。

MVP の scalability 限界は次の通り。

- Gmsh 初回読込と明示的な従来生成経路には root の O(Nmesh) メモリが必要。
- 移送はrecordのMPI派生型とint countsを使い、rank内の送受信record数合計をINT_MAX以内とする。
  root scatterもrecord単位とし、従来の2 GiB byte上限は撤去した。
  [メモリとサイズ制限](performance.md)に実測範囲を示す。
- 毎回の移送は Alltoallv。drift payload は隣接 rank のみ、再分割は新 owner へ渡す。
  count metadata はどちらも O(P)。
- Morton は要素と粒子の推定コストを均衡させる。AMG の行所有権は固定し、
  通信量や実測時間の最適化は保証しない。一要素内の粒子分担は行わない。
- CPU の AoS 粒子。OpenMP は実装済み、GPU と重なり領域は未実装。
- matrix-free 外部境界も計算量は二乗。OpenMP は PETSc solver と物理境界の全処理を並列化しない。
- 同一実行内の raw struct MPI 転送は同一 ABI を持つ homogeneous nodes を前提とする。

次の大規模段階では DMPlex または PUMIPic/Omega_h を比較し、分散 mesh 読込、
graph partition、neighbor collective、SoA を評価する。parallel HDF5 と分散読込による
異 rank 数 restart は [実装済み](es_extensions.md)。初回 Gmsh 読込は root のまま。
[ハイブリッド並列とメモリの仕様](hybrid_parallel.md)を参照。
小規模 run の成功を「大規模 production ready」と呼ばない。

## 出力と検証契約

`diagnostics.csv` は step、電荷内訳、運動・場エネルギー、Poisson 残差、時間を記録する。
`field_*.pvtu` は φ と cell E、材料、epsilon。`surface_*.pvtp` は面の自由電荷と
節点負荷のarea lumpingから導いた `sigma_mean=Qface/area`、solid→plasma 法線で見た plasma 側 E。
`sigma_mean` は面の平均診断量であり、節点の point deposition を一様面電荷へ
置換して場を解いた意味ではない。`particles_*csv` は stable ID と位相空間。
これらの VTK/CSV は `-output_format vtk` / `both` の legacy 出力であり再開形式ではない。
既定は collective HDF5 + XDMF。粒子乱数・出生カウンタ・累積収支を含む完了 step を保存し、
その HDF5 から設定と状態を復元できる。[schema と再開契約](es_extensions.md)を参照。
`surface.csv`にはタグ・種・イベント別の電荷/個数を毎step保存する。
HDF5の面電位、consistent-flux E、平均窓、節点和からの面電荷の定義は
[表面診断](surface_observables.md)にまとめた。

MVP 検証は、線形 φ、誘電体平面の sheet charge、滑らかな Poisson manufactured
solution、曲がった界面での manufactured surface load、正確な面交差・反射・吸収、
冷たいプラズマの ωpe=1 振動、full PIC 電荷収支、rank 間一致を使う。
初期誤差、線形 solver tolerance、格子誤差、粒子統計、時間誤差を分けて評価する。
P1 の理想的な収束次数は滑らかな解で φ が二次、E が一次。
実形状の角・強い特異性ではこの次数を無条件に要求しない。
