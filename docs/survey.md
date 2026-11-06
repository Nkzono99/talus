# AMR・非構造格子 PIC の調査と選択

調査日: 2026-11-07。対象は、プラズマと誘電体の界面での自由電荷の蓄積と
表面法線電場を調べる、三次元・並列・静電 PIC。AI 支援で一次資料を検索し、
下記の著者・出版社・プロジェクト公式資料で確認した。これは実装選択のための
文献レビューであり、網羅的な systematic review やコード間の性能比較ではない。

## 調べた問題

表面近傍の誤差を、(1) 形状の近似、(2) Poisson の界面条件、(3) E の補間、
(4) 粒子と面の交差、(5) 粒子雑音、(6) 格子サイズ変化による自己力に分ける。
非構造格子は主に形状への適合と局所解像度の自由度を与える。
他の誤差を自動的に除くわけではない。とくに P1 電位の勾配は要素内で定数に
なるので、電位の二次収束と電場の一次収束を区別する必要がある。

検索語は `unstructured mesh particle in cell electrostatic surface charging`,
`PUNC conductors unstructured`, `WarpX mesh refinement self-force`,
`nonhomogeneous immersed finite element dielectric charging`,
`charge conserving FEM PIC general grids`, `PUMIPic`, `p4est`。
agent-reach の Exa と Web search で探索し、原論文の書誌・抄録、公開本文、
公式 API を照合した。SNS の評判や二次的な紹介を技術判断の根拠にしていない。

## 文献・実装の比較

| 資料 | 確認した内容 | plasmasim への含意 / 読取範囲 |
|---|---|---|
| Han, Wang & He (2016), [Nonhomogeneous IFE-PIC](https://scholarsmine.mst.edu/math_stat_facwork/698/), DOI [10.1109/TPS.2016.2580698](https://doi.org/10.1109/TPS.2016.2580698) | Cartesian 格子でも物体表面を界面として扱い、吸収電荷と両側の電場を自己無撞着に解く。 | 非構造化は唯一の解決策ではない。今回は body-fitted FEM を選ぶが、誘電体内部の場を省略しない。大学の書誌・抄録を確認。本文の全検証例を再現したわけではない。 |
| Marholm et al. (2020), [PUNC / conducting circuits](https://sigvaldm.github.io/publications.html), DOI [10.1109/TPS.2020.3010561](https://doi.org/10.1109/TPS.2020.3010561) | 非構造 FEM-PIC に導体の電荷拘束と回路を組み込む先行研究。 | 浮遊導体は局所的な誘電体表面電荷とは別の自由度・拘束を要する。今回は固定電位のみ。著者の出版一覧と出版社の抄録を確認。 |
| [WarpX mesh refinement theory](https://warpx.readthedocs.io/en/latest/theory/amr.html) | 粗密境界の自己力、電磁波の反射、transition 領域による緩和を説明する。不規則格子でも並進対称性の喪失が自己力を生む。 | 動的 AMR の導入前に一粒子の自己力、粗密境界通過、場の整合を検証する。公式解説本文を確認。 |
| Burstedde, Wilcox & Ghattas (2011), [p4est](https://www.p4est.org/cite.html), DOI [10.1137/100791634](https://doi.org/10.1137/100791634) | Forest-of-octrees の refinement/coarsening、分割、2:1 balance の並列基盤。 | AMR のメッシュ基盤は再利用できる。ただし電荷の再配置や粒子雑音、表面電荷の保存的転送まで解決するものではない。公式書誌と原論文抄録を確認。 |
| Campos Pinto, Jund, Salmon & Sonnendrücker (2014), [Charge-conserving FEM–PIC schemes on general grids](https://www.sciencedirect.com/science/article/pii/S1631072114001508), DOI [10.1016/j.crme.2014.06.011](https://doi.org/10.1016/j.crme.2014.06.011) | 一般格子上の Maxwell FEM-PIC における離散連続の式と電流源の整合条件。 | 静電 PIC の総電荷収支を、電磁 PIC の局所電流保存と混同しない。Maxwell への拡張には適合する edge/face 要素と軌跡電流積分が必要。出版社の抄録と公開 PDF の検索取得本文を確認。 |
| Wang et al. (2020 preprint / 2021 journal), [Geometric electrostatic PIC on unstructured meshes](https://arxiv.org/abs/2012.08587) | Whitney 0-form の電荷配置と 1-form の電場補間を離散変分原理から組み合わせる。対象は磁化プラズマの特定の静電モデル。 | scatter/gather の整合を意識して設計する。ただし本 MVP はその論文の全アルゴリズムや保存則を実装したものではない。原著抄録を確認。 |
| [PUMIPic / SCOREC](https://scorec.rpi.edu/research/parallel-mesh-based-particle-methods), [原論文](https://www.sciencedirect.com/science/article/pii/S0743731521001337) | 分散メッシュ、粒子、buffer 領域、動的負荷分散、GPU を含む基盤。 | 粒子だけを並列化し、全メッシュを全 rank に複製する方式を避ける。将来の GPU・負荷分散の比較対象。公式説明と原論文抄録を確認。 |
| [PETSc KSP](https://petsc.org/release/manual/ksp/), [DMPlex](https://petsc.org/release/manual/dmplex/) | 分散疎行列・反復解法・前処理、非構造格子のトポロジー管理。 | MVP は KSP/Mat/Vec を使用。DMPlex の導入は分散読込、再分割、AMR とまとめて後続に置く。公式 API と実環境の 3.22.4 headers を確認。 |
| [Gmsh reference manual](https://gmsh.info/doc/texinfo/gmsh.html) | Physical groups と一次 tetra/triangle、MSH 2.2 の明示的な節点・要素接続。 | 外部で生成した conforming な形状適合メッシュを入力できる。MVP は一次要素・ASCII のみを明示的に受け付ける。公式フォーマット仕様を確認。 |

## 方式の選択

| 方式 | 今回役立つ性質 | 今回必要になる追加作業 | 判断 |
|---|---|---|---|
| Cartesian + block/octree AMR | 既存 PIC の高速化技術を使いやすい。局所解像度を変えられる。 | 曲面には別途 EB/IFE、coarse-fine の粒子・場・電荷の整合。 | 後続の比較候補 |
| Cartesian + immersed/embedded interface | 粒子探索が単純。表面形状を格子線から独立させられる。 | cut/interface の係数・ジャンプ条件、sliver/cut-cell の品質管理。 | 有力な代替案。非構造の優位を無条件に主張しない |
| Body-fitted tetrahedral FEM-PIC | 電場と粒子衝突で同一の面を使える。誘電率境界を要素面に置ける。 | 要素探索、分割境界の移送、要素品質、勾配精度。 | **MVP に採用** |
| 電磁 compatible FEM-PIC | Maxwell と幾何学的保存構造を統一できる。 | edge/face 自由度、局所電流保存、波動・吸収境界の検証。 | ユーザー指定により静電版の後 |

採用理由は文献からの設計上の推論であり、今回のコードの性能を証明するものではない。
静的に局所細分化した tetra mesh を使い、界面条件と粒子電荷の対応を直接検証する。
導体容量行列を誘電体の局所電荷モデルに流用しない。線形方程式の解法は独自実装せず、
実環境で利用できる PETSc の CG + GAMG を使う。

## MPIEMSES3D から確認したこと

参照 checkout: `baada80de8ae60bd682036dcd93f865ec1a20f6f`。
`src/physics/conductors/surface_charge.F90` の `surface_charge` は境界位置で
Poisson の電位を trilinear 補間し、容量行列と導体グループの電位拘束を用いる。
`get_conductor_columns.F90` には geometry に応じた境界位置生成と、負の geometry
種別向けの境界 voxel/edge 列挙がある。すべての物体が単純な整数 voxel 表現だと
断定するのは不正確である。

ここから分かるのは、今回の誘電体界面 FEM と離散化の構成が異なることまでである。
ユーザーが観測した誤差の主因を、このコード読解だけで特定してはいない。
MPIEMSES3D 自体は変更していない。比較には同一の形状、物理パラメータ、粒子数、
境界条件、法線電場のサンプル位置を揃えた検証ケースが別途必要。

## 残るリスクと測る量

- P1 の E は不連続。界面両側の E を平均してジャンプを消してはいけない。
- 格子の急なサイズ変化と variable-weight 粒子は自己力・雑音の検証が必要。
- 粒子電荷の総和が合っても、局所表面電場が正しいとは限らない。
- 曲面は平面三角形の集合。滑らかな実形状に対する幾何誤差を別に測る。
- 小規模 MPI の一致は大規模効率の証明ではない。root 読込、O(P) の移送メタデータ、
  rank 間負荷差、AMG coarse level のコストを後続の scaling gate にする。

文献にない定量的な改善率は主張せず、本実装の測定は [validation.md](validation.md) に分ける。
