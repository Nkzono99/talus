# MVP 後の開発と合格条件

MVP は誘電体への吸収自由電荷と 3D 静電場の連成、非構造格子、分散 MPI の検証基盤。
次の段階を「既に実装された機能」と取り違えないように分ける。
継続流入、任意の粒子種、一様固定 B、表面則、周期/自由空間境界、parallel HDF5、
restart は [静電拡張](es_extensions.md)で実装した。以下はその後の残課題。

## 1. 表面電場の定量的な改善を立証する

同じ形状・密度・境界条件で MPIEMSES3D と比較する。平面、傾斜面、曲面、角を分ける。
幾何学的な面の法線方向に同じ距離だけ離れた位置で E を測り、形状解像度・電位離散化・
粒子統計を個別に変える。判定量は E_normal の L2/Linf、積分された自由電荷、
浮遊電位を導入した後は電位、電子/イオン電流。

目標は、同程度の自由度または計算費用での誤差低減を再現可能なケースで示すこと。
P2 電位または適合する高次場補間、境界での片側 field recovery を比較する。
粒子雑音に対しては ppc/weight/seed を振り、平均値と分散を分ける。
今回の P1 製法解検証だけでは、この比較に合格したとはみなさない。

## 2. 大規模分散実行

組込 mesh の分散生成・接続、HDF5 mesh の新規計算への再利用、MPI/OpenMP は
[実装済み](hybrid_parallel.md)。Gmsh 初回読込の root 集中は残る。
DMPlex または PUMIPic を評価する。
粒子移送の O(P) metadata を neighbor collective に変え、cell/particle/solver の
実測コストを使って負荷分散を改善する。要素数・粒子数の重み付き Morton 再分割は
[実装済み](load_balancing.md)。場の行分割の調整、一要素内の粒子分担、通信量と
peak memory の制約を次に評価する。並列 HDF5 と異なる rank 数での checkpoint/restart は
実装済み。大規模 I/O の帯域・ファイルサイズ・故障時復旧の測定を追加する。
自由空間境界の密行列には FMM/H-matrix と block preconditioner を導入する。
matrix-free ring によるメモリ削減は実装済みだが、二乗計算量の高速化は別の課題である。

合格条件は複数ノードの strong/weak scaling、rank 当たりの peak memory、
粒子負荷の不均衡、AMG setup/solve の内訳、通信量を測り、全体 mesh 複製がないことを
実測で確認すること。GPU は SoA と Kokkos/PUMIPic/PETSc backend の選択後。

## 3. 物理を追加する

実装した供給境界・表面則を用いて、定常 sheath の電流・電位を独立に検証する。
静的な光の自己遮蔽は [BVHと周期rayで実装済み](photo_shadowing.md)。
仕事関数からの熱電子流束、入射種/角度に依存する材料収量を追加し、
表面衝突・放出の実験との比較と刻み幅収束を確認する。
浮遊導体の単一電位 DOF と全電荷拘束は[実装済み](floating_conductors.md)。
導体間バイアス・外部回路への拡張と大型物体の前処理改善を次の課題とする。
粒子種は任意数だが、誘電材料は一種類。一様 B から空間依存の外部場へ拡張する。

## 4. 動的 AMR

物体表面、Debye 長、sheath の勾配、誤差推定量から refinement を決める。
メッシュ変更時の体積/表面電荷の保存的移送、particle migration、可変 weight の扱い、
粗密境界の自己力・人工加熱を専用試験で確認する。静的 refinement に比べて
同じ精度で費用が減ることを合格条件とする。

## 5. 電磁 PIC

H(curl)/H(div) の compatible 要素、軌跡積分した current deposition、
離散連続の式と Gauss 則の保持、電磁波の分散・反射・吸収境界の検証を先に設計する。
静電の節点電荷更新へ Maxwell 方程式だけを追加して完了とはしない。
