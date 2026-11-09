# MPI/OpenMP とメモリ削減の実装計画

既存のセル・粒子・場は MPI 領域分割済み。今回の対象は、その分割を維持した
rank 内 OpenMP、初期 mesh の root 集中、自由空間境界の二乗メモリである。

- [x] MPI_THREAD_FUNNELED。MPI/PETSc/HDF5 は初期 thread のみで呼ぶ。
- [x] 初期化、粒子 push/要素追跡、セル単位の電荷配置、要素電場の OpenMP 化。
      表面電荷・出生 ID の更新は順序を固定し、全 mesh を thread ごとに複製しない。
- [x] 通常 Poisson の不要な行列複製と組立時の一時メモリを削減。
- [x] 組込 mesh を分散生成・分散接続し、root に全 mesh を集めない経路を追加。
      外部 mesh は HDF5 の分散読込を新規計算にも再利用できるようにする。
- [x] 自由空間の matrix-free 演算子。境界を rank 間で巡回し、密行列と全境界の複製を避ける。
      参照用の dense 経路との物理解を比較し、二乗計算量が残ることを明示。
- [x] MPI rank 数と thread 数を変え、電荷収支・粒子状態・restart を比較。
- [x] 同一コア数で実時間と各 rank の peak RSS を測り、設定例・制約を記録。

Gmsh ASCII の初回読込の分散 parser、FMM、Maxwell、動的 AMR は今回の対象に含めない。

2026-11-07 完了。[実装と使用方法](hybrid_parallel.md)、[検証・測定](hybrid_validation.md)。
