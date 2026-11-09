# MPI 領域分割と OpenMP

各 MPI rank は担当する四面体・粒子・表面電荷と、PETSc の担当行・halo を持つ。
既存の Morton 領域分割、粒子移送、粒子数を考慮した再分割を維持し、rank 内に
OpenMP を追加した。全メッシュや全粒子を thread ごとに複製しない。

## 実行

OpenMP は CMake の既定で有効。無効にする場合は別 build directory に
`-DPLASMASIM_OPENMP=OFF` を指定する。MPI は `MPI_THREAD_FUNNELED` を要求し、
MPI・PETSc・HDF5 の API は初期 thread だけが呼ぶ。

```bash
# 通常環境 / 計算ノード。rank ごとに 4 cores を割り当てる。
export OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
mpiexec -n 2 ./build-hybrid/plasmasim -options_file cases/driven_charging.opts \
  -output runs/driven_2x4

# KUDPC: scripts/kudpc_env.sh を source し、利用可能な queue を確認してから。
export PLASMASIM_ROOT="$PWD"
tssrun -p gr20001c -t 0:10:00 --rsc p=2:t=4:c=4 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=4 && exec ./build-hybrid/plasmasim -options_file cases/driven_charging.opts -output runs/driven_2x4'
```

`scripts/kudpc_env.sh` は指定済みの thread 数を維持し、未指定なら 1 とする。
BLAS/MKL は 1 thread。`summary.txt` は MPI/thread 数、初期化・移動・場の計算時間、
rank の最大 peak RSS と peak RSS の合計を保存する。後者は各プロセスの生涯最大値の
合計であり、同時刻のメモリ使用量や共有 library を除いた物理占有量ではない。

並列化した部分は粒子初期化、Boris 更新、rank 内の面交差追跡、セル単位の
電荷配置、FEM 要素行列、要素電場、matrix-free 境界積分である。
電荷配置はセルごとの安定した粒子 index を作り、同じセルへの加算順を維持する。
一時 index のメモリは粒子数＋セル数に比例し、thread 数には比例しない。
物理境界での放出・反射処理と表面電荷・出生 ID の更新は順序を固定して直列で実施する。
流入・放出源、PETSc assembly/solver、HDF5、診断にも直列部分が残るため、thread 数に
比例する高速化は保証しない。粒子追跡は thread ごとに独立で、worker の例外は
初期 thread に戻して通常の MPI 異常終了経路で報告する。

## 初期メッシュも分散する

組込 slab は既定で `-distributed_mesh true`。各 rank が四面体の一部を生成し、
sample sort と再配分で全体の Morton 順の均等区間を得る。分割点の標本は rank 当たり
最大 32 個で、複製する metadata は O(P)。面の三節点 ID と周期対応を hash directory に
送り、隣接 rank/local ID を求める。節点の所有者と連続した場 DOF も分散 directory で決める。
全体の座標・四面体・接続を保持する root は不要になった。

`-distributed_mesh false` は比較用の従来経路。`-write_mesh` / `-mesh_only` による
Gmsh 出力と外部 Gmsh ASCII の初回読込も従来経路を使う。
一般の非構造 mesh を繰り返し使う場合は、一度 HDF5 に保存すれば以後は分散読込できる。

```bash
# 計算ノードで実行。最初の Gmsh 読込には root 全体メモリが必要。
mpiexec -n 4 ./build-hybrid/plasmasim -mesh runs/sphere.msh -ppc 0 -steps 0 \
  -balance_initial false -output runs/prepared_mesh
# 幾何・材料・境界タグ・周期対応を再利用し、粒子・帯電状態は新しく初期化する。
mpiexec -n 8 ./build-hybrid/plasmasim -mesh_state runs/prepared_mesh/state_00000000.h5 \
  -ppc 8 -steps 100 -output runs/new_physics
```

`-mesh_state` は restart と異なり、保存した粒子・表面電荷・時刻・物理設定を復元しない。
周期対応は保存 mesh のまま。`-free_space true` は外部面を 50 に変換できるが、
保存済み tag 50 を電極へ戻す自動変換は行わない。場の境界条件は保存タグに合わせて指定する。
Gmsh parser 自体の分散化、graph partitioner、動的 AMR は今回追加していない。

通常の Poisson では Dirichlet lift を計算した後に同じ疎行列へ境界条件を適用し、
従来の二枚目の体積行列をなくした。組立の COO index/value バッファも使用後に解放する。
MPI派生型によりcount/displacementはrecord単位とし、2 GiBのbyte上限は撤去した。
rank内の送受信record数合計にはINT_MAXの制限が残る。
分散生成でも送受信中の一時コピーとsample sortの一時的不均衡は残る。
粒子メモリと実測した大規模検査は[性能設定](performance.md)を参照。

## 自由空間境界のメモリ

`-free_space true -bem_matrix_free true` は FEM–BEM の block 演算子を MatShell で適用する。
境界データは rank 間を ring で巡回し、担当面と一度に届く一 rank 分だけを保持する。
密行列方式と同じ積分 kernel・求積則を使い、GMRES で解く。境界行列の O(Nboundary²)
保存と、全境界幾何の各 rank への複製をなくす。

これはメモリ削減方式であり、FMM ではない。全ての面対の求積を matvec ごとに計算するので
計算量は O(Nboundary²)、反復ごとに ring 通信も必要となる。小さい問題では
一度組み立てて再利用する既定の dense 方式の方が速い場合が多い。
大きな自由空間問題の高速化には FMM/H-matrix と preconditioner が引き続き必要。
`-bem_max_faces` は dense 方式の割当上限であり、matrix-free 方式には適用しない。
shell は既定の GMRES / PCNONE で検証する。行列成分を必要とする任意の PC には対応しない。

checkpoint は solver の選択も保存する。restart 時に `-bem_matrix_free` を変更できる。
現在のcheckpointはPCG64のschema v2で、`/run/schema_step_flags` は6要素。
旧SplitMixのv1は継続再開では拒否するが、mesh再利用は可能。[乱数と互換性](random_numbers.md)を参照。
rank 数だけでなく thread 数も再開時に変更できる。

検証・測定結果は [hybrid_validation.md](hybrid_validation.md) に記録する。
