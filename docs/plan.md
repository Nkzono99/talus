# plasmasim MVP 実行計画

この文書は初期 MVP (`5f5094b`) の実行記録。追加の物理・境界・並列 I/O のゴールは
[es_extension_plan.md](es_extension_plan.md)、現在の仕様は [es_extensions.md](es_extensions.md)。

2026-11-07。ユーザー確認: 誘電体の局所帯電を優先し、3D 静電 PIC を先行する。

目的は、MPIEMSES3D の表面近傍の離散化に代わる、形状適合格子による
自己無撞着なプラズマ・誘電体界面計算を作ること。非構造化だけを精度改善の
証拠にはせず、電場収束、電荷収支、MPI 分割への依存を測る。

## MVP の範囲

- C++17、MPI、PETSc。三次元四面体 P1 FEM、静電 Poisson、電子・イオン PIC。
- プラズマと誘電体の体積を両方解き、界面に自由電荷を蓄積する。
- Gmsh 2.2 ASCII の conforming な一次四面体を入力し、局所細分化を許す。
- メッシュ、粒子、行列、場のベクトルを実行時に分散保持する。
- 分散 CG + GAMG、粒子の面交差追跡・MPI 移送、固定電位電極と反射境界。
- 再現可能な初期化、CSV 診断、ParaView 用 rank 別出力、検証用実行モード。
- 初期の root 上メッシュ読込・分割は許容し、その限界を明記する。

動的 AMR、Maxwell、浮遊導体、光電子・二次電子、衝突、定常プラズマ注入、
GPU、restart は後続。重み付き Morton 再分割はユーザーの追加要望により実装した。
MVP の真空 Poisson 検証だけをもって
実プラズマの帯電精度・大規模性能の達成とはしない。

## 完了条件

1. AMR / embedded interface / 非構造 FEM-PIC の一次資料に基づく比較と採用理由。
2. 誘電率不連続、界面電荷、粒子補間、時間積分、並列所有権の数式・仕様。
3. 平面誘電体の解析解、manufactured solution の格子収束、粒子吸収位置、
   電荷保存、rank 間移送、PIC の連成を計算ノードで検証する。
4. 1 / 2 / 4 以上の MPI rank で比較し、分散メモリと性能の小規模基準を記録する。
5. 再実行コマンド、結果と未達範囲を README / docs に残す。

## 進捗

- [x] 空の対象ディレクトリを確認、独立した Git repository を初期化。
- [x] ユーザーの物理優先順位を確認。
- [x] SysC gr20001c、Intel MPI、PETSc 3.22.4 を確認。
- [x] 文献調査と設計文書。
- [x] 実装。
- [x] 数値検証: 平面/曲面界面、Poisson 収束、電荷保存、プラズマ振動。
- [x] 1 / 2 / 4 rank の検証 suite、Gmsh 球形誘電体の 40 step。
- [x] 出力物理状態の rank 間比較、1〜16 rank の性能サンプル。
- [x] 結果報告、測定図、再実行手順と後続計画。

MVP 完了。1/2/4 rank の全数値試験、Gmsh 球の 40 step、初期 663,552 粒子の
1/2/4/8/16 rank 実行に成功。大規模 production 実行および MPIEMSES3D に対する
優位性の立証は、合意した MVP の後続として roadmap に残す。

追加要望: OhHelp に限定しない負荷分散。要素数と実粒子数に基づく初期調整および
実行途中の再分割を導入し、面電荷の保存、分割に対する物理解の一致、負荷と時間を
検証した。詳細と測定記録は [load_balancing.md](load_balancing.md)。

- [x] 初期および実行途中の重み付き Morton 分割。
- [x] 要素・粒子・蓄積面電荷の移送、固定した場の行所有権と AMG の再利用。
- [x] 1/2/4 rank の全検証、5 rank の不均等要素数の再分割試験。
- [x] 16 rank の無効/初期/実行途中の比較、全粒子 ID と物理状態の照合。

追加要望の MPI/OpenMP、組込 mesh の分散生成、HDF5 mesh 再利用、matrix-free 外部境界、
メモリ測定も完了。[実装計画](hybrid_plan.md)と[検証記録](hybrid_validation.md)を参照。

乱数は本家PCG C++のPCG64へ移行済み。rank/threadに依存しないstreamと128-bit状態を
保持し、現行checkpointはschema v2。[方式・互換性・検証](random_numbers.md)を参照。
