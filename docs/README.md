# 文書の一覧

## 使う

| 文書 | 内容 |
|---|---|
| [build.md](build.md) | 要るもの、ビルド、実行、KUDPC での手順 |
| [cases.md](cases.md) | 物理単位のケース（TOML）の書き方、内蔵の格子生成の範囲 |
| [reference/Parameters.md](reference/Parameters.md) | 全パラメータの一覧（自動生成） |
| [geometry.md](geometry.md) | 地形、物体、OBJ の置き方と格子 |
| [outputs.md](outputs.md) | 出力の file と再開 |
| [python_package.md](python_package.md) | Python での解析と可視化、`talusx` |

## 物理の設定

| 文書 | 内容 |
|---|---|
| [es_extensions.md](es_extensions.md) | 粒子種と流入、表面からの放出と反射、磁場、周期境界、自由空間境界 |
| [photo_shadowing.md](photo_shadowing.md) | 光電子の放出と影 |
| [floating_conductors.md](floating_conductors.md) | 浮遊導体 |
| [reservoirs.md](reservoirs.md) | 上流の電位と密度の制御、1 次元シースからの設定 |
| [weight_control.md](weight_control.md) | 細かいセルでの粒子の重みの制御 |
| [averaging.md](averaging.md) | 場・表面・粒子の時間平均 |
| [surface_observables.md](surface_observables.md) | 表面の電流と電荷、初期の粒子の置き方 |

## 方法

| 文書 | 内容 |
|---|---|
| [design.md](design.md) | 解いている式、離散化、格子と材料の約束、並列の設計 |
| [manuscript/README.md](manuscript/README.md) | 物理モデルと数値手法の技術原稿（LaTeX） |
| [random_numbers.md](random_numbers.md) | 乱数と再現性 |
| [defect_fixes.md](defect_fixes.md) | 起動時の検査と、異常終了のときの診断 |

## 並列と性能

| 文書 | 内容 |
|---|---|
| [performance.md](performance.md) | PETSc とコンパイラ、速くする設定、段階ごとの時間 |
| [hybrid_parallel.md](hybrid_parallel.md) | MPI + OpenMP、格子の分散、メモリ |
| [load_balancing.md](load_balancing.md) | 負荷分散 |

## 検証

| 文書 | 内容 |
|---|---|
| [verification.md](verification.md) | テストの種類と流し方、変異テスト |
| [validation.md](validation.md) | 解析解との比較と、最初の版の記録 |
| [es_validation.md](es_validation.md)、[geometry_validation.md](geometry_validation.md)、[hybrid_validation.md](hybrid_validation.md) | 静電の拡張、形状の入力、並列の記録 |

## 計画と調査

| 文書 | 内容 |
|---|---|
| [roadmap.md](roadmap.md) | これからの開発と合格の条件 |
| [survey.md](survey.md) | AMR と非構造格子の PIC の調査 |
| [plan.md](plan.md)、[es_extension_plan.md](es_extension_plan.md)、[hybrid_plan.md](hybrid_plan.md) | 終わった段階の計画 |
