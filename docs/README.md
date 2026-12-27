# TALUS の文書

上から順に読めば、導入から自分の計算の解析まで進めるように並べてある。

## 計算する

| 文書 | 内容 |
|---|---|
| [build.md](build.md) | 導入と実行、KUDPC（京都大学スパコン）での手順 |
| [cases.md](cases.md) | ケース（TOML）の書き方。例、単位、設定の優先順位、確かめ方 |
| [geometry.md](geometry.md) | 地面、穴、物体の形と、格子の作り方・細かさ |
| [plasma.md](plasma.md) | 粒子種、初期の配置、磁場、周期境界、自由空間境界 |
| [reservoirs.md](reservoirs.md) | 境界からの流入、上流の電位と密度、外側の 1 次元シースとの接合 |
| [surfaces.md](surfaces.md) | 吸収・反射・電子の放出、光の影、帯電を速める倍率、浮遊導体 |

## 結果を見る

| 文書 | 内容 |
|---|---|
| [outputs.md](outputs.md) | 出力の file と量の定義、再開、起動時の警告と異常終了 |
| [averaging.md](averaging.md) | 時間平均（表面の窓平均、場と粒子の指数平均） |
| [python_package.md](python_package.md) | Python の解析 package と `talusx` |
| [data_export.md](data_export.md) | 計算が進む間に、電位・表面・粒子を同じ MPI ジョブの別のプログラムへ送り、そのプログラムが計算した外部の電場・磁場を使う |

## 方法と確かさ

| 文書 | 内容 |
|---|---|
| [design.md](design.md) | 解いている式、離散化、粒子の追跡、並列、乱数 |
| [validation.md](validation.md) | 解析解やほかのコードとの比較と、確かめていない範囲 |
| [manuscript/](manuscript/README.md) | 物理モデルと数値手法の技術書（LaTeX） |

## 大きな計算

| 文書 | 内容 |
|---|---|
| [performance.md](performance.md) | rank と thread、PETSc、速くする設定、負荷分散、メモリ |
| [weight_control.md](weight_control.md) | 細かいセルでの粒子の分割と併合 |

## 引く・直す

| 文書 | 内容 |
|---|---|
| [reference/Parameters.md](reference/Parameters.md) | 全パラメータの一覧（自動生成） |
| [verification.md](verification.md) | テストの種類、流し方、変異テスト |
