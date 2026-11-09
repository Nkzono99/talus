# 原稿と実装・検証記録の対応

調査日: 2026-11-09。対象リポジトリは plasmasim。
基点 commit: `4aaf741ee4d1c9d783679165f742a66601c676ed`。
形式の参照先は `BEACH/docs/manuscript`（日本語 LaTeX の章分割、日英概要、TikZ、BibTeX、Makefile）です。

対象は commit 単体ではなく、その時点の作業ツリーです。作業開始時に以下の未コミット変更があり、
これらを変更せずに調査しました。

- `docs/weight_control.md`
- `include/plasmasim/particles.hpp`
- `src/main.cpp`
- `src/weight_verification.cpp`
- `src/weights.cpp`

本文の重み制御には、出生重みを上限とする併合やセル内に限定した処理を含む、
この作業ツリーの挙動を反映しています。執筆中に更新された重み制御の測定文書も確認し、
性能改善を一般化しない説明を維持しています。本文初稿の照合時点の SHA-256 は
[source_snapshot.sha256](source_snapshot.sha256) に保存しています。リポジトリルートから
`sha256sum -c docs/manuscript/source_snapshot.sha256` で後の変更を検出できます。
ハッシュの一致は動作検証の成功を意味しません。

## 章と実装

以下のリンクは、このファイルからの相対パスです。本文にはソースパスや入力キーを持ち込まず、
実装変更時の確認先をここへまとめています。

| 章 | 主な実装 | 仕様・補足 |
| --- | --- | --- |
| 1 対象と背景 | [models.hpp](../../include/plasmasim/models.hpp) | [design](../design.md)、[survey](../survey.md)。survey の「今回は固定電位のみ」は初期段階の記録であり、現行の浮遊導体は第4章に反映 |
| 2 方程式・単位 | [models.cpp](../../src/models.cpp)、[particles.cpp](../../src/particles.cpp) | [design](../design.md) |
| 3 FEM・誘電体 | [field.cpp](../../src/field.cpp)、[particles.cpp](../../src/particles.cpp)、[sources.cpp](../../src/sources.cpp) | [design](../design.md)、[surface_observables](../surface_observables.md) |
| 3 実メッシュ | [make_geometry.py](../../scripts/make_geometry.py)、[plot_mesh.py](../../scripts/plot_mesh.py) | [geometry](../geometry.md#実際のメッシュを可視化する)、下記のメッシュ生成・作図記録 |
| 4 導体・周期 | [field.cpp](../../src/field.cpp)、[mesh.cpp](../../src/mesh.cpp)、[sources.cpp](../../src/sources.cpp) | [floating_conductors](../floating_conductors.md)、[es_extensions](../es_extensions.md) |
| 4 自由空間 | [exterior.cpp](../../src/exterior.cpp)、[free_space.cpp](../../src/free_space.cpp) | [es_extensions](../es_extensions.md)、[hybrid_parallel](../hybrid_parallel.md) |
| 5 軌道・イベント | [models.cpp](../../src/models.cpp)、[sources.cpp](../../src/sources.cpp)、[particles.cpp](../../src/particles.cpp)、[main.cpp](../../src/main.cpp) | [defect_fixes](../defect_fixes.md)。壁の hop/slide は暫定近似として記載 |
| 6 流入 | [models.cpp](../../src/models.cpp)、[sources.cpp](../../src/sources.cpp) | [es_extensions](../es_extensions.md) |
| 6 密度制御 | [reservoir.cpp](../../src/reservoir.cpp) | [reservoirs](../reservoirs.md) |
| 6 シース準備 | [prepare_sheath_reservoir.py](../../scripts/prepare_sheath_reservoir.py) | [reservoirs](../reservoirs.md)。外部 package の理論全体や動的連成を実装したとは記載しない |
| 7 表面則 | [models.cpp](../../src/models.cpp)、[sources.cpp](../../src/sources.cpp)、[particles.cpp](../../src/particles.cpp) | [es_extensions](../es_extensions.md) |
| 7 遮蔽 | [shadow.cpp](../../src/shadow.cpp) | [photo_shadowing](../photo_shadowing.md) |
| 8 ロード・重み | [sources.cpp](../../src/sources.cpp)、[weights.cpp](../../src/weights.cpp) | [weight_control](../weight_control.md)、[surface_observables](../surface_observables.md) |
| 8 並列・乱数・再開 | [balance.cpp](../../src/balance.cpp)、[distributed_mesh.cpp](../../src/distributed_mesh.cpp)、[random.hpp](../../include/plasmasim/random.hpp)、[state_io.cpp](../../src/state_io.cpp) | [load_balancing](../load_balancing.md)、[hybrid_parallel](../hybrid_parallel.md)、[random_numbers](../random_numbers.md) |
| 9 診断 | [surface.cpp](../../src/surface.cpp)、[field.cpp](../../src/field.cpp)、[main.cpp](../../src/main.cpp) | [surface_observables](../surface_observables.md)、[floating_conductors](../floating_conductors.md) |
| 9 検証 | [verification.cpp](../../src/verification.cpp)、[extension_verification.cpp](../../src/extension_verification.cpp)、[floating_verification.cpp](../../src/floating_verification.cpp) | 下記の既存検証記録 |
| 10 限界 | 上記各実装 | [design](../design.md)、[performance](../performance.md)、各機能の制限 |

古い文書の「未実装」は、その記録時点の状態です。現在の仕様には後続の実装を優先しました。
たとえば表面平均条件の restart 上書きは、古い `surface_observables.md` の禁止記述に対して、
現行 `surface.cpp` と `weight_control.md` にある平均の再開始規則を本文へ反映しています。

## 検証数値の出典

本文第9章の表は、以下の記録から抜粋しています。今回の作業ではシミュレーターのビルド、
検証 suite の実行、追加の物理計算を行っていません。

| 本文の項目 | 既存記録 | 条件・読み取れる範囲 |
| --- | --- | --- |
| 誘電体 sheet の誤差 `2.89e-13` | [validation.md](../validation.md) | 2026-11-07、初期 MVP、1 rank の平面解析解 |
| Poisson 収束次数 `1.9297 / 0.9729` | [validation.json](../results/validation.json) の `poisson.orders`、[validation.md](../validation.md) | 同記録の滑らかな製造解、n=4/8/16 |
| 磁場軌道誤差 `2.1321e-5 → 5.33034e-6` | [es_validation.md](../es_validation.md) | 2026-11-07、PCG64 移行前の拡張検証、dt=.02/.01 |
| 同心球電位 `.49340003 / .49830369 / .49923874` | [floating_conductor_validation.json](../results/floating_conductor_validation.json) の `analytic[0].spheres` | 2026-11-09、1 rank、n=4/8/12、free_space=0、厳密値.5 |
| 相互容量の誤差 約`.1525%` | [floating_conductor_validation.json](../results/floating_conductor_validation.json) の `analytic[0].max_relative_error` = `0.0015248385405943754` | 2026-11-09、同心二導体、検証メッシュに限定。百分率に換算して丸めた値 |

初期 MVP の性能値や、単一 seed の定常帯電比較を今回の性能・一般精度の証明として再掲していません。
重み制御については保存量の設計を説明し、加熱や費用が改善したとの一般的主張はしていません。
数値を更新するときには元の作業版、条件、平均窓、統計を合わせて更新してください。

## 文献の確認範囲

2026-11-09 に Exa 検索と Web 閲覧を使い、次の一次資料・公式資料に照合しました。
論文は書誌と抄録、公式解説は関連する本文を確認した範囲であり、全論文の全文精読を主張しません。
引用は手法の背景を示すもので、plasmasim の正しさを先行論文が保証するという意味ではありません。

| キー | 確認先 | 原稿での使用範囲 |
| --- | --- | --- |
| `Han2016` | [著者所属大学の書誌・抄録](https://scholarsmine.mst.edu/math_stat_facwork/698/) | 誘電体の界面電荷と両側の場を扱う IFE-PIC の先行例 |
| `Marholm2020` | [著者の出版一覧](https://sigvaldm.github.io/publications.html)、[IEEE 書誌・抄録](https://ieeexplore.ieee.org/document/9153009) の検索取得情報 | 非構造 PIC に導体電荷拘束を組み込む先行例。一般回路は本実装に含めない |
| `Qin2013` | [出版社の書誌・抄録](https://doi.org/10.1063/1.4818428)、[PPPL の報告](https://bp-pub.pppl.gov/pub_report/2013/PPPL-4872-abs.html) | Boris 回転の背景。PIC 全体の厳密エネルギー保存・symplectic 性は主張しない |
| `Vranic2015` | [著者投稿の arXiv 書誌・抄録](https://arxiv.org/abs/1411.2248) | 二粒子へ併合する保存則の背景。本実装の対角分散保存と相対論的手法を区別 |
| `PETScKSP` | [PETSc 公式マニュアル](https://petsc.org/release/manual/ksp/) | 求解・前処理の一般的な背景。原稿の実装挙動はローカルソースに従う |
| `NGBEM` | [NG-BEM 公式 FEM–BEM 例](https://weggler.github.io/ngbem/demos/FEMBEM_Capacitor.html) | 外部表現と法線規約。本実装の collocation と Galerkin 連成を区別 |

IEEE の論文ページは直接取得に失敗したため、取得できた検索中の書誌・抄録と著者の一覧を
用いました。PDF 本文を読んだとはしていません。

## 実メッシュの生成と可視化

図3.1は新規に生成した**幾何データ**で、既存の物理検証結果からの抜粋ではありません。
Poisson 求解や粒子追跡は実行していません。元の生成器
[make_geometry.py](../../scripts/make_geometry.py)を変更せずに呼び出しました。

| 項目 | 保存先・結果 |
| --- | --- |
| 条件 | [mesh_sphere.toml](figures/data/mesh_sphere.toml)。単位立方体、中心(0.5,0.5,0.5)、半径0.22の誘電体、目標寸法0.045–0.18 |
| 元データ | [mesh_sphere.msh](figures/data/mesh_sphere.msh)。Gmsh 2.2 ASCII、1,115節点、plasma 4,192 tetra / dielectric 1,546 tetra |
| 生成記録 | [mesh_sphere.mesh.json](figures/data/mesh_sphere.mesh.json)。Gmsh 4.15.2、入力・出力 SHA-256、体積、境界面数、品質 |
| 図 | [PNG](figures/generated/mesh_sphere.png) / [PDF](figures/generated/mesh_sphere.pdf)。Matplotlib 3.11.2、NumPy 2.5.4 |
| 作図記録 | [mesh_sphere.json](figures/generated/mesh_sphere.json)。元のメッシュの SHA-256、材料別体積、面・断面の数と面積 |
| 回転表示 | [mesh_sphere.html](build/mesh_sphere.html)。Plotly 7.1.0、JavaScript を同梱した HTML |
| ソース・データの照合 | [mesh_snapshot.sha256](mesh_snapshot.sha256)。リポジトリルートから `sha256sum -c docs/manuscript/mesh_snapshot.sha256` |

全762界面三角形が、両材料の四面体の境界面と一致することを作図時に検査しました。
材料別体積の合計は丸め誤差の範囲で1です。球の多面体近似の体積は
0.04395078494018919、解析値0.04460223810056549に対して約1.46%小さい値です。
切り開きは要素重心 y≥0.5 の2,851要素を残し、その露出三角形600枚を描きます。
平面 y=0.5 の切り口は三角形573個と四角形162個で、総面積は
`0.8491145372837996 + 0.15088546271620193 = 1`（丸め誤差の範囲）です。

[tests/test_plot_mesh.py](../../tests/test_plot_mesh.py)では、解析的な三角形断面積、
四角形断面積、共有面に一致する切断面の二重計数防止、元メッシュの3軸×3位置の
断面積を確認しました。4テストすべて成功しています。これは切り出しの幾何チェックであり、
PIC ソルバーの検証ではありません。
PNG を拡大して確認し、原稿に組み込んだページも確認しています。
HTML は Plotly の形式検査と書き出しを確認し、ブラウザーでの操作確認は行っていません。

Plotly とその依存は `build/mesh-tools` に隔離し、既存の仮想環境を変更していません。
再生成コマンドは [geometry.md](../geometry.md#実際のメッシュを可視化する)に記載しています。
メッシュ・生成記録・静止画・作図スクリプトは保存対象とし、HTML と一時依存は
`build/` に置いて Git の対象外とします。

## 組版と確認

本文の `input`、図、相互参照、引用キー、TeX 環境・波括弧、
Markdown のローカルリンク、Makefile の展開を静的に点検しています。
実メッシュ追加後は21個の TeX ファイル、84個の一意なラベル、6件の文献、9図です。
シミュレーターの試験は行わず、文書のビルド・描画と上記の幾何テストを確認しています。

制御ホストは `gardenia13`（ログインノード）、実行は System B の `gr20001b`、
計算ノード `xb0006`（初稿）、`xb0063`（実メッシュ追加）です。
Sys module 切替後に `spartition` と `qgroup` で
キュー・グループの利用可否を確認しました。

| job | 内容 | 結果 |
| --- | --- | --- |
| 26662342 | 初回の XeLaTeX/BibTeX 組版 | exit 0、32ページ。和文斜体と年不明のWeb資料の警告を確認 |
| 26662366 | 強調書式・年不明表記を修正して組版、プレビュー | exit 0、32ページ、最終ログの警告なし |
| 26662387 | 数式の説明・図ラベル・数値表記を調整した最終組版、プレビュー | exit 0、32ページ、最終ログの警告なし |
| 26662466 | 既存の Gmsh 生成器で球状誘電体メッシュを生成 | exit 0、1,115節点・5,738四面体 |
| 26662515 | 可視化の初回、Plotly を隔離導入、HTML 出力 | exit 0。静止画の文字間隔と3D描画順を確認 |
| 26662535 | 修正した図・HTML の生成、断面幾何テスト | exit 0、4テスト成功、描画ログの警告なし |
| 26662575 | 実メッシュ図と説明を加えて組版・プレビュー | exit 0、34ページ、最終ログの警告なし |

最終組版のコマンド（同じジョブ内で続けて PDF の画像化も実行）:

```bash
module switch SysG SysB
tssrun -p gr20001b -t 0:10:00 --rsc p=1:t=1:c=1 \
  bash -lc 'set -e; cd /LARGE0/gr20001/b36291/Github/plasmasim/docs/manuscript; hostname; export TEXINPUTS=/LARGE0/gr20001/b36291/Github/BEACH/build/manuscript-tools/texmf2018/tex//:; make > build/typeset.stdout.log 2>&1; PYTHONPATH=build/preview-deps /LARGE0/gr20001/b36291/Github/plasmasim/.venv/bin/python build/preview.py; tail -8 build/typeset.stdout.log'
```

XeTeX は TeX Live 2018。`xeCJK` と LaTeX3 関連の追加パッケージは
BEACH の追跡対象外 `build/manuscript-tools/texmf2018` から参照しました。
この一時的な環境依存パスを Makefile に組み込んでいません。
通常のビルドでは [README の依存](README.md#pdf-の作成)をインストールした環境を使います。

画像化は追跡対象外の `build/preview.py` と `build/preview-deps` に隔離した PyMuPDF を使い、
既存 `.venv` へパッケージを追加していません。プレビューのスクリプト・画像・補助依存は
原稿のビルドには不要です。初稿では全ページの contact sheet と、表紙、全8模式図、
検証表、参考文献の拡大画像を確認しました。実メッシュの追加後は、全34ページの
contact sheet と、第3章の追加した説明・実メッシュ図・次の節の拡大画像を確認しました。
実メッシュの図は PDF 上の13ページ目（本文ページ番号6、図3.1）にあります。

最終 `build/plasmasim_models.log` と `.blg` には警告・未解決参照・文字欠落・
Overfull/Underfull の報告がありません。PDF のテキスト抽出でも置換文字と `??` は0件です。
PDF・組版ログ・プレビューは `build/` に置き、Git では追跡しません。
