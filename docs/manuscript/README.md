# plasmasim の物理モデルと数値アルゴリズム

BEACH の `docs/manuscript` に合わせた、日本語の論文・技術書形式の LaTeX 初稿です。
[plasmasim_models.tex](plasmasim_models.tex) を入口に、全10章、日英の概要、目次、
数式、8点の TikZ 模式図、実メッシュの可視化、図・表目次、
[参考文献](references.bib)を収めています。
この作業ツリーでは [PDF（34ページ）](build/plasmasim_models.pdf) も作成しています。

本文は物理モデルと数値手法の説明に集中させ、入力キーやソースパスは載せていません。
実装・既存ドキュメント・検証記録への対応は [provenance.md](provenance.md) にあります。
操作方法は [リポジトリの README](../../README.md) と既存の各機能ドキュメントを参照してください。

## 内容

| 章 | 内容 |
| --- | --- |
| [1 目的とモデルの位置づけ](sections/01_scope.tex) | 静電 PIC の対象、誘電体と導体、先行手法との関係 |
| [2 支配方程式と規格化](sections/02_equations.tex) | Vlasov–Poisson、固定磁場、SI 基準量、マクロ粒子 |
| [3 有限要素と誘電体帯電](sections/03_fem.tex) | 界面条件、実メッシュと断面、弱形式、P1 配置と力、局所自由電荷 |
| [4 導体と電位境界](sections/04_boundaries.tex) | 全電荷拘束、縮約行列、周期・中和背景、FEM–BEM |
| [5 粒子の時間積分](sections/05_particles.tex) | Lorentz 半ステップ、面交差、出生・衝突時刻、捕捉反射 |
| [6 流入と reservoir](sections/06_reservoirs.tex) | Maxwell 入射流束、斜め面、密度制御、一次元シースからの近似 |
| [7 表面モデル](sections/07_surfaces.tex) | 吸収・反射、光・熱・二次電子、部分影、電荷の行先 |
| [8 統計表現と並列計算](sections/08_sampling_parallel.tex) | 初期ロード、分割・併合の保存量、MPI/OpenMP、乱数、再開 |
| [9 診断と検証](sections/09_diagnostics_validation.tex) | 電荷・エネルギー、consistent flux、時間平均、既存検証と収束 |
| [10 適用範囲と記載事項](sections/10_limits.tex) | 暫定近似、研究ケースごとの確認、論文の方法節に残す情報 |

静的メッシュの粒子分割・併合は動的 AMR と区別し、密度制御は外部プラズマの物理的な
閉じ方を保証するものではないと明記しています。部分影の面内一様出生、捕捉反射の
滑り処理、シースからの流束一致近似も本文に含めています。

## 説明図

8点の TikZ 模式図と、Gmsh で新しく生成した四面体メッシュの可視化1点を収めています。
メッシュの図は、プラズマ・誘電体の実際の節点と要素接続から作成しています。
電場・粒子のシミュレーション結果や性能測定図は新規生成していません。
各図の根拠となる式・節と注意点は [figures/figure_trace.yaml](figures/figure_trace.yaml) に記録しています。

| 内容 | 作図ソース |
| --- | --- |
| プラズマ・誘電体・導体の領域分担 | [domain.tex](figures/domain.tex) |
| 体積粒子と面衝突点の P1 配置 | [deposition.tex](figures/deposition.tex) |
| 実メッシュ：表面三角形、3D切り開き、中央断面、界面拡大 | [actual_mesh.tex](figures/actual_mesh.tex)、[作図スクリプト](../../scripts/plot_mesh.py) |
| 浮遊導体の自由度縮約 | [conductor.tex](figures/conductor.tex) |
| 外部 Laplace 問題との連成 | [exterior.tex](figures/exterior.tex) |
| 一ステップの計算サイクル | [cycle.tex](figures/cycle.tex) |
| reservoir の密度制御 | [reservoir.tex](figures/reservoir.tex) |
| 光子の進行方向と遮蔽 ray | [shadow.tex](figures/shadow.tex) |
| 粒子の分割と二粒子併合 | [resampling.tex](figures/resampling.tex) |

共通の色・線・文字設定は [figures/styles.tex](figures/styles.tex) にあります。
模式図は LaTeX と一緒に組版され、実メッシュ図は生成済みの PDF を読み込みます。
原稿の組版だけなら作図用 Python や shell escape は不要です。

実メッシュは [PNG](figures/generated/mesh_sphere.png)、
[ベクトル PDF](figures/generated/mesh_sphere.pdf)、
[回転・拡大できる HTML](build/mesh_sphere.html) からも確認できます。
HTML はこの作業ツリーの生成物です。手元のブラウザーで開くと、
表面・切り開き・断面を切り替えて回転でき、外部 CDN への接続は不要です。
1,115節点・5,738四面体の [元データ](figures/data/mesh_sphere.msh)、
[設定](figures/data/mesh_sphere.toml)、[生成記録](figures/data/mesh_sphere.mesh.json)、
[作図時の幾何チェック](figures/generated/mesh_sphere.json) を保存しています。
断面は元の三次元要素の切り口なので、三角形と四角形が混在します。
再生成と任意のメッシュへの使い方は [幾何の文書](../geometry.md#実際のメッシュを可視化する)を参照してください。

## PDF の作成

XeLaTeX、BibTeX、`xeCJK`、`fontspec`、AMS 数式パッケージ、`natbib`、
`booktabs`、`tabularx`、`titlesec`、`hyperref`、TikZ が必要です。
欧文は TeX Gyre Termes/Heros/Cursor、和文は Noto Serif CJK JP、
Noto Sans CJK JP、Noto Sans Mono CJK JP を使います。
別のフォントを使う場合は入口の TeX ファイルの指定を変更してください。

ローカル PC または計算ノードの割当内で実行します。

```bash
cd /path/to/plasmasim/docs/manuscript
make
```

出力は `build/plasmasim_models.pdf`。XeLaTeX → BibTeX → XeLaTeX 2回の順で
参照を解決します。PDF と補助ファイルはこのディレクトリの `.gitignore` で除外します。

KUDPC では `hostname`、`module list`、`spartition`、`qgroup` を確認して、
利用可能なキューへ組版を投入してください。

```bash
tssrun -p <確認済みのqueue> -t 0:10:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd /path/to/plasmasim/docs/manuscript && make'
```

## 作成・確認状況

2026年11月9日の作業ツリー（基点 `4aaf741ee4d1c9d783679165f742a66601c676ed`）を調査して作成しました。
既存の未コミット変更を含む実装との対応は [provenance.md](provenance.md) に示しています。
本文の検証数値は既存記録の抜粋であり、今回新しくシミュレーターを実行した結果ではありません。

System B の `gr20001b` キュー、1プロセス・1コアで組版しました。
初稿は `xb0006` で32ページ、実メッシュを加えた版は `xb0063` で34ページを生成しました。
全ページの一覧と、追加した図・本文の拡大表示を確認しています。
幾何の可視化は解析的な断面積・共有面・実メッシュの9断面を含む4テストが通っています。
組版と可視化の記録は [provenance.md](provenance.md#組版と確認) にあります。
最終 XeLaTeX/BibTeX ログに警告、未解決の引用・参照、文字欠落、行のはみ出しはありません。
ソースの相互参照・引用キー・入力ファイル・対応資料へのリンクも静的に確認しました。

この環境の TeX Live 2018 では、BEACH の組版時に用意された同世代の追加パッケージを
`TEXINPUTS` で参照しました。既存の TeX インストールや Python 環境は変更していません。
実行コマンドとジョブ記録は [provenance.md](provenance.md#組版と確認) にあります。
通常の TeX 環境で必要パッケージが揃っていれば `make` だけで作成できます。

この技術初稿の調査・文章・模式図作成には Codex を使用しました。
投稿原稿へ転用する場合は、著者による内容確認と実際の研究条件への書き換えを行ってください。
