# TALUS の物理モデルと数値アルゴリズム（技術書）

支配方程式から離散化、粒子と表面の相互作用、診断、適用の限界までを、数式を中心に説明する日本語の技術書（LaTeX、34 ページ）。
入口は [talus_models.tex](talus_models.tex)。入力のキーや操作の手順は本文に載せず、[文書の一覧](../README.md) に任せる。

## 組版

XeLaTeX、BibTeX、`xeCJK`、`fontspec`、`natbib`、`booktabs`、`tabularx`、`titlesec`、`hyperref`、TikZ と、フォント
TeX Gyre Termes / Heros / Cursor、Noto Serif CJK JP、Noto Sans CJK JP、Noto Sans Mono CJK JP が要る。

```bash
cd docs/manuscript
make                       # build/talus_models.pdf
```

package が別の場所にあるときは `TEXINPUTS=/path/to/texmf//: make` のように渡す。

## 章と実装の対応

本文には source の path を書かない。実装を変えたら、対応する章を直す。

| 章 | 主な source |
|---|---|
| [1 目的とモデルの位置づけ](sections/01_scope.tex) | |
| [2 支配方程式と規格化](sections/02_equations.tex) | `src/models.cpp`、`src/particles.cpp` |
| [3 有限要素と誘電体帯電](sections/03_fem.tex) | `src/field.cpp`、`src/particles.cpp`、`src/sources.cpp` |
| [4 導体と電位境界](sections/04_boundaries.tex) | `src/field.cpp`、`src/mesh.cpp`、`src/exterior.cpp`、`src/free_space.cpp` |
| [5 粒子の時間積分](sections/05_particles.tex) | `src/particles.cpp`、`src/models.cpp`、`src/simulation.cpp` |
| [6 流入と reservoir](sections/06_reservoirs.tex) | `src/sources.cpp`、`src/reservoir.cpp`、`src/outer_sheath.cpp`、`src/sheath_bridge.f90`、`scripts/prepare_sheath_reservoir.py` |
| [7 表面モデル](sections/07_surfaces.tex) | `src/models.cpp`、`src/sources.cpp`、`src/shadow.cpp` |
| [8 統計表現と並列計算](sections/08_sampling_parallel.tex) | `src/weights.cpp`、`src/balance.cpp`、`src/distributed_mesh.cpp`、`include/talus/random.hpp`、`src/state_io.cpp` |
| [9 診断量、保存則、検証](sections/09_diagnostics_validation.tex) | `src/surface.cpp`、`src/field.cpp`、`src/simulation.cpp`、`src/run_report.cpp`、`src/*verification.cpp` |
| [10 適用範囲と記載事項](sections/10_limits.tex) | |

第 9 章の表の値は、`talus -verify`、`-verify_extensions`、`-verify_floating` が標準出力に書く値である（[validation.md](../validation.md)）。

## 図

模式図 8 点は `figures/*.tex` の TikZ で、本文と一緒に組版される。式と節の対応は [figure_trace.yaml](figures/figure_trace.yaml) にある。

四面体メッシュの図（図 3.1）は、[設定](figures/data/mesh_sphere.toml) から作った [メッシュ](figures/data/mesh_sphere.msh) を
[scripts/plot_mesh.py](../../scripts/plot_mesh.py) で描いたものである。repository の一番上で作り直せる。

```bash
python scripts/plot_mesh.py docs/manuscript/figures/data/mesh_sphere.msh \
  --output docs/manuscript/figures/generated/mesh_sphere --slice-axis y
```

## 文献

[references.bib](references.bib) は手法の背景として引くもので、TALUS の実装がその手法と同じであることを意味しない。

| キー | 引いている内容 |
|---|---|
| `Han2016` | 誘電体の界面の電荷と両側の電場を扱う有限要素 PIC |
| `Marholm2020` | 導体の電荷の拘束を組み込んだ非構造格子の PIC |
| `Qin2013` | Boris の回転 |
| `Vranic2015` | 2 粒子への併合。TALUS は非相対論で、各方向の分散を保つ形で使う |
| `PETScKSP` | 反復解法と前処理 |
| `NGBEM` | 有限要素と境界要素の連成の式。TALUS は Galerkin 法ではなく選点法で離散化する |

本文と模式図の下書きには AI（Codex）を使った。投稿原稿に使うときは、著者が内容を確かめる。
