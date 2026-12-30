# AGENTS.md

TALUS で作業するエージェント向けの入口。KUDPC の一般手順は利用者の環境の skill に従い、ここには TALUS に固有の
前提と判断だけを置く。

## 何のコードか

非構造四面体格子の静電 PIC（C++17、MPI + OpenMP、PETSc、並列 HDF5）。粒子を四面体の中で直線に飛ばし、P1 要素で
Poisson 方程式を解き、誘電体と浮遊導体の表面にたまる電荷を次の場に入れる。

| 場所 | 内容 |
|---|---|
| `src/particles.cpp` | 粒子の飛翔、面の出来事、rank 間の移送、電荷の割り付け |
| `src/sources.cpp`、`reservoir.cpp`、`weights.cpp` | 流入・放出、密度制御、重みの分割と併合 |
| `src/outer_sheath.cpp`、`sheath_bridge.f90` | 箱の上端と外側の 1 次元シースの接合。外側は sheath-model（`TALUS_SHEATH_MODEL`）が解く |
| `src/field.cpp`、`exterior.cpp` | 剛性行列、PETSc の解法、浮遊導体、誘電体の漏れ電流、自由空間境界 |
| `src/node_solver.cpp`、`multigrid.cpp`、`sparse_kernels.cpp`、`node_team.cpp` | 複数の rank のときの Poisson の解法。反復、粗い格子、行列の積、共有メモリ |
| `src/flight_exchange.cpp`、`row_exchange.cpp` | rank の間の、粒子の移送と節点の値の受け渡し。ノードの中は共有メモリ、間は MPI |
| `src/mesh.cpp`、`distributed_mesh.cpp`、`balance.cpp` | 格子、Morton 順の分割、負荷分散 |
| `src/main.cpp`、`run_options.cpp` | 入口、オプションの読み取りと使われないオプションの検査 |
| `src/simulation.cpp`、`run_report.cpp` | 準備と時間ループ、設定・診断の CSV・まとめの出力 |
| `src/state_io.cpp`、`state_file.cpp`、`xdmf.cpp` | checkpoint の中身、並列 HDF5 の読み書き、ParaView 用の目録 |
| `src/log_files.cpp`、`core_waker.cpp`、`memory_policy.cpp` | 診断の CSV を裏のスレッドで書く、使っていない側の hardware thread を眠らせない、メモリのページを動かさせない |
| `src/data_export.cpp` | `[export]`。計算中の値を CoToCoA（`TALUS_COTOCOA`）で別のプログラムへ送り、外部の電場・磁場を受け取る |
| `src/verification_modes.cpp`、`*_verification.cpp`、`tests/` | 組込の検証と CTest。本体と同じ関数を使う |
| `include/talus/options.def` | 全オプションの登録。変えたら `python3 scripts/generate_case_reference.py` |
| `talus/` | 解析の Python package（配布名 `talus-pic`、CLI は `talusx`） |

## 守ること

- **1 rank・1 thread の結果はビット単位で保つ。** 高速化は旧版と同じ checkpoint から再開し、
  `scripts/compare_states.py` で比べる。rank 数や thread 数を変えたときの差は丸め（1e-13 程度）まで。
  結果を変える変更は、変わる理由と大きさを文書に書く。
- **1 rank の再開はビット単位で続く。** 過去の解に依る初期推定（`-ksp_guess_type`）を既定にしない。複数の rank では、
  再開しなくても丸めの差が入る（[docs/design.md](docs/design.md#乱数と再現性)）。試験では 1 rank をビット単位、複数の rank を丸めの範囲で比べる。
- **通らない条件は止める。** 粒子の見失い、電荷収支、残差の検査を緩めて先へ進めない。
- **共有メモリでほかの rank を待つところは `await`（`include/talus/node_team.hpp`）で書く。** 待つ間も MPI を進める。進めないと、
  送りかけのメッセージが動かず、その rank や `[export]` の受け手と互いに待ち合って止まることがある。
- **変異テストの一覧を合わせる。** `tests/physics_mutants.py` は source の 1 か所に一意に対応する文字列を持つ。
  `python3 -B tests/mutation_campaign.py --check` を通す。
- **文書は今の版の使い方と方法だけを書く。** 1 つの話題は 1 つの file に置き、[docs/README.md](docs/README.md) の一覧に載せる。
  開発の経過、試作の比較、job id、計画は文書に書かず、commit と PR の説明に残す。
- `schemas/export.schema.json` は CoToCoA の `schema/export.schema.json` の写しで、手で直さない。送る量と受け取る値の名前と列は
  `src/data_export.cpp`、`scripts/generate_case_reference.py`、[docs/data_export.md](docs/data_export.md) でそろえる。
- `docs/manuscript/figures/data/` は図 3.1 の元のメッシュで、テストも読む。書き換えない。
- 内部の名前空間 `ps::`、`PS_OPTION`、`ps_check` は旧名 plasmasim のなごりで、そのままにする。
- 版は `talus/_version.py` の 1 か所。CMake と Python package が読む。

## 検証

全テスト（55 本。`TALUS_SHEATH_MODEL` で 2 本、`TALUS_COTOCOA` で 1 本増える）は 1 つの割り当ての中で並列に流す。32 core で約 10 分。

```bash
sbatch -p gr10451a -t 0:40:00 --rsc p=32:t=1:c=1 -o LOG scripts/check_all_kudpc.sh "$PWD" /shared/task/check HEAD
```

指定するのは commit なので、先に commit する。`TALUS_PYTHON`、`TALUS_FIXTURES`、`PETSC_DIR` は
[docs/verification.md](docs/verification.md) を参照。MPI のテストを hydra の `mpiexec` で並べると core が重なって遅い
（verification_mpi2 が 366 秒、`srun --exact` なら 8 秒）。
