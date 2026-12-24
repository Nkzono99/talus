# 並列と性能

大きな計算で効く設定を、効果の大きい順に並べる。

1. 最適化した PETSc を使う（起動時に debug 版の警告が出ていないこと）
2. 1 コアに 1 rank を置く。`OMP_NUM_THREADS=1`
3. Poisson の設定を `cases/production.opts` のものにする
4. 表面と周りの格子を必要な細かさにとどめ、粒子の重みを決める（[geometry.md](geometry.md#格子の細かさ)、[plasma.md](plasma.md#初期の配置)）

## 目安

5 m 角・深さ 20 m の縦穴の帯電（粒子 1090 万個）を、KUDPC の gr10451a の 1 ノード 32 rank で測った 1 step の時間（2026-12-24）。

| 四面体 | 1 step |
|---:|---:|
| 12 万 | 42 ms |
| 79 万 | 65 ms |

60 step のうち最も速い 20 step の平均で、`cases/production.opts` を使っている。12 万セルでは粒子の飛翔が 17 ms、送り先の振り分けと交換が 7 ms、電荷の割り付けと最後の加速が 10 ms を占める。
ノードを共有する計算機では、同じ設定でも数割変わる。版や設定を比べるときは、同じ job の中で交互に流す。

## rank と thread

PETSc の反復は 1 つの rank の中では並列にならないので、**同じコア数なら MPI の rank を増やすほうが速い。** 16 コアで比べた例では、16 rank × 1 thread が
1 rank × 16 thread の 2.7 倍速かった。rank ごとのメモリが足りないときに thread を使う。

```bash
OMP_NUM_THREADS=1 srun --mpi=pmi2 talus -case case.toml -options_file cases/production.opts -o runs/example
# rank ごとに 4 thread
OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close mpiexec -n 2 talus -case case.toml -o runs/hybrid
```

## Poisson の設定

既定は相対残差 1e-11 まで解く。長い計算では、次の設定（`cases/production.opts` と同じ）で反復が半分ほどになる。

```toml
[solver]
ksp_rtol = 1e-8
pc_gamg_threshold = 0.02
[solver.petsc]
pc_gamg_aggressive_coarsening = 2
```

- 79 万セルの例では、反復が 16.9 回から 8.0 回、1 step の Poisson の時間が 18.8 ms から 12.8 ms になる
- `ksp_rtol = 1e-8` での電位は、誘電体の例で 1e-11 の解と相対 1e-9 で一致した。形が大きく違う計算では、電位と `charge_defect` を確かめて使う
- 前の step の解から反復を始める。それより前の解も使う初期推定（`-ksp_guess_type`）は、再開した計算がビット単位で続かなくなるので使わない
- 自由空間境界の反復は `[solver.exterior]` で別に設定する

## 粒子の処理

- AVX-512 のある CPU では、粒子を 8 個ずつ処理する。使ったかどうかは `run_config.txt` の `particle_kernels` に出る。結果は通常の処理とビット単位で同じ
- `particles.sort_every = 10` で、10 step ごとに粒子をセルの順に並べ替える。格子が大きく、粒子が多いほど効く。既定では行わない
- `balance.halo_layers`（既定 4）は、担当の区間の外側に写しておくセルの層の数。写しの中を飛ぶ間は通信しない

## 負荷分散

各 rank の仕事量を、四面体と粒子の数、粒子が 1 step に越えたセルの数から見積もり、均等になるように担当の区間を切り直す。
最初と、20 step ごとに調べて、偏りが大きいときだけ移す。

| キー（`[balance]`） | 既定 | 意味 |
|---|---:|---|
| `every` | 20 | 調べる間隔。0 で行わない |
| `threshold` | 1.15 | 最大 / 平均がこれを超えたら、切り直しを考える |
| `min_improvement` | 0.05 | 最大の仕事量がこの割合以上減るときだけ移す |
| `cell_weight`、`particle_weight`、`walk_weight` | 4、1、1 | 四面体 1 つ、粒子 1 個、2 つ目以降に越えたセル 1 つの重み |
| `initial` | `true` | 始める前にも行う。rank 数を変えた再開でも効く |

結果は `load_balance.csv` に出る。移しても計算の答えは変わらない（丸めの差は出る）。1 つの四面体の粒子を複数の rank で分けることはできないので、
狭い所に粒子が集中すると偏りが残る。

## 時間の内訳を見る

`summary.txt` に、飛翔、移送、割り付け、Poisson などの段階ごとの時間（rank の平均と最大）が出る。`output.phase_every = 100` で、100 step ごとの内訳を `phases.csv` に書く。
時間だけを測るときは `output.format = "none"` で state の書き出しを省ける。

Poisson の時間は `poisson` の列で見る。`diagnostics.csv` の `solve_seconds` は、電荷の割り付けと rank の待ちも含む。

## メモリと大きさの上限

`talusx lint` が、要素数、粒子数、メモリの目安を出す。粒子は 1 個 112 byte で、複数の thread を使うと詰め直しのために同じくらいの作業領域が要る。
計算の後は `summary.txt` の `max_rank_peak_rss_bytes` に実際の最大が出る。

| 対象 | 制約 |
|---|---|
| Gmsh の file の読み込み | 1 つの rank が全部を読む。大きな格子は一度 state にして `mesh.state` で読む（[geometry.md](geometry.md#計算済みの格子を使い回す)） |
| 1 回の移送 | rank ごとに 2³¹ − 1 個の粒子まで |
| 1 つの四面体で生まれる粒子 | 累積 2³² 個まで。超えると止まる |
| 自由空間境界 | 外側の面の数の 2 乗に比例した計算。`solver.bem_max_faces`（既定 8192）が上限 |
| 大きな浮遊導体 | 表面の節点が 10 万個の例で、Poisson の反復が 100 回ほどになる |

## 最適化した PETSc

KUDPC の module の PETSc は debug 版のことがある。`scripts/build_petsc_kudpc.sh` は、最適化した PETSc 3.22.4 を計算ノードで作る（すでにある場所には作らない）。

```bash
source scripts/kudpc_env.sh
tssrun -p gr20001c -t 1:00:00 --rsc p=1:t=8:c=8 -sopt srun --mpi=pmi2 \
  bash scripts/build_petsc_kudpc.sh /shared/petsc-build /shared/petsc-opt 8
```

できた PETSc を指定して、新しい build directory で TALUS を作る。

```bash
cmake -S . -B build-opt -DCMAKE_CXX_COMPILER=mpiicpx -DCMAKE_BUILD_TYPE=Release -DPETSC_DIR=/shared/petsc-opt -DPETSC_ARCH=
cmake --build build-opt -j8
export LD_LIBRARY_PATH=/shared/petsc-opt/lib:${LD_LIBRARY_PATH:-}
ldd build-opt/talus | grep petsc          # 使われる library を確かめる
```

`-DPETSC_DIR` に PETSc が見つからなければ、別の PETSc は使わずに止まる。`undefined reference to petscstack` は、header と library の版が混ざったときに出る。

## 測る道具

`cmake --build build --target <名前>` で、部分ごとの時間を測るプログラムを作れる。

| 名前 | 測るもの |
|---|---|
| `particle_benchmark` | 粒子 1 個あたりの飛翔と割り付け |
| `floating_benchmark` | 浮遊導体のある Poisson |
| `shadow_benchmark`、`builtin_benchmark` | 光の影、内蔵の格子生成 |
| `averages_benchmark`、`particle_transfer_test` | 時間平均、大量の粒子の移送 |
