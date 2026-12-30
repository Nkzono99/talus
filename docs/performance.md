# 並列と性能

大きな計算で効く設定を、効果の大きい順に並べる。

1. 最適化した PETSc を使う（起動時に debug 版の警告が出ていないこと）
2. 1 コアに 1 rank を置く。`OMP_NUM_THREADS=1`
3. Poisson の設定を `cases/production.opts` のものにする
4. 表面と周りの格子を必要な細かさにとどめ、粒子の重みを決める（[geometry.md](geometry.md#格子の細かさ)、[plasma.md](plasma.md#初期の配置)）

## 目安

5 m 角・深さ 20 m の縦穴の帯電（粒子 1090 万個）を、KUDPC の Xeon Max 9480（1 ノード 112 コア）で測った 1 step の時間（2026-12-27）。

| 四面体 | 32 rank | 112 rank（1 ノード） | 448 rank（4 ノード） |
|---:|---:|---:|---:|
| 12 万 | 20 ms | 6.7 ms | 2.7 ms |
| 25 万 | 16 ms | 5.7 ms | 2.4 ms |
| 79 万 | 32 ms | 9.8 ms | 3.9 ms |

再開から 3000 step の計算の、201 step 目からの平均で、担当を切り直す時間を含む。`cases/production.opts` と `particles.sort_every = 10` を使っている。
25 万セルの 112 rank では、粒子の飛翔（加速と電荷の割り付けを含む）が 3.3 ms、Poisson が 0.9 ms、移送とその待ちが 0.8 ms を占める。
448 rank では 1 rank の粒子が 2.4 万個になり、Poisson が 0.7 ms、移送とその待ちが 0.5 ms で、合わせて半分を超える。
格子を 200 万セル、粒子を 8000 万個にした同じ計算は、448 rank で 17 ms、896 rank（8 ノード）で 11 ms だった。
始めの 100 step ほどは、担当の区間がまだ落ち着かず、これより遅い。ノードを共有する計算機では、同じ設定でも数割変わる。版や設定を比べるときは、同じ job の中で交互に流す。

## rank と thread

1 rank の中では、PETSc の反復は並列にならず、電荷の割り付けも thread を増やした分ほどは速くならない。**同じコア数なら MPI の rank を増やすほうが速い。**
16 コアで 20 万セルと 25 万セルの例を比べると、16 rank × 1 thread を 1 として、1 step の時間は 4 rank × 4 thread で約 2.2、1 rank × 16 thread で約 10 だった。
rank ごとのメモリが足りないときに thread を使う。

```bash
OMP_NUM_THREADS=1 srun --mpi=pmi2 talus -case case.toml -options_file cases/production.opts -o runs/example
# rank ごとに 4 thread
OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close mpiexec -n 2 talus -case case.toml -o runs/hybrid
```

同じノードの rank どうしは、粒子、電荷、電位を MPI の共有メモリ（Linux では `/dev/shm`）で受け渡す。Poisson を PETSc で解くときも使う。
番号の近い rank は担当の区間も近いので、番号の順にノードへ詰めて置く（Slurm の `srun` の既定）。

rank はコアに固定する（`srun` は固定する）。1 コアに 2 つの hardware thread がある CPU では、使っていないほうが深く眠ると、コアがメモリを読む速さが
3 分の 2 ほどに落ちることがある。計算の間、各 rank の補助の thread が、割り当てられた hardware thread を 0.1 秒ごとに起こして、これを防ぐ。

Linux は、メモリのページを使っている CPU の近くへ自動で移そうとする（`kernel.numa_balancing`）。だれが使っているかを調べるためにページへのアクセスを時々止めるので、
1 つの rank が 1〜3 ms 止まり、ほかの rank がそれを待つ。上の表の計算では、1 step が 112 rank で 4〜11%、448 rank で 0〜7% 延びた。rank の CPU がすべて 1 つの NUMA node にあれば、
TALUS は始めに自分のメモリ方針を「近くに置く」（`numactl -l` と同じ）にして、これを避ける。方針を自分で指定した（`numactl`）ときは変えない。
`run_config.txt` の `pages_can_move` が 1 なら、ページが移されることがある（container などで方針を調べられないときも 1）。

## Poisson の設定

2 つ以上の rank では、組込の共役勾配法と多重格子で解く。最初のノードの rank が、共有メモリの上で計算する。1 rank では PETSc の CG と GAMG を使う。
既定は相対残差 1e-11 まで解く。長い計算では、次の設定（`cases/production.opts` と同じ）で反復が減る。`pc_gamg_*` は 1 rank のときだけ効く。

```toml
[solver]
ksp_rtol = 1e-8
pc_gamg_threshold = 0.02
[solver.petsc]
pc_gamg_aggressive_coarsening = 2
```

- 上の表の 79 万セル・112 rank では、`ksp_rtol` を 1e-11 から 1e-8 にすると、反復が 9.0 回から 5.5 回、1 step の Poisson の時間が 1.6 ms から 1.1 ms になる
- `ksp_rtol = 1e-8` での電位は、誘電体の例で 1e-11 の解と相対 1e-9 で一致した。形が大きく違う計算では、電位と `charge_defect` を確かめて使う
- 前の step の解から反復を始める。それより前の解も使う初期推定（`-ksp_guess_type`）は、再開した計算がビット単位で続かなくなるので使わない
- 自由空間境界の反復は `[solver.exterior]` で別に設定する

## 粒子の処理

- AVX-512 のある CPU では、粒子を 8 個ずつ処理する。使ったかどうかは `run_config.txt` の `particle_kernels` に出る。結果は通常の処理とビット単位で同じ。
  粒子種が 8 を超える計算では 1 個ずつ処理する
- `particles.sort_every = 10` で、10 step ごとに粒子をセルの順に並べ替える。格子が大きく、粒子が多いほど効く。既定では行わない
- `balance.halo_layers`（既定 4）は、担当の区間の外側に写しておくセルの層の数。写しの中を飛ぶ間は通信しない

## 負荷分散

各 rank の担当は、Morton 順に並べた四面体の連続した区間である。`every` step ごとに、待ち時間を除いて各 rank が働いた時間を比べ、偏りがあれば、
最も忙しい rank の仕事が最も少なくなる位置で区間を切り直す。切り直しには 0.1 秒ほどかかるので、偏りで失った時間が、前の切り直しにかかった時間を超えてから行う。
切り直しても偏りが半分にならなかったときは、次はその 2 倍、4 倍と、もっと多くの時間を失うまで待つ（最大 64 倍）。
ただし、偏りが、切り直した後に残っていた量の 2 倍を超えている間は、1 倍で切り直す。ここで比べる「残っていた量」は、その前の切り直しの後の値の 2 倍までとする。
一部のノードが遅い間に測った時間で切り直してしまい、偏りがかえって増えたときに、直すのを待たせないためである。

切り直す前の `every` step の間は、粒子の飛翔、放出と流入、面での出来事にかかった時間を四面体ごとに測る。そのため、最初の切り直しは、
計算を始めるか再開してから、早くても 2 回目に調べるときになる。残りの時間は、四面体と粒子の数、粒子が 1 step に越えたセルの数から見積もった
仕事量に比例させて、担当の四面体に割り振る。

| キー（`[balance]`） | 既定 | 意味 |
|---|---:|---|
| `every` | 20 | 調べる間隔。0 で行わない |
| `measured` | `true` | 働いた時間で決める。`false` では、見積もった仕事量だけで決める |
| `threshold` | 1.05 | 最大 / 平均がこれを超えたら、切り直しを考える |
| `min_improvement` | 0.03 | 最大の仕事量がこの割合以上減るときだけ移す |
| `cell_weight`、`particle_weight`、`walk_weight` | 4、1、2.5 | 見積もりの重み。四面体 1 つ、粒子 1 個、2 つ目以降に越えたセル 1 つ |
| `initial` | `true` | 始める前にも、見積もった仕事量で行う。rank 数を変えた再開でも効く |

結果は `load_balance.csv` に出る。移しても計算の答えは変わらない（丸めの差は出る）。1 つの四面体の粒子を複数の rank で分けることはできないので、
狭い所に粒子が集中すると偏りが残る。

## 時間の内訳を見る

`summary.txt` に、飛翔、移送、割り付け、Poisson などの段階ごとの時間（rank の平均と最大）が出る。`output.phase_every = 100` で、100 step ごとの内訳を `phases.csv` に書く。
時間だけを測るときは `output.format = "none"` で state の書き出しを省ける。

通信の待ち時間は、待っていた段階に入る。`exchange` は粒子の移送と、ログに書く値の集計。最も遅い rank を待つ時間は、ほとんどここに出る。`poisson` は電荷を集めて解き、
電位を配る時間、`assemble` は表面の値や時間平均を節点で足し合わせる時間、`other` はどの段階でもない時間である。

## メモリと大きさの上限

`talusx lint` が、要素数、粒子数、メモリの目安を出す。粒子は 1 個 96 byte で、並べ替えにはさらに 16 byte の作業領域が要る。
担当を切り直すときは、粒子を少しずつ送り、出て行った粒子の場所に入れるので、メモリはほとんど増えない。
計算の後は `summary.txt` の `max_rank_peak_rss_bytes` に実際の最大が出る。

| 対象 | 制約 |
|---|---|
| Gmsh の file の読み込み | 1 つの rank が全部を読む。大きな格子は一度 state にして `mesh.state` で読む（[geometry.md](geometry.md#計算済みの格子を使い回す)） |
| 1 つの rank | 粒子 2³¹ 個、四面体 2²⁶（6700 万）個まで。1 回の移送は 2³¹ − 1 個まで |
| 粒子種 | 64 種まで |
| 1 つの四面体で生まれる粒子 | 累積 2³² 個まで。超えると止まる |
| 組込の Poisson の解法 | 最初の rank が行列の全体を集めて準備する。0 でない成分は 2³¹ − 1 個まで（四面体の格子で節点 1.4 億個ほど） |
| 自由空間境界 | 計算の始めに外側の三角形の数の 3 乗、毎 step に 2 乗に比例した計算。`solver.bem_max_faces`（既定 8192）が上限 |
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
