# ビルドと実行

## 要るもの

| | 版 |
|---|---|
| CMake | 3.16 以上 |
| C / C++17 コンパイラと MPI | OpenMP に対応したもの。MPI だけで使うなら `-DTALUS_OPENMP=OFF` |
| PETSc | 3.22 以上、実数・倍精度 |
| HDF5 | 1.10 以上、並列版の C ライブラリ |
| OpenSSL（Crypto）、pkg-config | |

PETSc と HDF5 は、同じ MPI でビルドしたものを使う。乱数の PCG64 と TOML の読み取り（toml++ 3.4.0）は `third_party/` に同梱してあり、
ビルド中に通信はしない。

```bash
pkg-config --modversion PETSc
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx
cmake --build build -j4
```

- PETSc が見つからないときは、その `lib/pkgconfig` を `PKG_CONFIG_PATH` に足す。または `-DPETSC_DIR=PREFIX`（`-DPETSC_ARCH=ARCH`）か
  `-DPETSC_PKGCONFIG_DIR=DIR` で指す
- HDF5 が見つからないときは `-DHDF5_ROOT=/path/to/parallel-hdf5`
- Intel のコンパイラでは、丸めと NaN の検査を守るため `-fp-model=precise` を自動で付ける。`-DTALUS_XHOST=ON` は、build した計算機の CPU に合わせた
  最適化（既定は OFF）
- debug 版の PETSc は遅い。最適化した PETSc の作り方は [performance.md](performance.md#最適化した-petsc)

## 外側のシースを使う

`mode = "outer_sheath"`（[reservoirs.md](reservoirs.md#上端を外側のシースにつなぐ)）には、Fortran の library
[sheath-model](https://github.com/Nkzono99/sheath-model) 0.15 の source と Fortran 2008 のコンパイラが要る。

```bash
git clone --depth 1 --branch v0.15.0 https://github.com/Nkzono99/sheath-model.git
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
  -DTALUS_SHEATH_MODEL="$PWD/sheath-model"
```

- Fortran のコンパイラは `-DCMAKE_Fortran_COMPILER=ifx` のように選べる。Intel では `ifx` と `ifort`、GNU では `gfortran` 8 以上
- 省略すると、この機能だけが無い実行ファイルができる。使おうとすると、始まる前にエラーで止まる

計算中に別のプログラムとデータを受け渡す機能も、同じように source を指して加える（`-DTALUS_COTOCOA`、[data_export.md](data_export.md#用意)）。

## Python の道具

ソルバーの実行に Python は要らない。解析、Gmsh での格子生成、図の作成に使う（3.10 以上）。

```bash
uv venv --python python3.12 .venv
uv pip install --python .venv/bin/python -e .                        # 解析の package と talusx
uv pip install --python .venv/bin/python -r requirements-tools.txt   # Gmsh を使う格子生成
```

1 次元シースの解から流入を作る `scripts/prepare_sheath_reservoir.py` には、別の package `sheath_model` が要る（[reservoirs.md](reservoirs.md)）。

## 実行

```bash
mpiexec -n 4 ./build/talus -case cases/dielectric.toml -o runs/dielectric
# MPI 2 rank × OpenMP 4 thread。launcher でも各 rank に 4 コアを割り当てる
OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close mpiexec -n 2 ./build/talus -case cases/dielectric.toml -o runs/hybrid
```

よく使う option は `-case FILE`、`-o DIR`、`-steps N`、`-restart FILE`、`-ksp_rtol VALUE`。一覧は `talus -help` と
[Parameters.md](reference/Parameters.md)。規格化した値で書く以前の形式（`cases/*.opts`、`-options_file`）も使える。

外部の Gmsh の格子は `-mesh FILE` で読む。

```bash
.venv/bin/python scripts/make_sphere.py runs/sphere.msh
mpiexec -n 4 ./build/talus -mesh runs/sphere.msh -steps 40 -output runs/sphere
```

## KUDPC（京都大学スパコン）

- `scripts/kudpc_env.sh` を source すると、module と PETSc の場所がそろう。使う system と partition は `TALUS_KUDPC_SYSTEM`・`TALUS_KUDPC_PARTITION` で変える
- MPI の実行は計算ノードで、`srun --mpi=pmi2` を使う
- build と全テストは、1 つの割り当ての中でまとめて流せる（[verification.md](verification.md#kudpc-での全検証)）

`scripts/kudpc_check_job.py` は、渡したコマンドを batch job として投入し、終わるまで待つ（16 コア、60 分まで）。
コマンドは `--workdir` の場所で動くので、path は絶対 path で渡す。

```bash
python3 scripts/kudpc_check_job.py --threads 4 --minutes 10 --workdir "$PWD/runs/build-job" -- \
  bash -c "cmake -S '$PWD' -B '$PWD/build' -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpiicc -DCMAKE_CXX_COMPILER=mpiicpx && cmake --build '$PWD/build' -j4"
python3 scripts/kudpc_check_job.py --ranks 4 --threads 1 --minutes 10 --workdir "$PWD/runs/dielectric-job" -- \
  "$PWD/build/talus" -case "$PWD/cases/dielectric.toml" -o "$PWD/runs/dielectric"
```

## 旧名（plasmasim）から移る

2026-12-23 に `plasmasim` から改名した。

- 実行ファイルは `talus` と `talus-case`、Python は `import talus`、解析の command は `talusx`
- 環境変数と CMake option の `PLASMASIM_*` は `TALUS_*` になった
- 旧名の版が書いた HDF5 state はそのまま読める。格子の cache（`.talus-mesh-cache`）は作り直しになる
