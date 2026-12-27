# TALUS

**T**etr**A**hedral p**L**asma–s**U**rface **S**imulator。プラズマにさらされた誘電体と浮遊導体の表面が、場所ごとに
どう帯電するかを計算する。非構造の四面体格子を使う三次元の静電 PIC で、粒子の飛翔、表面にたまる電荷、
プラズマと誘電体内部の電位をまとめて時間発展させる。

研究用に開発中（2026-12-23 まで `plasmasim`。[旧名から移る](docs/build.md#旧名plasmasimから移る)）。

## できること

- **形**: 平坦な地面と斜面、穴、クレーター、溝、ボルダー、球・箱・円柱・管・穴あき板、それらをつないだ物体、OBJ。
  格子の幅はデバイ長と形から自動で決まり、表面の近くほど細かくなる
- **プラズマ**: 複数の粒子種、ドリフト、継続流入、一様な固定磁場、周期境界と自由空間境界
- **上流**: 箱の上端を、その上に続く 1 次元シースの解につなぎ、電位と流入を計算の途中で合わせ続ける（sheath-model が要る）
- **表面**: 光電子（影の計算つき）・二次電子・熱電子の放出、反射と散乱、物体ごとの誘電率、浮遊導体
- **計算**: MPI + OpenMP、粒子数に応じた負荷分散、rank 数を変えられる再開
- **連携**: 計算中の電位・表面・粒子を、同じジョブの Python などのプログラムへ直接送る（CoToCoA が要る）

動的な格子細分化（AMR）、電磁場の時間発展、体積中の衝突は、まだ無い。

## 使い始める

CMake、C++17 と MPI のコンパイラ、PETSc（実数・倍精度、3.22 以上）、並列版の HDF5、OpenSSL が要る。
導入のしかたと、京都大学スパコン（KUDPC）での手順は [docs/build.md](docs/build.md)。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx
cmake --build build -j4
mpiexec -n 4 ./build/talus -case cases/dielectric.toml -o runs/dielectric
```

箱の下側に置いた誘電体が、上側の電子とイオンを受けて帯電していく例。結果は付属の Python package で見る
（場と表面は、ParaView で `.xdmf` を開いても見られる）。

```bash
python -m pip install -e .
talusx info runs/dielectric -o info.png
talusx slice runs/dielectric --axis y --value .5 --field phi -o slice.png
```

自分の計算は、`cases/` の TOML を写して物理単位で書く。

| 例 | 内容 |
|---|---|
| `cases/dielectric.toml` | 上の例 |
| `cases/driven_charging.toml` | 継続流入と表面からの放出 |
| `cases/periodic.toml`、`cases/free_space.toml` | 周期境界、自由空間境界 |
| `cases/outer_sheath.toml` | 平らな月面。箱の上端を外側のシースにつなぐ |
| `cases/cavity_emses.toml`、`cases/cavity_emses_pe.toml` | 月面の縦穴（光電子なし、あり） |
| `cases/geometry/` | 地形、ボルダー、OBJ |

## 文書

| 知りたいこと | 文書 |
|---|---|
| ケースの書き方、全パラメータ | [docs/cases.md](docs/cases.md)、[docs/reference/Parameters.md](docs/reference/Parameters.md) |
| 形と格子 | [docs/geometry.md](docs/geometry.md) |
| プラズマ、流入、表面の設定 | [docs/plasma.md](docs/plasma.md)、[docs/reservoirs.md](docs/reservoirs.md)、[docs/surfaces.md](docs/surfaces.md) |
| 出力の file、再開、Python での解析 | [docs/outputs.md](docs/outputs.md)、[docs/python_package.md](docs/python_package.md) |
| 計算中のデータを別のプログラムへ送る、外部の電場・磁場を受け取る | [docs/data_export.md](docs/data_export.md) |
| 解いている式と、確かめた範囲 | [docs/design.md](docs/design.md)、[docs/validation.md](docs/validation.md) |
| 速くする設定 | [docs/performance.md](docs/performance.md) |
| 全部の一覧 | [docs/README.md](docs/README.md) |

## 検証

```bash
mpiexec -n 4 ./build/talus -verify -verify_directory runs/verify
```

解析解との比較、電荷とエネルギーの収支、rank 間の移送などを確かめる組込の検証。全テストの流し方は
[docs/verification.md](docs/verification.md)、結果は [docs/validation.md](docs/validation.md)。
計算中に電荷収支やソルバーの残差が許容を超えたとき、粒子を見失ったときは、続けずに止まる。

## ライセンス

[Apache License 2.0](LICENSE)。同梱の `third_party/pcg-cpp`（Apache-2.0 または MIT）と `third_party/tomlplusplus`（MIT）は
それぞれの条件に従う。
