# 粒子の仕事量に応じた負荷分散

四面体の Morton 順を保ったまま MPI rank の担当区間を変える、重み付き SFC
(space-filling curve) 分割を実装した。外部の分割ライブラリは追加しない。
初期化時だけでなく、PIC の実行途中でも要素・粒子・蓄積した表面電荷を移せる。
OhHelp を組み込む方式ではなく、各要素を一つの rank が所有する方式である。
以下の性能測定は静電拡張前の `5f5094b` の記録。流入・放出・磁場・自由空間境界を
含む現在の検証は [es_validation.md](es_validation.md)に分ける。

## コストと実行条件

要素 T の見積もりコストは
`w_T = cell_weight + particle_weight * sum_p(1 + walk_weight * max(0, crossings_p - 1))`。
和は現在 T に所属する粒子について取り、`crossings` は直前の drift のセル訪問試行数
（最後のセルや反射後の再訪も含む）を使う。電子・イオンの速度や経路の違いを
個々の粒子の実績で反映し、実行時間やスレッドの完了順には依存しない。
初期化・restart 直後など訪問履歴がない粒子はコスト1とする。
粒子が存在しない誘電体内部にも正の cell cost を与える。既定は cell=4、particle=1、walk=1。
`-balance_walk_weight 0` は従来の粒子数モデルに戻す。
これは要素処理と粒子処理の相対重みであり、秒単位の実測コストではない。
`work_imbalance = max_rank(work) / mean_rank(work)`、粒子の不均衡も同じ定義。

初期粒子生成後、最初の電荷配置・Poisson solve の前に初期分割を調整する。
既定では、その後 20 step ごとに完了した velocity-Verlet step の状態で確認する。
最終 step の直後は再分割しない。初期分割と実行途中の確認は別々に無効化できる。
rank 数を変えて再開したときは、読み込んだ区間が粒子の分布と関係なく切られるので、最初の step の前にも
初期分割と同じ調整をする。同じ rank 数の再開では保存した分割を保つ。

| オプション | 既定 | 意味 |
|---|---:|---|
| `-balance_initial` | true | 初期粒子数による分割調整。rank 数を変えた再開にも効く |
| `-balance_every` | 20 | 途中の確認間隔。0 で無効 |
| `-balance_cell_weight` | 4 | 要素一つのコスト。有限の正数 |
| `-balance_particle_weight` | 1 | 粒子一つのコスト。有限の非負数 |
| `-balance_walk_weight` | 1 | 最初の訪問を超えるセル訪問の重み。有限の非負数 |
| `-balance_threshold` | 1.15 | 実行途中で候補分割を作る不均衡の下限 |
| `-balance_min_improvement` | 0.05 | 移送に必要な最大 rank コストの改善率 |

初期調整は threshold を使わず候補を作るが、minimum improvement は適用する。
新分割が同じ場合や改善率が下限以下なら移送しない。粒子ゼロ、単一 rank、
一つの重い要素が支配して改善できないケースでも不要な移送を抑制する。

```bash
# 通常の MPI 環境 / 計算ノード: 既定の初期調整と途中の負荷分散
mpiexec -n 16 ./build/talus -n 24 -steps 40 -output runs/balanced
# 従来の等要素数分割による比較
mpiexec -n 16 ./build/talus -n 24 -steps 40 \
  -balance_initial false -balance_every 0 -output runs/unbalanced
```

## 分散アルゴリズムと保存量

1. 各 rank が局所要素の粒子コストを集計し、コストの prefix sum を作る。
2. `MPI_Exscan` で自 rank より前のコストを求め、全体コストの r/P に近い
   切断位置を各 rank から提案する。`MINLOC` で同値時も一定の候補を選ぶ。
   各 rank に少なくとも一要素を残す。
3. 候補に対する rank ごとの予測コストを reduction し、最大値の改善を確認する。
4. 移動する要素と、その全 face の三節点への charge load を一緒に `Alltoallv` で渡す。
   粒子の位置・速度・ID・weight・species を保持して、新しい owner へ渡す。
   静電拡張ではセル別出生カウンタ、粒子乱数状態、周期面の座標 shift も保持する。
5. 保存してある隣接要素の Morton index と新しい区間境界から、隣接 rank/local ID を
   再構築する。局所節点参照と場の `VecScatter` を更新し、既存の φ を gather する。

要素 ID、節点の global DOF、表面電荷の位置を変えず、補間・resampling は行わない。
全 mesh・全粒子を root に集める処理はない。通信の区間 metadata は O(P)。
累積の電極吸収電荷・吸収エネルギー・hit 数はイベントを処理した rank に残り、
診断では従来どおり global sum する。再分割の移送数と通常の粒子 drift 移送数は別記する。

**場の行列行・ベクトル成分の所有権は初期分割のまま固定する。** 要素の所有権と
分離し、PETSc の電荷加算と必要節点の gather で結ぶ。行列、Dirichlet 条件、
KSP、AMG hierarchy を再構築せず、再分割のためだけの Poisson solve も行わない。
元の所有 DOF の座標と境界タグを各 rank に保持するので、移送後の mesh から
Field を再作成する場合にも条件を失わない。

## 診断と検証

`load_balance.csv` に step、移送したか、前後のコスト/粒子不均衡、移送要素/粒子数、
確認と移送にかかった最大 rank 時間を出す。step 0 は初期状態を記録する。
`summary.txt` に初期・最終不均衡と移送の累積数を残す。
`advance_seconds` は kick/drift/deposit/solve/kick と途中の負荷分散を含み、
通常の物理診断と VTK/CSV snapshot I/O は含めない。
`initial_balance_seconds` は `setup_seconds` の内数、`balance_seconds` は
`advance_seconds` の内数であり、時間を足す際は二重計上しない。

検証 suite は非零電極電位の曲面誘電体 PIC を、再分割なしと途中三回の再分割で解く。
試験では重みを変えて両方向の移送を発生させ、既に帯電した面、粒子軌道、
全節点への電荷配置、電場、粒子 ID の一致を確認する。
threshold と minimum improvement による移送抑制、空粒子、単一 rank も対象にする。

KUDPC の再実行は、利用可能な partition を確認したうえで以下を使う。
別の出力 prefix を指定すれば元の測定を保持できる。

```bash
bash scripts/check_kudpc.sh gr20001c runs/lb_verify
bash scripts/benchmark_balance_kudpc.sh gr20001c 16 runs/lb_bench
```

## 2026-11-07 の測定

この節の既往測定は粒子数モデルによる。2026-11-09 の訪問数モデルの比較は
[性能記録](performance.md)を参照する。C1 8-rank では threshold=1.15/1.10/1.05 が
同じ一回の再分割を選んだため、既定の threshold=1.15 と min_improvement=0.05 を維持した。

SysC、Intel MPI、PETSc 3.22.4、Release build、各 rank 1 thread。
1/2/4 rank の全数値 suite は job 3685089/3685090/3685091、出力比較は 3685092 で成功。
要素数を割り切れない 5 rank の追加再分割試験も job 3685099 で成功した。
4 rank の三回の移送では、推定コスト不均衡がそれぞれ
1.923→1.0032、1.738→1.0022、1.646→1.0010 に低下した。

4 rank で再分割の直前・直後に出力した全要素の場、表面、粒子状態の最大差は 0。
20 step 後の再分割あり/なしの粒子状態の最大差は 8.89e-16 未満、電場は 4.45e-16 未満。
1/2/4 rank 間の比較でも電場の最大差は 2.03e-11 未満、粒子状態は 2.44e-12 未満。
安定 ID で全粒子を照合し、欠落・重複がないことも検査した。

外部 Gmsh 球形誘電体でも 5 rank・40 step を検証した。既定設定では不均衡が小さく
移送を抑制した (job 3685098)。`-balance_threshold 1 -balance_min_improvement 0` の
追加試験では初期と step 20 に計二回再分割し (job 3685101)、既存の 4 rank 結果と
残存 71,925 粒子の ID、吸収数、電荷、場が一致した。電場の最大差は 4.98e-13 未満、
粒子状態は 6.23e-14 未満。出力比較 job 3685102 の
[比較値](results/load_balance_sphere_comparison.json)と
[移送記録](results/load_balance_sphere_events.csv)を保存した。

性能例は 16 rank、82,944 tetra、15,625 nodes、初期 663,552 粒子、dt=0.002、30 step。
同じ seed・物理条件で、無効 / 初期のみ / 初期無効で5 stepごとの確認を比較した。
各ケースは別 allocation で一回測定した。job は 3685094/3685095/3685096、
ノードは順に xc0002/xc0008/xc0002。比較 job は 3685097。

| 方式 | 最終コスト 最大/平均 | 最終粒子数 最大/平均 | drift [s] | deposit+solve [s] | advance [s] | setup [s] |
|---|---:|---:|---:|---:|---:|---:|
| 無効 | 1.730 | 2.116 | 0.7142 | 1.4170 | 2.2469 | 0.2164 |
| 初期のみ | 1.049 | 1.286 | 0.4387 | 1.5862 | 2.1281 | 0.5804 |
| 実行途中 | 1.039 | 1.274 | 0.4877 | 1.5122 | 2.1533 | 0.2166 |

初期調整は 0.0511 s。実行途中のケースは step 5 で一回だけ移送し、
その時点のコスト不均衡は 1.680→1.0002、粒子不均衡は 2.025→1.206。
72,641 要素と 585,257 粒子を移送した。移送を伴う確認は 0.0529 s、
残り四回の確認を含む累積 `balance_seconds` は 0.0580 s。

全ケースで残存粒子 627,109、誘電体吸収 27,698、電極吸収 8,745 が一致した。
再分割なしと比べた最終電場の最大差は 2.79e-17 未満、粒子状態は 8.89e-16 未満。
全 step の電荷収支誤差は 3.06e-16 未満。
根拠データは [load_balance.json](results/load_balance.json)。

粒子負荷と drift 時間は改善した一方、固定した場の所有権との通信が増え得るため、
deposit+solve 時間は今回増えた。mesh+setup+advance の合計は順に
2.701/2.950/2.610 s で、初期調整ケースはこの短い測定では全体が遅い。
実行ノードが異なる単発測定から有意な高速化は主張しない。
長い計算・複数ノード・反復測定での償却と、実測コストの重み調整が次の評価対象。

最初の benchmark controller は一つの srun の bash 内で MPI program を続けて起動し、
二つ目の起動で exit 141 になった。controller をケースごとに独立した `tssrun` を使う
形へ修正し、上記三ケースを再実行した。失敗した起動の測定は表に含めていない。

測定に使ったソースは [load_balance_source_sha256.txt](results/load_balance_source_sha256.txt)
に記録する。追加前の MVP の図・ハッシュ・結果は上書きしていない。

記録の集計は計算ノードで以下を実行した。元のケースディレクトリを引数で指定できる。

```bash
python3 scripts/report_balance.py --benchmark runs/lb_measure16 \
  --uneven-verification runs/lb_verify5 \
  --sphere-comparison docs/results/load_balance_sphere_comparison.json
```

## 限界と次の段階

- 分割単位は四面体。一要素に集中する粒子を複数 rank で分担する機能はない。
  その場合は粒子処理の委譲や、粒子/mesh 所有権をさらに分離する方式が必要。
- 固定した場の行所有権の不均衡は解消しない。再分割によって電荷配置と場 gather の
  通信が増える場合がある。粒子不均衡だけで実行時間の改善を判定しない。
- Morton 区間の分割は面を挟む通信量の最小化を保証しない。graph partition、
  実測時間からの重み調整、rank ごとのメモリ上限は後続課題。
- 全 rank 間の count metadata と reduction は O(P)。移送は一時的な送受信バッファを
  使い、peak memory は定常保持量より増える。MPI int counts の上限は従来と同じ。
- 幾何学的な mesh refinement/coarsening は行わない。動的 AMR は別機能である。
