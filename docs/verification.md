# テスト

```bash
cd build
ctest -L fast --output-on-failure     # ふだんの変更
ctest --output-on-failure             # 全部（slow を含む）
```

出力は build の `checks/<試験名>/` に残る。同じ build でもう一度流すときは、前の `checks/` を別の名前に移す（計算は既存の結果に上書きしない）。

## 試験の一覧

| 名前 | 確かめること |
|---|---|
| `verification_serial`、`_mpi2`、`_mpi4` | 電位と電場の解析解、粒子の追跡と配列、負荷分散、プラズマ振動、AVX-512 と通常の処理の一致 |
| `node_solver_rank1`、`2`、`4`、`7` | 組込の Poisson の解法。行列の積、粗い格子、共有メモリの上の和、既知の解との差、反復の回数、薄い層、電極に触れない高伝導の物体 |
| `exchange_rank1`、`2`、`4`、`7` | rank の間の粒子の移送と、節点の値の足し合わせ・配布。1 つのノードの中と、ノードの間。ほかの rank を待つ間も、送りかけのメッセージが進むこと |
| `node_solver_nodes`、`verification_nodes`、`conduction_nodes` | 4 rank が 2 つのノードに分かれているときの、同じ検証 |
| `physics_analytic` | 当たるときのエネルギー、反射、放出、二次電子、流入 |
| `extensions_serial`、`_mpi4` | 流入、影、表面の平均、重み、磁場、周期、自由空間、再開 |
| `defects_mpi2_omp4` | 壁に引き戻される粒子、箱の隅に押し付けられる粒子、原点から離れた形、穴のある自由空間 |
| `floating_mpi4` | 浮遊導体の容量、周期、電荷の収支、再開 |
| `conduction_serial`、`_mpi4`、`_petsc_mpi2` | 誘電体の漏れ電流の解析解、孤立した高伝導の物体、電荷の収支、再開。最後のものは PETSc の解法で |
| `external_serial`、`_mpi4` | 外部の電場に対する真空、誘電体の層、電極、浮遊した導体球、漏れ電流、自由空間の解析解 |
| `leaky_ground`、`leaky_ground_python` | ケースの file から通した計算の、漏れ電流と釣り合う電位 |
| `hybrid_mpi2_omp4` | thread の数によらない結果、分散した格子の生成 |
| `io_mpi4`、`weights_mpi2_omp4`、`averages_*` | HDF5 と再開、粒子の分割と併合、時間平均 |
| `sheath_serial`、`_mpi4` | 外側のシースとの接合。流入の分布、面で戻る条件、面の電場、更新、再開（`TALUS_SHEATH_MODEL` を付けた build だけ） |
| `data_export` | 計算中に別のプログラムへ送った値と、同じ step の HDF5 の一致。別のプログラムが与えた電場・磁場が、ケースに書いた同じ場や、時刻の式と一致すること。大きな表をメッセージで送る計算が終わること。担当の分け直し、再開、設定の誤り、受け手の異常終了（`TALUS_COTOCOA` を付けた build だけ） |
| `command_line` | 本体の option がケースより優先されること、再開で変えられない値・つづりの誤り・効かない option で止まること、組込の解法に効かない設定の知らせ |
| `feature_matrix`、`feature_matrix_mpi` | 本体を、機能の組み合わせ 32 通り（どの 2 つの機能の組も 1 度は入る）で流し、再開・通常の処理（書き出しは 2 step ごと）・2 thread・2 か 4 rank（セルは 3 step ごとに移し、半分の組み合わせでは 2 つのノードに分ける。半分では、測った時間でセルを移す計算も流す）の結果（state と CSV のログ）が、止めない 1 rank の計算と一致すること |
| `case_*` | ケースの読み取り、単位、エラー |
| `builtin_*`、`python_geometry`、`python_terrain` | 格子の生成 |
| `python_package`、`python_sheath_reservoir` | Python の解析、流入の準備 |
| `numeric_guard_test`、`peak_rss_*`、`pcg_random_*` | NaN の検査、メモリの測定、乱数の既知の値 |
| `closed_loop_sheath`、`closed_loop_sphere`（slow） | 帯電の定常状態（[validation.md](validation.md#帯電の定常状態)） |

C++ の試験は `talus -verify` のように直接も流せる（`-verify_physics`、`-verify_extensions`、`-verify_floating` など。file を書く試験の出力先は `-verify_directory`）。

Python の試験には、NumPy、h5py、Matplotlib、Pillow、jsonschema、Gmsh、`sheath_model` と、ソルバーが書いた見本の出力が要る。
CMake に `-DPython3_EXECUTABLE=... -DTALUS_PYTHON_FIXTURES=...` で渡す。見本が無いときは、飛ばさずに失敗する。

環境変数 `TALUS_RANKS_PER_NODE=N` を付けると、1 つのノードの rank を N 個ずつに区切り、それぞれを別のノードとみなす。ノードの間の通信を、1 つのノードで試すためのもので、
計算に使うと遅くなる。

## 許容値の決め方

- 乱数の種は固定してある。落ちたときに種を変えて通すことはしない
- 解析解との比較は、分割を変えたときの次数と誤差の上限で判定する
- 統計の試験の許容値は、独立な標本を仮定した確率の上界（Hoeffding、Bernstein、Chernoff）から、偶然に落ちる確率がおよそ 1e-9 以下になるように決めた。
  根拠は各試験のコメントにある
- `closed_loop_*` の幅（0.25 と 0.30）は、短く粗い計算の揺らぎを含めた目安で、精度の保証ではない

## 変異テスト

試験が誤りを見つけられるかを、わざと壊したコードで確かめる。`tests/physics_mutants.py` に、符号の取り違えや項の抜けなど 235 か所を定義してある。

```bash
python3 -B tests/mutation_campaign.py --check              # 置き換える場所が今のコードに 1 つずつあるか（数秒）
python tests/mutation_campaign.py --work DIR               # 全部。build と試験を繰り返す
python tests/mutation_campaign.py --work DIR --only M04 N16
python tests/mutation_campaign.py --work DIR --sheath-model /path/to/sheath-model   # S01〜S13 も試す
```

- コードの写しに 1 つずつ変異を入れ、build して試験を流す。どの試験も落ちなければ、その誤りは見逃される
- build の失敗や時間切れは、見つけたことに数えない
- コードを変えて `--check` が落ちたら、`physics_mutants.py` の置き換えを今のコードに合わせる。新しい物理の処理には、変異も足す
- AVX-512 の無い計算機では、`V01`〜`V07` と `V09` は見つけられない

## KUDPC での全検証

`scripts/check_all_kudpc.sh` は、1 つの割り当ての中で、指定した commit を取り出して build し、全部の試験を並べて流す。32 コアで約 10 分かかる。

```bash
export TALUS_PYTHON=/path/to/venv/bin/python TALUS_FIXTURES=/path/to/fixtures
export PETSC_DIR=/path/to/optimized-petsc                  # 省略すると module の PETSc
export TALUS_SHEATH_MODEL=/path/to/sheath-model             # 省略すると外側のシースの試験を飛ばす
export TALUS_COTOCOA=/path/to/cotocoa                       # 省略すると data_export を飛ばす
sbatch -p gr10451a -t 0:40:00 --rsc p=32:t=1:c=1 -o check.log \
  scripts/check_all_kudpc.sh "$PWD" /shared/check HEAD     # 続けて ctest の引数を渡せる
```

commit を渡すので、作業中の編集は混ざらない。変異テストは `tests/mutation_campaign.py --kudpc --jobs 8 --work DIR` で、計算ノードに投入しながら進める。
