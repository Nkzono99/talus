# 性能・大規模実行

## PETSc とコンパイラ

通常の時間発展は直前の解を初期値にする。通常のPoissonは
`-ksp_initial_guess_nonzero true` が既定で、`-ksp_rtol 1e-11` は従来どおり。
`false` を明示すればゼロ初期値に戻せる。FEM–BEMでは既存のprefixに従い
`-exterior_ksp_initial_guess_nonzero` を使い、既存のrtol=1e-10を保つ。
組込み検証は従来のsolver既定を維持し、時間発展のbefore/after比較を別に行う。
warm startは解く方程式・収束判定を変えないが、停止反復や丸め差は変わる。

通常のPoisson用に `-options_file cases/production.opts` を用意した。
rtol=1e-8は**暫定**の本番向け選択である。既往の56B slab測定では
rtol=1e-6の同一RHS解に対する電位L2相対差が約1.2e-6で、電荷収支も保たれたため、
その値より2桁厳しくした。長時間の捕捉・対象形状で収束確認を行う。
今回のdielectric・40stepでは、rtol=1e-11のwarm startに対する電位L2相対差は
7.40e-10、最大絶対差は1.25e-11だった。ID/RNG/イベント数は一致した。
GAMGの粗視化も指定する（`-pc_gamg_threshold 0.02`、`-pc_gamg_aggressive_coarsening 2`）。
本番の空洞（79万セル、gr10451aの32 rank、再開後30 step、各1回）の比較:

| 設定 | 平均反復 | Poisson ms/step |
|---|---:|---:|
| PETScの既定 | 16.9 | 18.8 |
| aggressive 2 のみ | 19.2 | 19.2 |
| threshold 0.02 | 7.7 | 14.2 |
| threshold 0.02 + aggressive 2 | 8.0 | 12.8 |
| threshold 0.05 + aggressive 2 | 6.0 | 12.3 |
| threshold 0.02 + aggressive 2 + Fischer初期推定 | 8.1 | 12.4 |

同じ設定でも別のjobでは11.5〜13.4 msと揺れるので、下の3つの差は区別できない。0.05は反復が最も少ないが、
粗い格子の行列が重くrank間の偏りも大きいため、0.02にした。前処理の組み立ては起動時の1回だけ（0.16秒）。
過去の解を使う初期推定は、反復を減らさず、checkpointから再開したときにビット単位で続かなくなるので使わない。

FEM–BEMへはこの通常Poisson用options fileを直接適用せず、
`-exterior_ksp_rtol` で別途精度を検査する。

起動時にdebug版PETScを検出すると性能上の注意を表示する。
アプリケーションだけをReleaseにしても、PETSc内のdebug検査は残る。
PETScのヘッダーと実行時ライブラリは同じビルドにそろえる。

KUDPCでの非debug PETSc 3.22.4の作成例（既存prefixへの上書きは拒否する）:

```bash
# login側で source scripts/kudpc_env.sh; module list; spartition; qgroup を確認。
# パスは自分の共有scratchへ変更する。ビルドも計算ノードで行う。
tssrun -p gr20001c -t 1:00:00 --rsc p=1:t=8:c=8 -sopt srun --mpi=pmi2 \
  bash scripts/build_petsc_kudpc.sh /shared/scratch/petsc-build /shared/scratch/petsc-opt 8
```

スクリプトはsite tarballを使い、`--with-debugging=0`、Intel MPIの
`mpiicx/mpiicpx`、OpenBLAS、`-O3 -fp-model=precise`を指定する。
configureの1-rank MPI probeには `I_MPI_HYDRA_BOOTSTRAP=fork` を使う。
`PETSC_TARBALL`で同版tarballの場所を変更できる。

custom PETScは以下のいずれかで選択する。切り替え時は新しいbuild directoryを使う。

```bash
# 計算ノード。install済みprefix
cmake -S . -B build-opt -DCMAKE_CXX_COMPILER=mpiicpx -DCMAKE_BUILD_TYPE=Release \
  -DPETSC_DIR=/shared/scratch/petsc-opt -DPETSC_ARCH=
# source tree内のarchitecture
cmake -S . -B build-arch -DPETSC_DIR=/shared/scratch/petsc-3.22.4 -DPETSC_ARCH=arch-opt
# pkg-config directoryの明示、または通常のPKG_CONFIG_PATH
cmake -S . -B build-pc -DPETSC_PKGCONFIG_DIR=/shared/scratch/petsc-opt/lib/pkgconfig
cmake --build build-opt -j8
export LD_LIBRARY_PATH=/shared/scratch/petsc-opt/lib:${LD_LIBRARY_PATH:-}
# launcherで実行する前に ldd build-opt/talus でlibpetscを確認。
```

`PETSC_DIR/PETSC_ARCH`は環境変数も受け付ける。指定したcustom directoryに
PETSc.pcがなければconfigureで停止し、黙ってsite版へ戻さない。
CMakeのimported includeを通常の`-I`として扱い、site moduleのCPATHより
customヘッダーを優先する。siteヘッダーと非debugライブラリの混在は
`undefined reference to petscstack`などの原因になる。

`-DTALUS_XHOST=ON`はIntelの`-xHost`を追加する。既定OFF。
実行先と同じCPUの計算ノードでビルドする。異なるCPUへの可搬性を保つ場合はOFFにする。
今回の56B・20step測定ではprecise版に対し、1rankでadvanceを6.0%、16rankで3.2%短縮した。
単発測定であり、実行条件で変わる。
`-fp-model=precise`はON/OFFのどちらでも維持する。LTOは追加していない。

## 粒子メモリと移送

確認環境の `sizeof(Particle)` は112 bytes。電荷と質量は粒子に持たず、種から引く。
飛翔の途中にだけ要る電場は、rank 移送と表面イベントに載せる `Flight` が別に持つ。
ホップ・滑り・連続衝突検出に必要な80-byte記録は、反射した粒子にだけ一時確保する。
通常粒子は4-byteのローカル参照だけを持つ。
記録のslotはstep内で再利用し、drift終了時に解放する。rank移送時は粒子IDとともに
必要な壁記録だけを別送する。checkpointは従来どおり完了stepの状態を保存する。
初回driftは粒子配列をその場で更新し、完了粒子を安定に詰める。
1threadでは、飛翔・詰め直し・移送先への振り分けを粒子ごとに1回の走査で済ませ、割り付けは次の走査で行う。
割り付けまで1回の走査にまとめる試作は、32 rankの2つの空洞で1 stepが5〜10%遅くなったため採用しない。
複数threadでは入力区間ごとのprefixで再利用bufferへ並列に詰める。後者は最大約112×Nparticles bytesの
追加領域を使う。どちらも同一セル内の電荷加算順を保つ。

mesh scatter、分散mesh構築、粒子移送、restart、再分割、表面台帳、BEM幾何は
recordのMPI派生型を使う。count/displacementの単位はbytesからrecordsへ変わった。
2 GiBを超えるpayloadでも、record数がint範囲内なら送受信できる。
単一rankのrestartは自己送信をせず、bucketをそのまま引き取る。
読込み配列は変換後に解放し、送信bucketは事前に必要数を確保する。

新しい構造上の上限と実測範囲を区別する。

| 対象 | 上限・残る制約 |
|---|---|
| MPI collectiveのrank内送信/受信records合計 | INT_MAX = 2,147,483,647 records。2 GiBのbyte上限は撤去 |
| Gmsh mesh | cell indexはint、node indexは使用PETScのPetscInt。32-bit版ではそれぞれINT_MAX。rootのO(Nmesh)メモリは必要 |
| Particle payload | 112-byte粒子ならMPIのrecord数上限は約240 GB相当。ただしRAMと一時bufferが先に制約する |
| 単一rankのrestart | MPIのbyte/count制限を通らない。HDF5 extent、size_t、実メモリが制約する |
| 一時壁記録 | ローカルslot参照はint。大量反射時にはこのindex幅と追加RAMも制約する |
| 出生ID | セルごとの32-bit出生counter（2^32個）、既存の枯渇診断を維持 |
| 実行済み大規模検査 | 4,948,272 tets、17,418,240粒子の単一rank restart、16,000,001粒子の2-rank移送 |

HDF5のdatasetは従来からhsize_tのhyperslabを使い、MPI byte countへ変換しない。
大きなcheckpointは書込みだけでなく再読込みも確認する。
上表の理論上限までのメモリ確保や実行を保証するものではない。

`summary.txt`のRSSはLinuxの `/proc/self/status` のVmHWMから取得する。
`max_rank_peak_rss_bytes`はrank別ピークの最大、`sum_rank_peak_rss_bytes`は各rankの
ピークの和であり、同一瞬間のジョブ全体RSSとは区別する。
`particle_record_bytes`、`wall_record_bytes`、`max_rank_wall_record_capacity`も記録する。

## セル順の並べ替え

`-particle_sort_every N` はN stepごとに粒子をセル順へ安定に並べ替える。
既定0で無効、負の値は起動時に拒否する。同じセル内の現在の粒子順序を維持し、
一時的にO(Nparticles)のParticle配列を使う。再開時も必要な間隔をCLIで指定する。
16rankの56B・300stepで10/20step間隔を無効時と比較して採否を判断した。
前後2本の無効runの平均に対し、10step間隔は全advanceを11.3%、
後半200–299stepのdriftを17.2%短縮したため採用した。
20step間隔はそれぞれ4.2%/6.6%で、このケースでは10step間隔の方が速かった。
周期の選択はケースに依存するため、既定では有効にしない。

`summary.txt` の `particle_sort_seconds` は並べ替え時間とそのrank間同期の計測値で、
`drift_seconds` / `advance_seconds` にも含まれる内数である。
後続stepの粒子移送・総和順序による丸め差はありうる。今回の駆動ケースでは
ID/RNG/所有セル/位置が一致し、電位の最大絶対差は3.47e-18だった。
時間・メモリの実測表は下記のreferenceを参照。

## 二次放出の出生順序

SEEを有効にした計算では、次の表面イベントまでのrank移送を完了してから、
parent ID順にイベントを処理する。反射・二次粒子の次のイベントは次の世代として扱う。
これにより同一セルの出生counterと新生粒子のPCG streamが到着順に依存しなくなる。
IDは既存の `(cell_id << 32) | birth_counter` のままで、hash衝突を導入しない。
光・熱放出と流入は従来どおりセル・面・stepの順に生成する。

過去のSEE計算とは出生IDとそれに結びつく確率過程の署名が変わりうる。
旧checkpointの既存ID/RNG状態はそのまま読めるが、以後の新しい出生順序はこの規則になる。
solverやMPI総和の丸め差から衝突そのものが変わる場合まで同じ乱数履歴を保証するものではない。
SEEを使わない計算にこのイベント同期は追加しない。

## 段階ごとの時間

`summary.txt` に、1 step を飛翔・移送・割り付け・Poisson・kick などに分けた時間（rank の平均と最大）を出す。
`-phase_every N` を付けると、N step ごとの同じ内訳を `phases.csv` に書く。各段階は重ならない。
`solve_seconds` は電荷の割り付けと rank の待ちも含むので、KSP の時間は `poisson` を見る。
ノードを共有する計算機では同じ版でも数割揺れる。版を比べるときは同じ job の中で交互に走らせ、最も速い区間どうしを比べる。
時間だけを測るなら `-output_format none` で状態の書き出しを省ける。

2026-12-23 の高速化の前後（89ded89 と c1e120f）。本番の空洞の state（粒子1090万）から gr10451a の32 rank・1ノードで再開し、
60 step のうち最も速い20 step、ms/step、rank の平均。同じ job で2回ずつ測り、内訳は速いほうの回。

| 段階 | U1（12万セル）前 | 後 | Fine（79万セル）前 | 後 |
|---|---:|---:|---:|---:|
| 飛翔（trace） | 25.0 | 21.7 | 46.9 | 43.4 |
| 振り分けと交換（route、exchange） | 23.2 | 8.3 | 23.5 | 8.8 |
| 並べ替えと索引（sort、index） | 8.9 | 1.5 | 9.6 | 1.6 |
| 割り付け（accumulate、assemble） | 24.7 | 7.0 | 30.7 | 9.8 |
| Poisson | 3.1 | 2.3 | 18.4 | 11.4 |
| kick | 7.5 | 5.8 | 8.3 | 6.4 |
| そのほか | 5.1 | 4.1 | 9.4 | 8.4 |
| 合計（2回） | 97.4、98.8 | 50.8、51.8 | 146.7、156.3 | 89.6、91.2 |

「後」は `cases/production.opts` の GAMG の設定を含む。設定を既定のままにすると U1 54.6、Fine 96.7。

## AVX-512 の粒子カーネル

AVX-512（F、DQ、VL）のある CPU では、飛翔・割り付け・最後の半 kick を粒子 8 個ずつ処理する（`src/particle_kernels.cpp`）。
CPU は実行時に調べるので、実行ファイルは 1 つでよい。使ったほうは `run_config.txt` の `particle_kernels`（`avx512` か `scalar`）に出る。
`-particle_simd false` で止められる。

- 演算とその順序は scalar 版と同じで、積和（FMA）は使わない。1 rank の結果はビット単位で一致する。`-verify` が両方を走らせて比べる。
- 壁、周期面、rank 境界、面の許容幅に入った粒子は、その場の状態で scalar の `trace_to_event` に渡す。検査と許容は 1 か所のまま。
- 割り付けは 1 thread で、時間平均の moment を取らない step だけ。割り付けと半 kick は種が 8 以下、半 kick は磁場のないときだけ。ほかは scalar 版が動く。
- コンパイラの自動ベクトル化はこのファイルでは止める。icpx 2023.2 は行の読み込みを gather に変え、半 kick が scalar 版より遅くなった。

2026-12-24 の前後（b549dfa と 5958898、icpx 2023.2）。上の表と同じ state・32 rank・1ノード・測り方で、同じ job で2回ずつ。
内訳は速いほうの回、ms/step、rank の平均。

| 段階 | U1（12万セル）前 | 後 | Fine（79万セル）前 | 後 |
|---|---:|---:|---:|---:|
| 飛翔（trace） | 21.6 | 17.4 | 42.3 | 25.3 |
| 振り分けと交換（route、exchange） | 7.7 | 6.5 | 8.7 | 6.3 |
| 割り付け（accumulate、assemble） | 6.9 | 5.1 | 9.4 | 7.5 |
| kick | 5.4 | 4.7 | 6.1 | 5.2 |
| そのほか | 7.9 | 7.8 | 20.8 | 21.1 |
| 合計（2回） | 49.5、52.0 | 41.5、41.9 | 87.3、89.1 | 65.4、65.8 |

1 コアの 1 粒子あたりの時間は `particle_benchmark`（`cmake --build build --target particle_benchmark`）で測る。Xeon Gold 6346 では
飛翔が 91 → 48 ns（1 step に 2.2 セル、セルあたり 14 粒子）、67 → 37 ns（1.6 セル、120 粒子）だった。

## rank 境界のセルの写し

`-halo_layers N`（既定 4）は、担当区間の外側 N 層のセルの形と隣接関係を各 rank に写しておく。
境界を出た粒子は写しの中を飛び続け、止まったセルの担当へ 1 度だけ送られる。面に当たる区間は担当の rank がやり直すので、
軌道と表面の台帳は分割に依らない。0 で境界ごとに送る。

## 計測の再現

Task Bの26A/56B測定は、同じCLI・step数・rank/thread数でbaseline、post-A1、post-A2、
最終実装を比較し、siteとoptimized PETScを区別する。
診断CSVのdrift/solve時間とsummaryのadvance時間を使い、MPI rank別phase最大値を
足した値を厳密なwall timeとは呼ばない。初期窓と全step平均も区別する。
site PETScの56Bでは、saved post-A2から最終実装へのadvance時間は
1rankで1747.60→804.19 ns/particle-step、16rankで153.49→82.96となった。
この値は複数の変更を合わせた比較であり、個々の最適化の寄与を分離したものではない。
試験コマンド、job ID、全実測値、丸め差は
[性能検証reference](results/performance_validation.json)とTask BのREPORT.mdに記録した。

## 2026-11-09 P1 粒子カーネル

SysB gr20001b、optimized PETSc 3.22.4、base300748c、各20 warm-up後の201 step。最終採用版と同一allocationのbaseを比較。

| ケース | base ms/step | 採用版 ms/step | 短縮率 | ns/particle-step (base → 採用版) |
|---|---:|---:|---:|---:|
| C1 8×1 | 105.601 | 84.044 | 20.41% | 119.635 → 95.250 |
| C1 16×1 | 58.660 | 45.137 | 23.05% | 66.456 → 51.155 |
| 56B 16×1 | 645.212 | 554.734 | 14.02% | 65.723 → 56.507 |

訪問数を使う負荷モデル、affine endpointと安全slow path、面ごとの並列出生と同分布の新flux sampler、280B walk cacheを採用した。
`-balance_walk_weight 1` が既定で、有限・非負を起動時に検証する。0で旧粒子数モデル。threshold=1.15とmin_improvement=.05は維持する。
samplerの乱数消費列は旧版と変わる。KS各100万標本×8条件は最大D=.001815<.0035、出生時刻・速度momentも合格。
面のstream keyとID/台帳の確定順はthread数・workerの訪問順に依存しない。分布と再開時の注意は[乱数の説明](random_numbers.md)を参照。

逐次試作の差分（正は短縮率、8-rankは項目ごとのpair、16-rankは同一allocation）。

| 項目 | C1 8×1 ms/step (短縮率) | C1 16×1 | 56B 16×1 |
|---|---:|---:|---:|
| load | 105.388 → 98.844 (+6.21%) | 57.168 → 57.075 (+0.16%) | 622.221 → 620.809 (+0.23%) |
| walk | 105.017 → 100.447 (+4.35%) | 57.075 → 54.984 (+3.66%) | 620.809 → 636.206 (-2.48%) |
| sources | 100.447 → 92.455 (+7.96%) | 54.984 → 49.355 (+10.24%) | 636.206 → 580.769 (+8.71%) |
| diagnostics | 85.452 → 84.654 (+0.93%) | 49.355 → 48.533 (+1.67%) | 580.769 → 572.736 (+1.38%) |
| hot | 84.654 → 82.002 (+3.13%) | 48.533 → 48.529 (+0.01%) | 572.736 → 530.416 (+7.39%) |

P1のdiagnostics/deposit moments試作は全ケース2%未満のため撤去した。P1採用時点のkickループとdeposit本体はbaseと同じ。
56B walk の独立repeatは 645.399 → 661.263 ms/step（-2.46%）。
初回56B walkの全stepは2.48%増えた一方、traceは9.995→9.709 ns/particle-step。ケースごとの数値を区別し、共通の改善率とはしない。
C1 walk traceは8rankで35.453→30.512、16rankで14.519→13.024 ns/particle-step。hot cache追加のtraceは各28.737→25.662、12.868→12.238、56B10.397→9.065。
hot追加前後のdeposit全phase合計は各26.409→26.515、15.929→16.111、13.609→13.630 ns/particle-step。

walk cacheはx0/grad/material/boundary/neighbor/shiftを280Bで保持し、既存の448B CellをAPI互換のため併存させる。Cell自体の省メモリ化ではない。
生成/restart/retag/rebalanceで更新される。外部コードでmesh.cellsを直接編集した場合は `refresh_local_nodes()`（node変更を含まなければ `refresh_walk_cells()`）を呼ぶ。
非source段階の診断差は最大2.56e-13（floor=1相対）、fast 20/20 PASS。詳細・raw・棄却prototypeはP1成果物 `.p1-profile/REPORT.md`、`runs/`、`stage-metrics.json`。

## P2 の局所加算・粒子走査

P1 element loadは、`local_phi` と同じowned/ghost幾何節点へ集計し、
既存のgather graphを逆向きに一度使ってglobal loadへ`ADD_VALUES`で加える。
粒子depositのcellごとの`VecSetValues`/stashは使わない。surface sheetも同じ経路を通り、
floating導体の縮約とDirichlet liftはこのglobal loadから従来どおり構築する。
節点ごとのcell incidenceをmesh refresh時に作り、加算するcell順を固定する。
meshの節点・cellを変えた後に `Field::refresh_mesh()` を呼ばずにdepositすると、古いincidenceを使わずに停止する。
E1のrawモーメントとconsistent-flux用`plasma_load`は同じ粒子passで集計する。

cell indexは入力配列の連続区間ごとのhistogramと、区間順のprefixで構築する。
thread数が変わってもcell内の粒子順を変えず、atomicによる浮動小数点加算は行わない。
indexの一時領域は概ね`8 × (Nparticles + (Nthreads + 1) × Ncells)` bytesで、
thread数と無関係だった旧indexよりhistogram分のメモリが増える。
節点incidenceは約`32 × Ncells + 8 × (Nlocal_nodes + 1)` bytes、local loadも8 bytes/nodeを使う。
sourceの出生先はprefixで確保し、1つのcellの全faceを同じworkerが確定する。
粒子ID/RNG・face内の台帳順は固定し、globalなsource台帳だけは小さい出生記録列を
従来のcell/face/birth順で加算する。全既存粒子の追加走査はしない。
通常粒子のrouting/compactionも安定prefixを使う。反射のhop/slideやSEEの
物理イベントは共有台帳・出生順を守るため、疎なイベント列として順番に処理する。
MPI送信bufferのpackingと壁metadataの処理には移送粒子の部分列に対する逐次処理が残る。
単一rankのPETSc求解もOpenMP化しておらず、step全体がSTREAMの帯域に達するとは仮定しない。

初段half kickを最初のwalkに融合し、最終kickで電荷と運動エネルギーも集計する。
新生粒子には出生時刻に応じたkickが済んでいるため、初段融合の対象は既存粒子のprefixだけ。
診断値は`finish_step`の返り値で渡し、checkpoint/repartition後に古いcacheを読まない。
最終診断の局所総和は固定2048粒子blockで行い、thread数で加算木を変えない。
MPIの総和・節点のrankごとの部分和には従来同様の丸め差があり、rank数間のbit一致は主張しない。
同一rank配置のthread数変更ではcell内順序・粒子/RNG・rawモーメントを厳密比較する。
source台帳をfaceごとの部分和に括る試作は電荷欠損の丸め差を増やしたため採用しない。

通常stepで既存粒子全体を読む論理的なpassは **9 → 6**。
旧版は初段kick、walk、compaction、indexの2走査、deposit、最終kick、電荷診断、
運動エネルギー診断。採用版では初段kickと診断2走査が他のpassへ入る。
terminal配列の走査、出生/移送/壁イベントだけの部分走査、vector初期化・再確保時のcopyはこの数に含めない。
新しい状態を初めて診断するstep 0、任意のweight/reservoir処理・再分割・並べ替えは別扱い。
並べ替えを有効にしたstepにはstable indexの2走査と粒子copyの1走査が加わる。

SysB gr20001b、optimized PETSc 3.22.4、開始版144c954、20 warm-up後の201 stepで測定した。
C1はcheckpoint30000から、56Bはn56/ppc10で開始する。各比較は同じallocation内で行い、
各stepの最遅rankの時間を集計する。checkpoint出力を除き、sortを行ったstepのsort費用は含む。
別jobのP0/P1の絶対時間から改善率を計算しない。

| ケース | 開始版 ms/step | P2採用版・sort=0 | 短縮率 |
|---|---:|---:|---:|
| C1 8×1 | 74.298 | 62.520 | 15.85% |
| C1 16×1 | 52.041 | 39.648 | 23.81% |
| 56B 16×1 | 583.469 | 496.839 | 14.85% |
| 56B 1×16 | 2096.489 | 1599.203 | 23.72% |

項目ごとの追加前後の短縮率は以下。各行はそれぞれのpaired測定であり、
別allocationの行をつなげて総合改善率とはしない。

| 追加項目 | C1 8×1 | C1 16×1 | 56B 16×1 | 56B 1×16 |
|---|---:|---:|---:|---:|
| 局所節点load＋reverse ADD | 4.87% | 9.27% | 2.80% | 2.00% |
| parallel index＋最終kick診断 | 5.73% | 4.96% | 5.43% | 19.12% |
| 初段half kick融合 | -1.40% | 2.64% | 3.05% | 2.47% |
| routing/source並列化・台帳修正版 | 0.68% | 3.59% | 2.08% | 5.95% |

各kernel項目は少なくとも1ケースで2%以上を満たしたため採用した。
初段kickのC1 8×1の悪化や、routing/sourceのlayout依存性も含む結果である。

P2採用版の並べ替え周期比較（ms/step）。

| ケース | 0 | 10 | 50 |
|---|---:|---:|---:|
| C1 8×1 | 62.520 | 62.341 | 61.710 |
| C1 16×1 | 39.648 | 40.682 | 39.781 |
| 56B 16×1 | 496.839 | 424.880 | 478.742 |
| 56B 1×16 | 1599.203 | 1137.335 | 1408.634 |

一般既定は **0を維持**する。C1は10/50のいずれも2%の採用基準に届かず、
16×1の10は2.61%遅かった。56Bでは明示的な `-particle_sort_every 10` を推奨する。
sort=0に対して16×1で14.48%、1×16で28.88%短縮した。
今回のC1/56Bでは16 physical coresを使う場合は **MPI 16×OpenMP 1** を優先する。
layout間の絶対値には別allocationの違いが含まれ、上表のpaired改善率とは区別する。

4×4でも台帳修正版を同一allocationで比較し、routing/source追加前871.301→追加後830.495 ms
（4.68%短縮）だった。過去の別nodeの試作値1333.727 msと直接比べない。

採用版sort=0の同一allocationで1×1は5256.186 ms、1×16は1599.203 ms、speedupは3.287。
`T16/T1 = f + (1-f)/16` を当てはめた有効な `f` は25.79%、無限threadへの外挿は3.88倍。
これは帯域・同期も含むfitであり、逐次コードの割合を直接測った値ではない。
1×1のKSPは458.117 ms（8.72%）なので、KSPだけを逐次として残りが理想並列化する
楽観的な16threadモデルは6.93倍になる。

同じnode/割当てのSTREAM-like triadは1threadで15.401、16threadで70.112 GB/s
（768 MiB、24 logical B/element、最初の4回を除く20回の中央値）。帯域比は4.552。
KSP時間を固定し、残りがこの帯域比で伸びる仮定では3.476倍となり、観測した3.287倍と近い。
粒子walkや疎行列がtriadと同じ帯域で動くこと、DRAM帯域を使い切ったことを示す測定ではない。
3pass削除を「1回read/write＋2回read、152 bytesの全record」とする608 B/particleの
静的モデルでは約85.1 ms/step相当であり、実測の総短縮497.3 msとは区別する。

1×16・sort=0ではwalkが594.924 ms、KSPが461.473 msで、合計66.1%を占める。
sort=10ではwalkが153.147 msへ減り、KSPの割合が40.5%になる。
sort自身は平均41.688 ms/step。sort直後のinjectionでvectorを再確保する費用も実測時間に含む。
測定したpeak RSSは1×16の開始版4.581 GB→採用版6.345 GB、16×1では最大rankの
0.927 GB→0.924 GB（初期化・出力も含むprocess全体の高水位）だった。

fast 23/23、slow 2/2を通過し、rank変更・restartの7組のstate比較も
atol=rtol=1e-10で通過した。ID/RNG・出生counter・物理イベントは厳密一致し、
比較した電場の最大絶対差は4.07e-13だった。
大規模56Bの開始版とのCSV比較では、chargeのblock総和化による電荷欠損列の丸め差が
16×1で3.22e-11、1×16で3.21e-10残る。全列がfloor1相対1e-11以内とは主張しない。
台帳修正版のrouting/source追加前後は1×16で時間・反復数・solver残差以外の診断列が一致した。
追加P201–P210を含むmutation campaignは83/83を検出した（通常81、positive control 2）。
初回に生存したN13はfloating電荷検査のcollection/emission相殺で見逃していたため、
各転送直後を独立に検査し、全campaignを再実行した。未変異の11 suiteと復元後のphysics検査も通過した。
数値・phase・RSS・job IDは[測定reference](results/p2_performance_validation.json)、
手順と採否は `.p2-profile/REPORT.md`、raw dataは `.p2-profile/runs/` に保存した。
