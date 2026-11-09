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
# launcherで実行する前に ldd build-opt/plasmasim でlibpetscを確認。
```

`PETSC_DIR/PETSC_ARCH`は環境変数も受け付ける。指定したcustom directoryに
PETSc.pcがなければconfigureで停止し、黙ってsite版へ戻さない。
CMakeのimported includeを通常の`-I`として扱い、site moduleのCPATHより
customヘッダーを優先する。siteヘッダーと非debugライブラリの混在は
`undefined reference to petscstack`などの原因になる。

`-DPLASMASIM_XHOST=ON`はIntelの`-xHost`を追加する。既定OFF。
実行先と同じCPUの計算ノードでビルドする。異なるCPUへの可搬性を保つ場合はOFFにする。
今回の56B・20step測定ではprecise版に対し、1rankでadvanceを6.0%、16rankで3.2%短縮した。
単発測定であり、実行条件で変わる。
`-fp-model=precise`はON/OFFのどちらでも維持する。LTOは追加していない。

## 粒子メモリと移送

確認環境の `sizeof(Particle)` は152 bytes（A1の232 bytesから80 bytes減）。
ホップ・滑り・連続衝突検出に必要な80-byte記録は、反射した粒子にだけ一時確保する。
通常粒子には4-byteのローカル参照を以前のpaddingに収める。
記録のslotはstep内で再利用し、drift終了時に解放する。rank移送時は粒子IDとともに
必要な壁記録だけを別送する。checkpointは従来どおり完了stepの状態を保存する。
初回driftは粒子配列をその場で更新し、完了粒子を安定に詰める。
同一セル内の電荷加算順を保ち、全粒子を入れる二枚目の常駐配列を避ける。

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
| Particle payload | 152-byte粒子ならMPIのrecord数上限は約326 GB相当。ただしRAMと一時bufferが先に制約する |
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

diagnosticsのdeposit momentsは全ケース2%未満のため撤去した。最終版のkickループとdeposit本体はbaseと同じ。
56B walk の独立repeatは 645.399 → 661.263 ms/step（-2.46%）。
初回56B walkの全stepは2.48%増えた一方、traceは9.995→9.709 ns/particle-step。ケースごとの数値を区別し、共通の改善率とはしない。
C1 walk traceは8rankで35.453→30.512、16rankで14.519→13.024 ns/particle-step。hot cache追加のtraceは各28.737→25.662、12.868→12.238、56B10.397→9.065。
hot追加前後のdeposit全phase合計は各26.409→26.515、15.929→16.111、13.609→13.630 ns/particle-step。

walk cacheはx0/grad/material/boundary/neighbor/shiftを280Bで保持し、既存の448B CellをAPI互換のため併存させる。Cell自体の省メモリ化ではない。
生成/restart/retag/rebalanceで更新される。外部コードでmesh.cellsを直接編集した場合は `refresh_local_nodes()`（node変更を含まなければ `refresh_walk_cells()`）を呼ぶ。
非source段階の診断差は最大2.56e-13（floor=1相対）、fast 20/20 PASS。詳細・raw・棄却prototypeはP1成果物 `.p1-profile/REPORT.md`、`runs/`、`stage-metrics.json`。
