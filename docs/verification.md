# 物理を守る検証 suite

通常の変更では `ctest -L fast --output-on-failure` を実行する。
閉ループ帯電の縮小ベンチマークは `ctest -L slow --output-on-failure` で必要時に実行する。
ラベルを指定しない `ctest` は両方を実行する。各試験はbuild配下の `checks/<試験名>` を使い、
別MPI配置の出力を上書きしない。大規模RSS/通信性能測定は通常suiteへ追加していない。
同じbuildで再実行する場合は、前回の `checks/` を別名へ移してから実行する。
HDF5の上書き拒否を保ったまま、新しいfixtureとlogを生成できる。

## fast

| CTest / CLI | 守るもの |
|---|---|
| `verification_serial`, `verification_mpi2`, `verification_mpi4` / `-verify` | 線形/製造解、誘電体、粒子追跡、再分割、冷たいプラズマ振動の空間収束と全エネルギー |
| `physics_analytic` / `-verify_physics` | 衝突時刻補正と質量、反射後の位置/速度、Lambert則と反射channel、SEE曲線、出生時刻・面内位置、光cosine・放出温度、reservoir倍率の適用順序・種別温度、KSP初期値方針 |
| `extensions_serial`, `extensions_mpi4` / `-verify_extensions` | 上記analyticに加え、A1の捕捉hop/slide、A2の等重み/consistent flux/面電荷/台帳/平均、F1の遮蔽、F4の重み制御、F5のreservoir、磁場、周期/open境界、checkpoint |
| `floating_mpi4` / `-verify_floating` | 導体の縮約DOF、球の容量、複数物体、周期Gauss則、吸収/放出による物体電荷、再分割/再開 |
| `hybrid_mpi2_omp4` / `-verify_hybrid` | MPI/OpenMPの再現性、SEE出生順序、分散mesh、matrix-free BEM、ghost/周期節点のreverse scatter、安定cell index・routing・kick融合・診断総和 |
| `io_mpi4` / `-verify_io` | 並列HDF5、再開、粒子/RNG/面台帳の保持 |
| `weights_mpi2_omp4` / `-verify_weights` | セルごとの分割/併合の電荷・中心・運動量・対角二次モーメント、未完了kick、選択セル/実行間隔、100cycle分布、再開 |
| `averages_serial`, `averages_mpi4` / `-verify_averages` | EMA定数/step解析解、W、Kdt、面流束の面積・時間・符号、rawモーメント、1rankのbit一致再開、再分割、override |
| `averages_python` | 上記の現build製fixtureでrank比較、再分割の全配列完全一致、粒子からの独立モーメント再計算、Python slice/surface、CLI PNG、XDMF、旧/未標本checkpoint |
| `numeric_guard_test` | fast-mathでもNaN/Infを有限と判定しないこと |
| `peak_rss_test`, `peak_rss_o2_test` | O2/O3でRSSのhigh-water値を取得できること |
| `pcg_random_test`, `pcg_random_portable_test` | 固定乱数系列とnative/portable 128-bit経路 |
| `python_package` | V1の25 unittest。解析的P1補間/単位/ID比較、実solver出力、CLI/PNG/GIF。skipがあれば不合格 |
| `python_geometry`, `python_terrain`, `python_sheath_reservoir` | 形状/材料/周期面、reservoir準備の単位・流束・入力拒否 |

プラズマ振動は **`advance → deposit → solve → finish_step`** で進める。
旧 `kick/drift/kick` のみの試験では、`finish_step` が古い電場を使う退行を検出できなかった。
誤差の累積には有限性を検査する `finite_max` を使い、NaNのエネルギー誤差を合格にしない。

P2のreverse scatterは、正の整数element loadを独立なMPI総和で節点へ集めた値と
厳密比較する。ghostを実際に含むこと、周期alias、floating導体、mesh refresh、
新しいloadがない再assemblyで二重加算しないことも検査する。
粒子passの検査は、独立な非融合の初段kickと1threadの結果を並列版と比較し、
粒子順・位置・速度・rawモーメント・cell loadを厳密比較する。
不均一macro weightと磁場を含め、融合した最終電荷・運動エネルギーを
独立な粒子全走査とも1e-12（energyはmax(1,K)で規格化）以内で照合する。
流入・放出のscalar電荷台帳は、出生粒子列から面の位置に基づいて独立に再構成し、
従来のcell/face/birth順の総和と厳密比較する。

一様場の衝突エネルギーも、数値的な直線driftと厳密な放物線を区別する。
step内の交差時刻を `tau`、加速度の大きさを `A` とすると、
静止開始から落下距離 `d` の衝突エネルギーは
`K_hit = q E d - m A^2 tau (dt-tau)/2`。
step端にだけ衝突するfixtureを避け、異なる質量・dtと内部交差を検査する。

### 新しい統計oracleの許容値

seedは固定（analytic suiteは902104）。乱数を取り直して合格させない。
以下は理想的な独立標本を仮定した上界で、PCGそのものの独立性を証明する値ではない。
許容値の導出は対応するC++コメントにも置いている。

| 検査 | 標本数・許容値 | 偽警報上界の根拠 |
|---|---|---|
| specular/diffuse/backscatter/absorption割合 | N=65536、絶対.015 | Hoeffdingと4分類のunion bound、`8 exp(-2 N .015^2) < 1.3e-12` |
| Lambert `E[cos]=2/3`, `E[cos²]=1/2` | diffuse>=28000、絶対.03 | [0,1]変数2個のHoeffding、`<6e-22` |
| 出生時刻の1/2、1/3、面内`E[sum w²]=1/2` | N>=65000、絶対.015 | [0,1]変数3個のHoeffding、`<1.2e-12` |
| 光/熱の平均放出エネルギー `2T` | 各N>=60000、相対.03 | `K/T ~ Gamma(2)` のChernoff、各`<3e-23` |
| 2種×3方向の流入二次モーメント | 各N>=65000、相対.07 | 接線chi-square(N)、法線chi-square(2N)のChernoff、合計`<1e-30` |
| graded meshのBernoulli初期個数和 | 実際の分散V、`sqrt(2 V L)+2 L/3`, L=log(2e9) | Bernstein、`<=1e-9` |
| EMAの初期Maxwellian（固定seed、N=98304、3軸） | 平均速度 `6 sqrt(T/m/N)`、温度 `T(6 sqrt(2/N)+1/N)` | 独立正規標本の6標準誤差。分散の有限N biasを1/Nで含める。相関したPIC時間標本への保証ではない |

SEE個数と面ごとの光放出数は、確率的roundingの**各試行で必ず成立するfloor/ceil境界**と照合する。
暗面の出生は厳密に0。reservoir更新順序は解析的な新倍率を与えた同一streamの出生と照合し、
単なる平均流束の緩い閾値では1step遅れを見逃さない。
影の面積だけでなく `cosine × lit_fraction` が実際の出生数へ掛かることも検査する。
既存の長時間分布検査や閉ループPICの時間標本を、この独立標本の確率保証に含めない。

## slow

`tests/closed_loop_benchmark.cpp` はreview実験 `exp/sheath-wall` と `exp/sphere` の物理条件を
小さいmeshへ縮め、生成mesh・空の粒子系から毎回実際にPICを進める。保存済み時系列の照合ではない。
両種n=1、Te=Ti=1、mi/me=100、dt=.05、固定seed75421、固定半Maxwell流束。
毎stepの電荷欠損・Poisson残差、後半4blockの電位、電子/イオン吸収電流を測る。

| CTest | 縮小条件 | 独立参照と判定 |
|---|---|---|
| `closed_loop_sheath` | 周期1×1、絶縁裏面の誘電体[-1,0]、プラズマ[0,12]、dz=.25、w=.001、t=800 | 固定流束平板の `phi=log(sqrt(me/mi))=-2.302585...`、後半平均の絶対差<.25 |
| `closed_loop_sphere` | 誘電体球a=1、eps_r=4、局所表面電荷、外半径4、角方向4/動径12分割、w=.02、t=300 | OMLの `exp(phi)=(1-phi)/10` を二分法で解く。後半平均の絶対差<.30 |

共通に後半の第1/第4block差<.25、吸収電流の相対不釣合い<.12、
最大電荷欠損<1e-8、最大相対残差<2e-8を要求する。`sheath.csv` / `sphere.csv` と最終判定行を残す。

これらの幅は**暫定のintegration regression envelope**であり、有限外境界、粗い球面、過渡、
相関した時間標本を含む。独立標本の偽警報確率、定常性、空間/時間/粒子数収束の保証とはしない。
元の長時間3D/1D比較や論文向けの収束試験を置き換えない。

## KUDPCでの全検証

1つの割り当ての中でcommitを展開し、build（全core）と全CTestを並列に実行する。MPIのテストは1本ずつ
`srun --exact` のstepになり、coreを共有しない。32 coreで約4分。`COMMIT` を渡すので、作業中の編集は混ざらない。

```bash
export TALUS_PYTHON=/path/to/venv/bin/python
export TALUS_FIXTURES=/path/to/V1/fixtures
# 任意: optimized PETSc。未指定ならsite module。
export PETSC_DIR=/path/to/optimized-petsc
sbatch -p gr10451a -t 0:40:00 --rsc p=32:t=1:c=1 -o check.log \
  scripts/check_all_kudpc.sh "$PWD" /shared/task/check HEAD
# ctestの選択を続けて渡せる: ... HEAD -R verification
```

SysA・SysB・SysCのどれでも動く。moduleは読み込み済みの系に合わせ、`TALUS_KUDPC_SYSTEM` で替えられる。

Python環境にはNumPy/h5py/Matplotlib/Pillow/Gmshとsheath_modelが必要。
V1の実solver fixtureは `linear`, `dielectric1`, `dielectric4`, `restart`, `driven`, `floating`,
`shadow`, `reservoir` を含む既存fixtureディレクトリを使う。
通常CMakeでは `-DPython3_EXECUTABLE=... -DTALUS_PYTHON_FIXTURES=...` で指定する。
fixtureなしでintegrationを黙ってskipすることは認めない。V1本体/テストは変更していない。

CTestから呼ばれる `tests/run_check.py` は通常環境ではFindMPIのlauncherを使う。
`TALUS_CHECK_SCHEDULER=kudpc` の場合だけscheduler controllerへ委譲し、1本ごとに1 jobを投入する
（既定はSysBの `gr20001b`。`TALUS_KUDPC_SYSTEM` と `TALUS_KUDPC_PARTITION` で替える）。
job ID、全引数、終了状態、stdout/stderrは各 `checks/<name>/job-*/` に残る。
CTest自体はlogin側の逐次job管理であり、科学計算payloadをloginへ実行しない。

## Mutation campaign

```bash
# 置換が現行sourceに一意に対応することだけを検査（読取りのみ）
python3 -B tests/mutation_campaign.py --check
# 新しい共有workdir。KUDPCでは同時に最大8coreのjobを1個ずつ使う。
/path/to/venv/bin/python tests/mutation_campaign.py \
  --kudpc --jobs 8 --work /shared/task/mutation-new
```

元のM01〜M24と追加N系、EMAのE01〜E17は `tests/physics_mutants.py` に一箇所ずつ定義する。
P2のP201〜P210はghost寄与の欠落、reverse scatterのADD/INSERT取り違え、
cell indexの粒子重複、融合診断の速度・macro weight欠落、初段kick欠落、
出生確定時の飛行時間欠落、移送bucketの粒子取り違え、外部電荷・floating放出電荷の符号を破壊する。
campaignのhybrid検査は2 MPI ranks × 4 OpenMP threadsで新しい並列経路を通す。
V01〜V05はAVX-512の粒子カーネルを壊す。AVX-512のある計算機ではscalar版の飛翔・割り付け・半kickがふだん走らないので、
scalar側を壊すN32・M10・M17・P204〜P206も、両者をビット単位で比べる `-verify` が受け持つ。AVX-512の無い計算機ではV01〜V04は検出できない。
floating検査は吸収と放出の各直後に符号付き電荷変化を照合し、相殺後の台帳だけを検査しない。
EMAはalpha/減衰/W/Kdt、各粒子モーメントのmacro weight・体積・数密度除算、中心分散・質量、
面流束の時間・面積・未更新stepの電荷、sigma符号、consistent/raw fluxの取り違えを個別に破壊する。
`--only E01 E02 ... E17` で限定実行できる（省略記号は実際のID列に展開する）。
ユーザーのtreeを編集せず、私有sourceへ毎回1mutantだけ適用し、別buildで増分再構築する。
復元時はmtimeも更新し、前のmutantのobjectを誤って再利用しない。
最初に全baseline suiteを通し、mutantの狙ったsuiteから実行して最初の拒否検査を記録する。
生存したものは残りのsuiteもすべて実行する。最後にbaselineへ復元して再build/検査する。

`source_manifest.json`, `baseline.json`, `results.json`, `restored.json` と各runのlog/job記録が成果物。
コンパイル失敗、launcher障害、timeout、成功markerの欠落はkillへ数えずERRORで停止する。
Python unittestの `ERROR` だけでもkillにしない。assertion/`FAIL` またはsolverの明示guardを要求する。
M20（E符号）、M23（Boris回転符号）は検出能力の正の対照として別集計する。
`--only M04 N16` は対象を限定するが、baseline検査は省略しない。
