# MVP 検証記録

この記録と `results/validation.json`・既存の図は、負荷分散追加前の MVP 測定を保持する。
負荷分散追加後の回帰検証・同一条件での比較は [load_balancing.md](load_balancing.md) に記録する。
流入・放出・磁場・周期/自由空間境界・restart の追加後は [es_validation.md](es_validation.md)を参照。

実行日: 2026-11-07。制御ホスト gardenia13、計算環境 SysC / gr20001c、
数値試験ノード xc0001、性能サンプルは xc0001 または xc0002 の単一ノード。
IntelLLVM 2023.2.4、Intel MPI 2021.12、PETSc 3.22.4。
`Release` build、CG + GAMG、KSP relative tolerance 1e-11、absolute tolerance 1e-13。
線形 algebra のスレッド数は 1。実行はすべて tssrun を経由した。

## 数値試験

1 / 2 / 4 rank の `-verify` が成功。job はそれぞれ 3685072 / 3685076 / 3685075。
各試験は解析解または物理的保存量を検査し、失敗すると非零終了する。

| 試験 | 結果・合格条件 |
|---|---|
| Gmsh roundtrip | 節点・面タグを保持、全体積 1、unsupported format を拒否 |
| 非零 Dirichlet `phi=z` | 電位と E=(0,0,-1) の最大誤差 <1e-9 |
| 一定電場 pusher | 解析的等加速度運動の位置・速度誤差 <1e-10 |
| 平面誘電体 sheet charge | 1 rank で最大電位誤差 2.89e-13。両側電場も解析解に一致 |
| Poisson manufactured solution | 電位 L2 の収束次数 1.9297、電場 L2 は 0.9729 |
| 曲がった誘電体界面 | 法線 E の RMS 誤差 0.25753 → 0.10005 (n=4→8) |
| 粒子軌跡 | 正確な面交差位置への電荷配置、複数反射、電極吸収、辺・頂点通過、MPI 移送 |
| 曲面上の full PIC | 15 step 後 2,161 粒子、表面電荷 -0.03520624926581416、電荷収支誤差 <2e-17 |
| 冷たいプラズマ振動 | 一周期強の追跡。規格化電荷モードの cos(t) からの最大誤差 0.097985→0.025382 (n=8→16) |
| 閉じたプラズマのエネルギー | 振動試験で相対変動の最大値 3.99975e-4 (dt=0.04) |

Poisson の製法解は `phi=cos(pi x)cos(pi y)sin(pi z)`。表面法線 E の試験では
`phi=z²` と、実際の平面三角形界面に対応する体積源・自由面電荷を与えた。
後者は滑らかな曲面への幾何誤差を取り除いた「離散された面上」の界面解法試験である。

| n | potential L2 | E L2 |
|---:|---:|---:|
| 4 | 8.133115e-2 | 8.928827e-1 |
| 8 | 2.383909e-2 | 4.752604e-1 |
| 16 | 6.257295e-3 | 2.421311e-1 |

振動試験は equal-potential 電極と適合する一波長の変位 `delta sin(2 pi z)`、
delta=0.001、冷たい電子、固定に近いイオン背景、正の四点 quadrature 初期化を使う。
初期版の半波長変位は電極間電位差と整合しなかったため修正した。
また n=8 の振動モード誤差は約 9.8% であり、合格閾値を緩める代わりに
n=16 を加えて格子収束を確認した。この試験は warm plasma の Landau damping や
有限温度での人工加熱を検証したものではない。

2 rank の初期移送試験は、水平反射軌跡が partition 境界を横切らず、
「移送を実行したか」の assertion が失敗した。誘電体へ向かう縦方向の軌跡も含めて
実際の移送回数を検査するよう修正した。solver の失敗や memory shortage ではない。

## 外部 Gmsh mesh の連成ケース

`scripts/make_sphere.py` (Gmsh 4.15.2) により球形誘電体を含む不規則 tetra mesh を生成。
半径 0.2、中心 (0.5,0.5,0.5)、単位箱、界面 mesh size 0.05、bulk 0.14。
6,128 tetra、1,246 nodes。初期 81,232 粒子、ppc=8、epsilon_r=4、dt=0.005。
4 rank、40 step の実行 job は 3685071。

- 残存 71,925 粒子、誘電体吸収 4,745、電極吸収 4,562。
- rank 間の粒子移送 23,055 回。
- 最終表面自由電荷 -0.03863687182120849。
- 最終電荷収支誤差 2.4980e-16。
- 全 step の最大電荷収支誤差 3.6082e-16、真の相対 Poisson 残差の最大値 6.8468e-11。
  小さい RHS では absolute tolerance が先に満たされる。

これは有限のプラズマが減少する transient の動作確認であり、球の定常帯電理論に
一致したという主張ではない。

## MPI 比較と性能

`scripts/compare_outputs.py` で VTK / CSV を読み戻し、座標・global cell ID・particle ID
を照合した。節点の所有者による番号変更を物理的な違いと誤認しないよう、φ は
座標を key に比較。manifest の piece 数、接続、有限値、重複 ID も検査した。
比較 job 3685077 は exit 0。

| 比較 | φ の最大差 | E の最大差 | 粒子状態の最大差 |
|---|---:|---:|---:|
| 1 vs 2 rank | 1.23e-14 | 6.09e-14 | 3.11e-15 |
| 1 vs 4 rank | 9.81e-15 | 4.80e-14 | 2.66e-15 |

性能サンプルは n=24、82,944 tetra、15,625 nodes、初期 663,552 粒子、
10 steps、dt=0.002。各点を別 allocation で一回ずつ順番に実行した。
時間は各 step の rank 最大値を合計した `deposit+Poisson+drift`。
kick、診断、初期化、出力 I/O、scheduler 待ちを含まない。

| ranks | 時間 [s] | 1 rank 比 | 最大 local cells | 最大 local nodes | 最大 local particles (最終) | job |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4.8659 | 1.00 | 82,944 | 15,625 | 648,168 | 3685078 |
| 2 | 3.3516 | 1.45 | 41,472 | 8,448 | 492,050 | 3685079 |
| 4 | 2.1408 | 2.27 | 20,736 | 4,557 | 329,895 | 3685080 |
| 8 | 1.1723 | 4.15 | 10,368 | 2,548 | 165,265 | 3685081 |
| 16 | 0.6994 | 6.96 | 5,184 | 1,499 | 82,798 | 3685082 |

全実行が exit 0。最終粒子数はすべて 648,168、誘電体吸収 12,499、電極吸収 2,885。
表面電荷は -0.00789186106327785、電荷収支誤差は全ケースで 1.6e-16 未満。
16 rank でも要素数は均等だが、粒子の最大負荷は平均の約 2.04 倍ある。
これは要素数だけの Morton 分割を粒子負荷も考慮する方式へ進める必要性を示す。
短い一回測定で、配置ノードも一定ではないため、大規模性能・精密な speedup の
主張には使わない。複数ノード、反復測定、weak scaling は後続。

![数値収束、プラズマ振動、球の電荷収支、性能サンプル](results/verification.png)

![球形誘電体の面平均自由電荷密度](results/sphere_surface.png)

図は `scripts/report.py` で実ログと出力から生成した。plot の job 3685083 は exit 0。
[機械可読の測定結果](results/validation.json)、
[検証図 PDF](results/verification.pdf)、[表面電荷図 PDF](results/sphere_surface.pdf) も保存した。
球の三角形ごとの色の差には粒子統計が含まれる。物理的な非一様性と断定しない。

## 再実行

repository root で、現在の module / partition / group を確認してから実行する。

```bash
source scripts/kudpc_env.sh
module list
spartition
qgroup
export PLASMASIM_ROOT="$PWD"

# ビルド: p=1 の controller、内部で -j4
tssrun -p gr20001c -t 0:10:00 --rsc p=1:t=4:c=4 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && cmake -S . -B build -DCMAKE_CXX_COMPILER=mpiicpx -DCMAKE_BUILD_TYPE=Release && cmake --build build -j4'

# 1/2/4 rank。各実行は -t 0:10:00 --rsc p=N:t=1:c=1。
bash scripts/check_kudpc.sh gr20001c

# sphere.msh の生成は README を参照。
tssrun -p gr20001c -t 0:10:00 --rsc p=4:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && ./build/plasmasim -mesh runs/sphere.msh -ppc 8 -steps 40 -output runs/sphere'

# 1/2/4/8/16 rank を順に実行、各 10 steps。
bash scripts/benchmark_kudpc.sh gr20001c

tssrun -p gr20001c -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && .venv/bin/python scripts/report.py'
```

ログは `runs/logs/`、入力・出力・診断は `runs/`、公開する小さな測定結果と図は
`docs/results/` に置く。標準ビルドには PETSc header の `__float128` に関する
`-Wpedantic` warning が出るが、plasmasim 自身の compile error はない。

## 浮遊球の表面電荷のメッシュ収束（2026-11-09）

浮遊誘電体球（a=λD、R=11、ε=4）では、電位と電流は独立な 1D 球 PIC と 0.2% 以内で
一致するが、同じ電位を保つのに必要な表面電荷 Q（実効容量 C=Q/φ）は表面要素幅 h0 に
ほぼ 1 次でしか収束しなかった（C 比 1.057 / 1.026 / 1.012、h0 = 0.3 / 0.15 / 0.075）。

原因は粒子の押し方ではなく、検証に使ったメッシュ列の作り方だった。
- 表面近傍だけ回復した線形電場で押す方式を試したが、C 比は 1.048 / 1.024 / 1.011 で
  次数は 1.01–1.08 のまま（中間メッシュで改善は 0.17 ポイント）。採用していない。
- 粒子なしで Debye 遮蔽の電荷を与えた静的 Poisson でも、同じメッシュ列は 1 次を示す。
  元のメッシュ列は h0 だけを半分にし、球から離れる方向の成長率（0.2）と最大幅（0.8）を
  固定していた。成長率も h0 に比例して縮めると、静的 Debye 球の C 比は
  1.057 / 1.016 / 1.004 となり、次数は約 1.9 になる（セル数 48k / 96k / 625k）。

Q や σ そのものを結果に使う場合は、表面だけでなくシース領域（数 λD）の体積メッシュも
一緒に細かくする。費用を抑えるには、2 つのメッシュの結果から Richardson 外挿する。
改良メッシュ列での浮遊 PIC の再確認は未実施。

## 内蔵 BCC メッシャの検証（2026-11-10）

SysB / gr20001b で、回転した sphere / ellipsoid / cylinder / box を3段階で検証した。
全出力要素に二面角 5°〜175°、正体積、共有面の適合性検査を課す。
体積・面積誤差の収束次数は球で 1.82 / 1.82、楕円体で 1.85 / 1.87。
box と cylinder の稜線は近似され、面積と双方向 Hausdorff 距離の標本値は約1次だった。
距離は標本最大値と被覆半径を用いた保守的上限を記録し、厳密な最大値とは区別する。

| 球の解析解との比較 | builtin | gmsh |
|---|---:|---:|
| 誘電体（εr=4）のセル数 | 135,840 | 140,783 |
| 電位相対 L2 誤差 | 0.000339 | 0.000530 |
| 電場相対 L2 誤差 | 0.01527 | 0.02039 |
| 導体のセル数 | 128,304 | 135,839 |
| 容量相対誤差 | 0.001924 | 0.004516 |
| 導体の生成＋場計算 [s] | 1.120 | 5.585 |

外枠に解析解の Dirichlet 値を指定し、有限箱の打切り誤差を除いた。
4 MPI ranks、各時間は単回測定で queue 待ち・MPI 起動を含まない。
短時間帯電（40 step、4 seeds）では正味吸収電流の差が 2.08%、電位の絶対差が
1.72e-4（ゼロに近い基準値に対して相対差59.4%）。合成標準誤差のそれぞれ
1.28 / 1.54 倍であり、長時間の定常浮遊電位や統計的等価性を検証したものではない。

生成のみでは 1,050,672 tet が 1.095 s / 281.6 MiB、4,945,032 tet が
5.441 s / 867.6 MiB（rank 0、1 thread、品質・適合性検査込み）。
1 / 2 / 4 rank の raw mesh SHA256 は一致し、既存の明示的 gmsh / Kuhn の4ケースは
メッシュがバイト一致した。全31件の fast / slow テストも通過した。

[3段階の測定値・PIC各seed・性能データ](results/builtin_mesher.json)を参照。
主な job ID は幾何26714368、場26714559、gmsh生成26714558、PIC26714339、
性能26714525、旧メッシュ比較26714361。使用条件と制限は [cases.md](cases.md) に記載する。
完全なレポートと再実行スクリプトは作業成果物 `codex/I2/` に保存した。

## この検証で未達の範囲

MPIEMSES3D と揃えた誤差・費用比較、実物理系の定常 sheath、温かいプラズマの
長時間安定性、粗密格子での自己力、複数ノード scaling、production サイズの
memory/通信効率は未検証。[roadmap](roadmap.md) に後続の合格条件を置いた。
