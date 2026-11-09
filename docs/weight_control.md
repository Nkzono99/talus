# 細分化セルのマクロ粒子重み制御

`-weight_control none|split|split_merge` は既定 `none`。有効時はdriftの全rank移送・表面イベントが終わった後、depositより前に実行する。通常の初期ロード、境界源、表面則は従来のまま。細分化セルへ入った粒子を分割し、粗いセルで増えた軽い粒子を近い速度ごとに併合する。単なる粒子数増加は独立標本数の増加を保証しないため、電場雑音と時間・粒子数収束を確認する。

| オプション | 既定 | 意味 |
|---|---:|---|
| `-weight_target_ppc` | 8 | 種ごとの基準占有数 `N_target`、正、上限10⁶ |
| `-weight_reference_density` | 種の初期密度 | 正の値1個、または種数と同じ数のカンマ区切り値。初期密度0の種には明示指定が必要 |
| `-weight_every` | 1 | 完了step番号がKの倍数のとき実行。restartも絶対step番号で継続 |
| `-weight_split_factor` | 2 | `w > f_split n_ref V/N_target` で分割、2以上 |
| `-weight_jitter` | 0.1 | セル内に両方向移動できる距離に掛ける係数、`0 < j <= 0.5` |
| `-weight_max_ppc` | `min(10⁶,max(4,4 N_target))` | 同一セル・種の併合開始個数、4〜10⁶の整数。厳密な個数上限ではない |
| `-weight_merge_velocity_width` | 1 | 固定速度bin幅、各方向のロード熱速度 `sqrt(T_d/m)` の倍数、`0 < a <= 4` |
| `-weight_merge_max_ratio` | 1 | 併合子重み / 種の出生重みの上限。0ならこの上限を無効化 |
| `-weight_surface_tags` | なし | 制御対象の表面タグ。なしなら全プラズマセル |
| `-weight_surface_distance` | 0 | 指定面の三角形からセル重心までの距離。面に隣接するセルは距離によらず含む |

以上の既定係数は**暫定**。目標重みは `w_t(c,s)=n_ref,s V_c/N_target`。
局所実密度を推定してweightを書き換える操作ではなく、空のセルへ粒子を作らない。実密度が基準の0.01倍なら、占有数も目標の概ね0.01倍となる。表面帯に限定すると帯外の小weight粒子は併合しないため、総粒子数を追跡する。距離は周期像も含む最短距離で、起動時に表面三角形のBVHを各rankへ構築し、セルの選択結果だけを保持・再分割する。

## 保存量と分布

分割数は `k=floor(w/w_t)`、子の重みは `w/k`。速度は同じで、位置はセル内の対称な `x±d`（奇数なら最後の1個はx）とする。親を削除し、全ての子へ新しいIDを付ける。境界上など両方向へ動けない位置ではjitterは0になる。1親あたり10⁶子を超える要求、セル出生counterの枯渇、非有限・underflow重みは明示的に拒否する。

併合は同一セル・種・固定速度binの中だけで行う。bin原点は種のロードdrift、幅は上表の熱速度倍数。温度0の方向は速度が完全に同じ粒子だけを組にする。各組の全重みW、重心x̄、平均速度v̄、成分ごとの速度分散σ²を求め、`W/2`の2粒子を `x̄±d`, `v̄±(±σx,±σy,±σz)` へ置く。各成分の符号は専用RNGで選ぶ。

これは[Vranic et al., CPC 191 (2015) 65–73](https://doi.org/10.1016/j.cpc.2015.01.020)の2粒子保存則を非相対論で解く構成であり、論文の相対論的等エネルギー方向選択をそのまま移植したものではない。重み・電荷・電荷中心・運動量・運動エネルギーに加え、各方向の二次モーメントを丸め精度で保持する。非対角圧力、角運動量、四次以上のモーメントを厳密保存する方法ではない。

繰返しによる速度分布の拡散を防ぐため、2粒子が元の速度binを出る組は併合しない。また子が直ちに再分割されない重みまでに組を分ける。したがって低占有のbin、速度裾、表面イベント直後の粒子が残り、`weight_max_ppc`を超えることがある。この個数優先ではない選択は**暫定**で、bin幅と目標数を変えて分布・費用を評価する。

既定では併合子を出生重み以下にも制限する。粗いセルで出生粒子より重い粒子を作ると、細かいセルへ移った直後には子の相関が残り、数値加熱が増える実験結果を踏まえた保守的な**暫定**選択である。低weightで細分域から戻った粒子は併合できるが、元の等weight粒子をさらに粗視化しない。`-weight_merge_max_ratio 0` は制限なしの比較用で、費用削減と加熱・分布の収束を合わせて評価する。

表面反射・放出・注入で最終kick時間が変わった粒子とwall-stateを持つ粒子は、そのstepでは併合しない。分割は親の未完了kickを引き継ぐ。表面を横断する操作はなく、浮遊物体電荷・表面電荷・吸収/放出台帳は変更しない。一次四面体の形状関数はアフィンなので、同一セルで電荷中心を保つ操作は節点への電荷配置と静電エネルギーも丸め精度で保つ。

`diagnostics.csv` の累積 `weight_splits` は分割親数、`weight_children` は生成子数、`weight_merges` は併合組数、`weight_removed` は併合で減った粒子数。`weight_potential_change` は制御直前の固定電位で評価した `Σq w φ(x)` の差、`weight_kinetic_change` は操作前後の運動エネルギー差で、丸め残差も隠さず記録する。電位変化列は別のPoisson solveで測った場エネルギー差ではない。外部供給や吸収のエネルギー列に混ぜない。

## ID、並列、checkpoint

セル・種・parent ID順で処理し、既存 `(cell_id << 32) | birth_counter` から新IDを割り当てる。子のPCG streamは新IDから再構成する。位置jitterと併合符号の専用streamは `(4 << 98) | (cell_birth_counter << 64) | parent_id`。親を置換するため、別の粒子ごとのsplit counterを必要としない。152-byte Particleと別wall-state recordは維持する。

既存schema v2に以下のoptional datasetを追加する。制御有効なcheckpointでは必須で、無効な旧ファイルには不要。

| dataset | 型・shape | 内容 |
|---|---|---|
| `/run/weight_schema` | int `[1]` | 値1 |
| `/run/weight_counts` | uint64 `[4]` | splits, children, merges, removed の全rank総和 |
| `/run/weight_energy_change` | double `[2]` | potential, kinetic の累積変化 |

設定は `/configuration/physics_options` に保存し、既存 `/cells/birth_counter` と `/particles/random_state` を保持する。表面距離maskは幾何から再計算する。restartで物理的なweight設定の上書きは拒否する。rank数変更で粒子移動数や線形solverの最終桁は変わりうる。制御演算とRNGの決定性を、長時間PICの全浮動状態のbit一致と混同しない。

F5のdensity-matched reservoirは制御有効時、正のbinary64粒子重みをbase 2³²の整数limbへ正確に加算し、整数MPI総和後にnearest/evenでdoubleへ変換する。加算順序、rank分割、粒子の並べ替えによる測定密度の差を作らない。制御なしの既存等重みcount/long-double経路は維持する。

制御層の体積も制御有効時は同じ正確な総和を使い、正規化のrank依存を避ける。

## solverと診断だけを変えるrestart

productionのwarm start既定はKSP設定を読み込んだ後に適用する。`preonly`はcold、初期値を使うsolverはwarmとし、明示falseを優先する。`preonly`への明示trueは通常/`-exterior_`の両prefixで起動時拒否する。

restartで `-surface_average_start`, `-surface_average_reset_every`, `-surface_flux_filter`、出力先/間隔/形式、checkpoint間隔、PETSc診断を変更できる。実際のCLIと診断overrideを `run_config.txt` に記録する。mesh、粒子種、境界物理、dt、weight制御は凍結する。

平均/リセット/filterの値が変わった場合、過去の平均積分だけを消し、開始は `max(再開時刻,要求開始時刻)`。過去の標本は復元せず、累積イベント台帳を保持する。要求startが再開より前でも、平均期間は実際に積算した時間だけ。周期リセットは要求startに基づく時刻を維持する。同じ設定を再指定した場合は保存済み積分を継続する。

```bash
# 計算ノードの通常MPI実行例。KUDPCはsbatch + srun --mpi=pmi2を使用。
mpiexec -n 4 ./build/plasmasim -options_file cases/dielectric.opts \
  -weight_control split_merge -weight_target_ppc 8 -weight_every 5 -output runs/weighted
mpiexec -n 4 ./build/plasmasim -restart runs/weighted/state_00000020.h5 \
  -steps 40 -surface_average_start 0.05 -surface_flux_filter true -output runs/weighted_resume
mpiexec -n 4 ./build/plasmasim -verify_weights -verify_directory runs/verify_weights
```

## 検証状況（2026-11-09）

セルごとの分割・併合保存、Maxwellianの100cycle、1/2/4rankおよび2rank×4threadの実PIC、
表面選択/repartition、浮遊導体・反射・放出、1/4rankへのrestartを検証した。
100cycleのkurtosis最大変化は0.010841。実PICではID/RNG/重み/イベントcountと
reservoir制御状態がrank/thread間で完全一致し、浮遊導体を含む電荷欠損は丸めレベルだった。
旧版とCGの反復数が一致し、診断だけを変えたrestartは全物理datasetがbit一致した。

詳細は [検証データ](results/weight_control_validation.json)。ただし**物理的な雑音改善と費用の採用判断は未完了**。
G_h0.05の等重み対照はt=1000まで完了した。JB25では制限なし併合の相対加熱率が
1.48e-5、等重み対照は1.80e-6（共通t=50..500）となり、既定の出生重み上限を導入した。
この率は `d[(K+U)/(K+U)_0]/dt`。保存則を満たすだけでは数値加熱の抑制を保証しない。
現行上限付きrunの全窓解析、同雑音を達成する等重みrunとの費用比較、残りの並列検証は
実行環境のproject-group制限により未確定。JSONに保存された途中窓を全期間の結果として扱わない。

JB25の上限付きrun自体はt=500まで完走した。保存CSVの端点による
`[E(500)-E(50)]/[450 E(0)]` は等重み1.741e-6、上限付き1.817e-6（概数）。
加熱率の改善を示す結果ではなく、全標本fitや有意差検定とも区別する。
最終粒子数625388→1155071、経過時間278.882→1653.149 sで、保守的な制御の費用増もある。
