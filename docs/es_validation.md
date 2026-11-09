# 静電拡張の検証記録

この記録はPCG64移行前のsourceに対する測定。現行の[乱数・restart検証](random_numbers.md)は別記録。

2026-11-07、KUDPC SysC、PrgEnvIntel/2023・intelmpi/2023.2 modules、PETSc 3.22.4 real double、
parallel HDF5 1.12.2。全ての数値試験・Python 比較を gr20001c の計算ノードで実施。
この拡張の source checksum は [es_extension_source_sha256.txt](results/es_extension_source_sha256.txt)。
初期 MVP の性能測定は別版の記録であり、今回の追加物理や BEM 経路の性能結果として扱わない。
拡張 suite は1/2/4 rankで全件成功（3685205、3685206、3685207）。
ログ抜粋は [es_test_summary.txt](results/es_test_summary.txt)、全ログは
`runs/logs/es_checked{1,2,4}.log` と `es_checked_controller.log`。

## 数値モデル

| 試験 | 結果 |
|---|---|
| 異方的 Maxwell 分布の境界流束 | 斜め法線の平均・二次モーメント、流れに逆らう μ/σ=-10 の tail、冷たいビームを検証 |
| 多粒子種 | 3種の密度・ドリフト・分散・初期電荷と一意 ID を検証 |
| Bのみの旋回 | dt=.02→.01で軌道誤差 2.1321e-5→5.33034e-6、速度の大きさを保存 |
| 交差 E/B | 同じ dt で解析軌道との差 5.33026e-6→1.33259e-6 |
| 光・熱電子 | 放出数の期待値、放出電子と残る正の面電荷を確認 |
| 二次電子 | 収量ピーク δ=2、異なる macro weight での個数換算と局所電荷を確認 |
| 確率反射・散乱・損失 | 10,000入射で鏡面/拡散/逆反射・吸収の確率、反射エネルギーと面電荷を検証 |
| 連成流入＋光電子＋B | 25 step、期待流入430.178に対し431粒子、放出168粒子。途中で負荷分散 |
| 周期 Poisson | n=4→8で φ L2誤差 .142163→.0373106、E誤差 1.94074→.997955 |
| 周期粒子 | 複数方向・複数周回、MPI 移送、非一様粒子分布の再分割後の座標一致 |
| 全周期の solvability | 非中性 load の拒否、明示背景の電荷、一様密度に対するゼロ E |
| 混合周期/固定電位 | xy周期・z方向の非零 Dirichlet で線形 φ の解析解を再現 |

gyro/E×B の比は約4で、対称分割の二次時間収束と整合する。
流入・表面則の統計試験は指定分布・確率の実装検証であり、材料実験への適合試験ではない。

## 自由空間電位

無電荷真空の外部を Laplace 境界積分で結合し、無限遠 φ=0の解析解と比較した。

| ケース | 粗い mesh | 細かい mesh |
|---|---:|---:|
| 真空中の滑らかな球対称電荷：φ 相対 L2 | .098638 | .0324149 |
| 同：計算箱の外部面の φ 最大相対誤差 | .103078 | .0312468 |
| 一様に帯電した εr=4 の誘電体球：φ 相対 L2 | .0726805 | .0251081 |
| 同：界面から離した領域の E 相対 L2 | .338567 | .226017 |
| 同：球の体積/総電荷の幾何誤差 | .0572033 | .0143022 |

真空例は半径 .35 の支持を持つ `rho=(1-r²/R²)²`、n=4/8 の箱 mesh。
誘電体球は半径 .2、誘電体中に一様な検証用体積電荷、Gmsh の
surface size .08/.04、bulk size .25/.15 を用いた。電場の表では
半径 .16〜.24 の領域を除き、幾何近似による界面位置のずれと分離した。
4 rank、job 3685176、`runs/logs/es_dielectric_exterior4.log`。
Eの誤差はまだ大きく、表面電場の高精度化や実形状の収束検討が不要になったわけではない。

## HDF5、再開と MPI

HDF5 の dataset 型・XDMF 参照・サイズを確認し、全粒子ゼロおよび一部 rank の粒子数ゼロを
扱う。再開試験では、セル別の面 load と出生カウンタ、粒子 ID・乱数状態・種を厳密比較し、
位置・速度・場は絶対許容差1e-9、相対1e-8で比較した。
MPI 移送回数と保存時の partition は比較対象から除き、物理イベント数は比較した。

| 連続計算との比較 | 粒子数 | 最大の電位差 | 最大の速度成分差 |
|---|---:|---:|---:|
| 結合試験、4→4 rank restart | 1,649 | 1.4e-18 | 1.8e-18 |
| 結合試験、4→2 rank restart | 1,649 | 2.1e-14 | 3.6e-15 |
| CLI、2→4 rank restart | 1,649 | 2.1e-14 | 3.6e-15 |
| CLI、流入・放出・B、4→2 rank | 4,922 | 2.8e-15 | 3.6e-15 |
| CLI、全周期3種、4→1 rank | 9,216 | 1.2e-14 | 3.6e-15 |
| CLI、自由空間電位、4→2 rank | 9,979 | 5.0e-15 | 8.9e-16 |

物理状態の詳細差分:

- [同 rank・異 rank 再開](results/es_restart.json)
- [1/2/4 rank の初期化からの比較](results/es_rank_comparison.json)
- [CLI の rank 増加](results/es_cli_increase_restart.json)
- [CLI の流入・放出](results/es_cli_driven_restart.json)
- [CLI の周期境界](results/es_cli_periodic_restart.json)
- [CLI の自由空間](results/es_cli_free_restart.json)

CLI のジョブは、流入3685181/3685186、周期3685182/3685185、
自由空間3685193/3685199、rank増加3685194。
電荷収支誤差はこれらの試験で最大3.2e-16。
任意の長時間・増殖する放出に対する bitwise 軌道再現性の保証へ一般化しない。

既存の `-verify` も1/2/4 rankで全件成功（3685187、3685192、3685196）。
Poisson、平面/曲面誘電体、面交差、プラズマ振動、連成 PIC、繰り返し負荷分散を含み、
旧形式出力と無効/有効の負荷分散の物理状態も比較した。
[既存試験の rank 差分](results/es_regression_rank_comparison.json)。

## 再実行

出力先は未使用の prefix を指定する。既存 HDF5 state は上書きしない。

```bash
export PLASMASIM_ROOT="$PWD"
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
bash scripts/check_extensions_kudpc.sh gr20001c runs/es_repeat
bash scripts/check_kudpc.sh gr20001c runs/regression_repeat

# 外部 Gmsh 球と自由空間解析解（計算ノードで生成）
tssrun -p gr20001c -t 0:10:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && .venv/bin/python scripts/make_sphere.py runs/open_coarse.msh --surface-size .08 --bulk-size .25 && .venv/bin/python scripts/make_sphere.py runs/open_fine.msh --surface-size .04 --bulk-size .15'
tssrun -p gr20001c -t 0:10:00 --rsc p=4:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && exec ./build/plasmasim -verify_exterior_dielectric -coarse_mesh runs/open_coarse.msh -fine_mesh runs/open_fine.msh'

# 異なる MPI 起動はそれぞれ別の tssrun/srun で行う。
tssrun -p gr20001c -t 0:10:00 --rsc p=4:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && exec ./build/plasmasim -options_file cases/driven_charging.opts -n 4 -steps 12 -dt .004 -checkpoint_every 6 -output runs/cli_repeat4'
tssrun -p gr20001c -t 0:10:00 --rsc p=2:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && exec ./build/plasmasim -restart runs/cli_repeat4/state_00000006.h5 -steps 12 -output runs/cli_resume2'
tssrun -p gr20001c -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && .venv/bin/python scripts/compare_states.py runs/cli_repeat4/state_00000012.h5 runs/cli_resume2/state_00000012.h5'
```

この検証は機能と保存量の小規模基準。長時間の定常 sheath、実材料の収量、複数ノードの
追加物理を含む scaling、FEM–BEM の大規模性能、MPIEMSES3D に対する精度・費用の優位性は
未検証であり、[roadmap](roadmap.md)に分けている。
