# 静電 PIC 拡張の実行計画

2026-11-07。ユーザー指定の追加ゴール。基点は `5f5094b`、作業ブランチは
`feature/es-boundaries-io`。既存の誘電体局所帯電、非構造格子、MPI 負荷分散を維持する。

実装・検証完了。[設定と制約](es_extensions.md)、[数値・MPI・restart の結果](es_validation.md)。
通常の静電経路と自由空間の境界密行列経路の性能を区別し、後者の大規模高速化は後続とする。

## 合格条件

- [x] 任意の粒子種、密度・質量・電荷・3 成分温度・ドリフトの入力と初期化。
- [x] 三角形の外部境界から、異方的 drifting Maxwell 分布の**流束分布**で継続注入。
- [x] 固定磁場下の非相対論的粒子運動。旋回、速度保存、E×B、時間収束を検証。
- [x] 光電子・熱電子の指定流束、およびエネルギー依存収量による二次電子放出。
- [x] 表面の吸収・確率的鏡面/拡散/逆反射・エネルギー損失。局所電荷・粒子数・熱の収支。
- [x] 対応する周期面で粒子を移送し、Poisson の周期 DOF を同一視。混合境界と中性条件を検証。
- [x] 自由空間の電位境界。外部 Laplace 問題との境界積分による結合を評価・実装し、
      有限距離の φ=0 境界と区別する。誘電分極を含む解析解・収束試験を必須とする。
- [x] 並列 HDF5 の場・粒子・面電荷出力。全体データを root に集約しない。
- [x] 完了 step の checkpoint/restart。設定、時刻、乱数状態、ID、電荷収支、面電荷を保存。
      同じ rank 数および異なる rank 数での再開を検証する。
- [x] 新しい組合せケースと既存 suite を計算ノードで検証し、入力例・制約・結果を文書化。

## 採用した設計方針

1. 粒子種・表面則・乱数と flux sampling を独立したモデルに分離する。
   既存 PETSc options file を拡張し、`-species_0_*` のように明示的な種設定を持たせる。
   温度は規格化エネルギー T/T0、速度共分散は Cartesian 対角 T_i/m とする。
2. 固定した一様 B と対称な Lorentz 更新、境界流入、表面放出・反射を連成する。
   入射/放出位置の面の形状関数を使って局所自由電荷を更新する。
   外部からの正味供給電荷を記録し、
   `Q_plasma + Q_surface + Q_electrode - Q_external = Q_initial` を検査する。
3. 幾何学的な節点と電位 DOF の識別子を分離し、周期面の節点同一視と粒子 wrap を実装する。
   全周期/純 Neumann の非中性問題は黙って解かず、明示的な中和背景または入力エラーにする。
4. 自由空間境界は FEM と外部 Laplace の境界積分を結合する。
   初版の境界密行列の O(Nboundary²) 計算量を明示し、FMM 等の高速化とは区別する。
   周期方向と自由空間を同時に持つ Green 関数は別問題であり、初版の対象に含めない。
5. parallel HDF5 を用いて rank ごとの hyperslab を集団書出しする。
   checkpoint の完了を一時ファイルからの rename で確定し、不完全な保存を拒否する。
   保存した cell の Morton index から別 rank 数へ分散読込・粒子再配置する。

光・熱放出の流束、材料の二次電子収量、反射確率は入力で指定し、特定材料の値を
固定しない。光照射の遮蔽は後続の [幾何学的遮蔽](photo_shadowing.md) で実装した。
材料温度の熱伝導・詳細な材料別モデルの校正は別機能とする。
表面則の統計試験と、実材料の実験への一致を区別する。

## 検証の組立て

- 初期分布の密度・平均・分散、斜め面の入射フラックスと条件付き速度分布。
- 無磁場の従来経路、磁場のみの gyro、交差 E/B、刻み幅収束。
- 注入のみ、放出のみ、反射のみを分離し、電荷収支と期待流束・収量を確認。
- 周期面を横切る粒子と正弦 Poisson 解、全周期の電荷中性条件。
- 孤立した電荷・誘電体の自由空間解析解、境界離散化収束。
- MPI 1/2/4 rank、途中の負荷分散、空の rank/粒子 dataset を含む I/O。
- 連続計算と途中保存・再開の物理状態比較。rank 数変更時の確率的モデルは
  個々の乱数列の一致と、保存量・統計的一致を区別して評価する。

従来の `docs/results/` の測定を今回の新コードの検証結果として再利用しない。
追加した段階ごとに別のログと結果を保存する。

## 一次資料と実装上の区別

- [PlasmaPy の Boris integrator](https://docs.plasmapy.org/en/stable/api/plasmapy.simulation.particle_integrators.BorisIntegrator.html)
  で電場 kick と磁場回転の構成を確認。本実装は完了時刻の位置・速度を保持する
  対称分割に磁場回転を組み込み、半整数時刻速度を使う標準 leapfrog とは区別する。
- [NG-BEM の FEM–BEM 結合](https://weggler.github.io/ngbem/demos/FEMBEM_Capacitor.html)
  で外部 Laplace の表現式と結合の符号を確認。採用案の collocation 近似を
  同資料の Galerkin 実装と同じ精度・安定性だと主張しない。
- [PETSc MatCreateNest](https://petsc.org/release/manualpages/Mat/MatCreateNest/)
  は分散 block system の候補。実環境は 3.22.4 なので利用 API を headers と照合する。
- [HDF Group の parallel HDF5](https://support.hdfgroup.org/documentation/hdf5/latest/_intro_par_h_d_f5.html)
  に沿って metadata と collective dataset I/O を全 rank で同じ順序で呼ぶ。
  SysC で `hdf5/1.12.2_intel-2023.2-impi` の存在を確認した。
