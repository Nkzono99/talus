# 形状入力の検証

2026-11-07、SysC / gr20001c の計算ノードで実施。Python 3.12、NumPy 2.5.4、
Gmsh 4.15.2。solver は Intel 2023.2 / Intel MPI / PETSc 3.22.4 / parallel HDF5 1.12.2 の
`build-pcg/plasmasim`。今回 C++ solver は変更せず、PCG64 導入時にビルド・検証済みの
バイナリを使用した。形状前処理のソースは `results/geometry_source_sha256.txt`、
solver の対応ソースは `results/pcg_source_sha256.txt` に記録する。

## 前処理

`tests/test_geometry.py` の11試験が成功した（job 3685316、4.921秒）。

- 三角形・四角形・凹多角形、負の OBJ index、texture seam の完全一致頂点統合、面の向き修正。
- 回転・異方的拡縮・平行移動後の体積、単一 OBJ 内の複数 shell。
- 512三角形の凹凸を持つ閉曲面 OBJ の体積メッシュ生成。
- 開いた辺、重複面、無効 index、非平面面、多角形の自己交差、非有限座標の拒否。
- 重なる・接触する・入れ子の・領域外の物体の拒否、設定 typo の拒否。
- 独立した MSH parser による、全 tetra の面 incidence、材料界面タグ、共有接続、
  使用節点、全体積、領域の連結性の検査。
- 形状生成失敗時の既存メッシュ保持、上書き拒否、全外部面の open tag。
- 球の表面サイズを 0.1 → 0.035 とした際、体積誤差が 1/3 未満に減少すること。

| 例 | 節点 | 四面体 plasma / dielectric | 界面三角形 | 最小 SICN |
|---|---:|---:|---:|---:|
| 5種類混在 `objects.toml` | 3,946 | 17,022 / 5,336 | 2,642 | 0.0795 |
| OBJ pyramid `obj.toml` | 1,067 | 4,469 / 829 | 498 | 0.2934 |

混在例の形状体積誤差は、球約2.21%、楕円体約3.05%、円柱約1.02%。
直方体・OBJ は丸め誤差程度。これはサンプルの粗い格子での幾何検査であり、
表面電場・電流の物理的収束を示す試験ではない。
各メッシュの詳細は `results/geometry_objects.mesh.json` と `results/geometry_obj.mesh.json`。

## PIC・並列・再開

`cases/geometry/charging.opts` を使い、混在形状を12 step 計算した。
2種の粒子、流入、固定 B、光電子・熱電子・二次電子、反射・散乱・エネルギー損失を有効にした。

| 条件 | Job ID | 結果 |
|---|---:|---|
| 前処理10試験と2つのサンプル生成 | 3685308 | 成功 |
| MPI 1 × OMP 1 | 3685309 | 成功 |
| MPI 2 × OMP 2 | 3685310 | 成功 |
| MPI 4 × OMP 2 | 3685311 | 成功 |
| 4 rank の step 6 から 2 rank で step 12 へ再開 | 3685312 | 成功 |
| HDF5 mesh を再利用し4 rank で新規開始 | 3685313 | 成功 |
| OBJ 単独形状、MPI 2 × OMP 2 | 3685314 | 成功 |
| 保存状態・診断比較 | 3685315 | 成功 |
| 512面 OBJ 等を追加した最終11試験 | 3685316 | 成功 |

混在例の最終粒子数は全条件で67,897。粒子 ID、PCG64 状態、離散イベント数が一致した。
電位差の最大値は `1.10e-13` 以下、電場差は `2.70e-12` 以下、粒子位置差は `4.23e-14` 以下。
全 step の診断電荷収支誤差は `4.29e-16` 以下で、局所表面電荷が非零になることを確認した。
4 rank の通常実行では界面衝突2,841、流入2,443、放出489、反射2,121件を記録した。

結果は `results/geometry_rank_restart.json`、`results/geometry_charging.json`、
`results/geometry_test_summary.txt`。MPI 通信回数や担当 rank は比較対象外。
今回の設定では負荷不均衡が閾値を超えず、動的再分割は発生していない。
再分割自体の保存性検証は従来の suite に属する。

## 再実行

リポジトリ直下から以下を実行する。出力 prefix は未使用のパスを指定する。

```bash
PLASMASIM_EXECUTABLE=./build-pcg/plasmasim \
  bash scripts/check_geometry_kudpc.sh gr20001c runs/geometry_validation_new
```

この controller は環境・queue を確認し、各実行を独立した `tssrun` に渡す。
前処理は `-t 0:10:00 --rsc p=1:t=1:c=1`、MPI はそれぞれ
`-t 0:10:00 --rsc p=1:t=1:c=1` / `p=2:t=2:c=2` / `p=4:t=2:c=2`、
比較は `-t 0:05:00 --rsc p=1:t=1:c=1` を使う。すべて exit code 0。
最終の前処理単独確認は次のコマンドで実施した。

```bash
source scripts/kudpc_env.sh
tssrun -p gr20001c -t 0:10:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd /LARGE0/gr20001/b36291/Github/plasmasim && .venv/bin/python -m unittest discover -s tests -p test_geometry.py -v'
```

形状の契約・未対応範囲は [geometry.md](geometry.md) を参照。
