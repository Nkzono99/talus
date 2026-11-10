# 形状とメッシュ

形状・物理条件は同じケース TOML に統合した。
入力キー、部品の配置・回転・物理単位、Kuhn/Gmsh の選択と cache は
[ケース設定](cases.md#mesh-の共通スキーマ) を参照。
旧 `[[objects]]` / `[[features]]` / `[ground]` の独立入力は `[[mesh.parts]]` に移行した。
`cases/geometry/*.toml` は新しい完全な case schema の mesh 例である。

```bash
plasmasimx mesh cases/geometry/objects.toml
plasmasim cases/geometry/objects.toml -o runs/objects
# 地形の矩形形状は事前生成不要
plasmasim cases/geometry/terrain_cavity.toml -o runs/cavity
```

`make_geometry.py` / `make_terrain.py` の直接呼出しも同じケースファイルを読む。
生成は原子的に出力を置換し、形状・体積・品質の検査失敗で既存ファイルを壊さない。
Gmsh cache の生成は MPI job の前に一度だけ行う。

体積タグは 1=plasma、2=dielectric。誘電体界面は共通 tag 30。
外部面は固定電位10/11、wall20、open50。周期面は幾何対応から接続する。
浮遊導体の内部は穴とし、名前から割り当てられた非予約タグを使う。
OBJ は閉じた面で、辺の共有、面の向き、自己交差、重複・接触・入れ子を検査する。
誘電体と plasma は節点を共有する conforming な線形四面体 mesh が必要。

Kuhn は六つの順列で各直方体を分割する。対向する周期面の対角線が一致する。
C++ rank-0 生成と Python generator の節点・tet・物質・タグの同一性を regression test で確認する。
