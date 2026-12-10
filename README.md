# wakepost — 電磁場シミュレーションの wake 後処理

電磁場コードが出力した wake を読み、ガウス分布バンチで重み付けして loss factor と dipolar / quadrupolar kick factor を求めます。複数のケース(形状)をまとめて計算し、基準のケースとの差 [%] も出します。PyHEADTAIL などのトラッキングコード用の wake ファイル(pseudo-Green 関数)も書き出せます。

対応しているコード: **GdfidL**、**ECHO3D**、**CST**(Wakefield Solver)、**ImpedanceWake2D (IW2D)**

## 構成

```
wakepost/
  factors.py    # コード共通: バンチとの積分、loss / kick factor、参照の差し引き、比較表・CSV・図
  gdfidl.py     # GdfidL: run.gdf と scratch ファイルの読み取り、1/2 補正や非対称の判断
  echo3d.py     # ECHO3D: input.txt と wake3Dindirect.bin(または書き出し済み wake*.txt)の読み取り
  cst.py        # CST: wake*.txt の読み取り、ヘッダからオフセットを読む
  iw2d.py       # IW2D: Green 関数の読み取りとガウス分布との畳み込み
  cli.py        # コマンド (wakepost gdfidl|echo3d|cst|iw2d ...)
examples/
  gd_process.ipynb     # GdfidL
  ec3_process.ipynb    # ECHO3D
  cst_process.ipynb    # CST
  iw2_process.ipynb    # IW2D
```

新しいコードに対応するときは、`echo3d.py` のような読み取り用のモジュールを追加し、計算は `factors.py` の関数を使います。各モジュールは `is_case(path)` と `analyse_case(path, sigma)` を持ち、`analyse_case` は5成分 (`z`、`Dx`、`Dy`、`Qx`、`Qy`) の結果を返します。

## インストール

必要なもの: Python 3.8 以上、numpy。図を出すときは matplotlib。ノートブックを使うときは pandas と jupyter。

```bash
git clone <repository URL> wakepost
cd wakepost
pip install -e .            # numpy のみ
pip install -e ".[plot]"    # 図も出す場合
```

インストールしなくても、リポジトリの直下で `python -m wakepost ...` とすれば実行できます。

使い方は2通りあり、中身の計算は同じです。

- **コマンド**: `wakepost <コード> ...`(または `python -m wakepost <コード> ...`)。`wakepost <コード> --help` でオプションの一覧が出ます。
- **ノートブック**: `examples/` の各ノートブック(図を見ながら調べるとき向け)

## 共通の約束

- **単位**: s は m(出力の pseudo-Green 関数だけは時間 ns)、縦方向の wake は V/pC、横方向は V/pC/m。
- **factor の定義**: k = −Σ λ(s) W(s) Δs(λ は σz のガウス分布)。元のノートブックと同じです。
- **符号**: 各コードの出力に下表の係数をかけ、上の定義で元のノートブックと同じ値になるようにしています。β = 1 では ∂W<sub>x</sub>/∂x + ∂W<sub>y</sub>/∂y = 0 なので、どのコードでも k<sub>x,Q</sub> ≈ −k<sub>y,Q</sub> になります。

| コード | 読むファイル | s の単位 | wake の単位 | 符号 (z / 横方向) | オフセットの規格化 |
|---|---|---|---|---|---|
| GdfidL | `scratch.{Wq,WX,WY}_AT_XY.*` | m | V/As | +1 / +1 | run.gdf と subtitle から読む |
| ECHO3D(生データ) | `<run>/Results/input.txt`、`wake3Dindirect.bin` | Units(mm) | V/pC | +1 / −1 | input.txt のビーム位置から |
| ECHO3D(書き出し済み) | `wake/wake{z,Dx,Dy,Qx,Qy}.txt` | cm | V/pC、V/pC/m | +1 / −1 | 規格化済み |
| CST | `wake{z,Dx,Dy,Qx,Qy}.txt` | mm | V/pC | +1 / +1 | ヘッダの `xp`/`xs`/`yp`/`ys` から読む |
| IW2D | `W{long,xdip,ydip,xquad,yquad}W*_precise.dat` | m | V/C、V/(C m) | −1 / −1 | 不要(多重極ごとの出力) |

IW2D の元のノートブックでは水平 quadrupolar だけ符号をさらに反転していました(`Qx_rev = -1`)。wakepost ではこれをやめたので、IW2D の k<sub>x,Q</sub> は元のノートブックと符号が逆になります(例: HR_10 で +13.75 → −13.75)。

### σz と pseudo-Green 関数

- **GdfidL・ECHO3D・CST**: これらは有限長のバンチが作る wake potential を計算しているので、その計算で使った σz でしか評価できません。GdfidL は run.gdf から、ECHO3D は input.txt の `BunchSigma` から読みます(`--sigma` を指定した場合は一致するかを確認し、違えばエラー)。CST と、input.txt のない ECHO3D の書き出し済みデータは、`--sigma` で計算時の σz を指定します。
- **IW2D**: 点電荷の wake(Green 関数)なので、`--sigma` に指定した σz のガウス分布と畳み込みます。
- **pseudo-Green 関数**(`--pseudo-green`): トラッキングコードに入れる wake を `pseudo_green/<ケース>/{z,Dx,Dy,Qx,Qy}.txt` に書き出します(1列目 時間 [ns]、2列目 V/pC または V/pC/m、タブ区切り。元のノートブックの `out/*.txt` と同じ形式)。IW2D は畳み込んだもの、その他のコードは**計算したときの σz の wake そのもの**です。より短い σz の wake は作れないので、例えば σz = 0.5 mm 用のファイルが必要なら、元の計算を σz = 0.5 mm(またはそれ以下)で行ってください。

## ECHO3D・CST・IW2D

ケースごとに1フォルダです。フォルダを並べて指定するか、ケースのフォルダが入った親フォルダを指定します。表の行の名前はフォルダ名、差 [%] の基準は最初のケース(`-r` で変更)です。

```bash
wakepost echo3d my_echo_case/ -o out --plot                  # 生データ: σz などは input.txt から
wakepost echo3d my_echo_case/ --check                        # 各計算(run)を何に使うかだけ表示
wakepost echo3d ec3_tpg_220214 ec3_tpi_220209 -s 0.5e-3 -o out   # 書き出し済み wake*.txt
wakepost cst    cst_runs/ -s 0.5e-3 -o out                   # cst_runs/ の中のケースをすべて
wakepost iw2d   HR_10 -s 0.5e-3 -o out --pseudo-green         # σz = 0.5 mm に畳み込み
wakepost iw2d   HR_10 -s 6e-3 --element-length 2.5 -o out6mm  # 長さ 2.5 m の部品、σz = 6 mm
```

| オプション | 意味 |
|---|---|
| `CASE ...` | ケースのフォルダ、またはケースのフォルダが入ったフォルダ |
| `-s`, `--sigma` | σz [m]。CST・IW2D は必須(CST は計算時の値、IW2D は畳み込みに使う値)。ECHO3D は input.txt があれば不要 |
| `--axis-run`(ECHO3D のみ) | フルモデルで縦方向・quadrupolar に使う計算(run)のフォルダ名 |
| `--check`(ECHO3D のみ) | 各計算(run)を何に使うかを表示して終了 |
| `-r`, `--reference` | 差 [%] の基準にするケース(既定: 最初のケース) |
| `-o`, `--outdir` | 出力先(既定: カレントフォルダ) |
| `--plot` | `wakes.png` も出力 |
| `--pseudo-green` | pseudo-Green 関数のファイルも出力 |
| `--no-wake-csv` | `wake_<ケース>.csv` を出力しない |
| `--element-length`(IW2D のみ) | 部品の実際の長さ [m]。入力ファイル `InputData*.dat` の `Impedance Length in m` を読み、wake に「部品の長さ / Impedance Length」をかける |
| `--length`(IW2D のみ) | 入力ファイルがない場合に使う、wake にかける倍率そのもの(既定 1)。`--element-length` とは同時に使えない |

出力は GdfidL と同じく `loss_kick_factors.csv` と `wake_<ケース>.csv` です。書き出し済みの ECHO3D データで `wake/` に ECHO3D 自身の loss / kick factor がある場合は、確認用に `k_*_code` 列として並べます。

各コードの細かい点:

- **ECHO3D(生データ)**: ケースのフォルダの下に計算(run)ごとのフォルダを置きます(例: `case/dy0/`、`case/dy1/`、`case/long/`)。各 run の `Results/input.txt` と `Results/wake3Dindirect.bin` を読み、ECHO3D 付属の Python 後処理(`PP_CreateTransverseWake`、`PP_LongitudinalWake`、`PP_TransQuadWake`、`PP_TransDipoleWakeY`)と同じ計算をします。
  - **軸**: ECHO3D の (x, y, z) を wakepost の (z, y, x) に読み替えます(ECHO3D の y が垂直、z が水平)。
  - **run の使い道は境界条件とビーム位置から決めます**(フォルダ名は使いません):
    - ビームが electric 境界の上にある run → 場がない(wake が 0)ので使わない
    - 対称モデル: 対称面(計算領域の端)が electric で、ビームがそこから少しずれている run → その方向の dipolar(`PP_TransDipoleWakeY` の `mydir0 = '-'` と同じ式)。「少し」は領域の大きさの 5 % 以内
    - 対称面が magnetic でビームがその上にある run、または対称面のない run → 縦方向と quadrupolar(「軸の run」)
    - フルモデル(対称面なし、外側は electric): ビームを一方向だけずらした run と軸の run の差を、ずらした量で割って dipolar(`mydir0` に軸の run を指定した場合と同じ式)。軸の run は、ビームが y = z = 0 に一番近いもの。違う場合は `--axis-run` で指定
  - どの run からも求められない成分は「なし」(NaN)と表示します。`--check` でどの run を何に使ったかが分かります。
  - 水平方向(ECHO3D の z)の dipolar は、付属スクリプトにある y 方向の式を z 方向に置き換えたものです。
- **ECHO3D(書き出し済み)**: `CASE/wake/wake{z,Dx,Dy,Qx,Qy}.txt`(なければ `CASE/` 直下)を読みます。`CASE/` か `CASE/Results/` に input.txt があれば σz をそこから読みます。
- **CST**: ファイル名の大文字・小文字は区別しません(`wakeZ.txt` も `wakez.txt` も可)。オフセットは各ファイルのヘッダ `#Parameters = {xp=...; xs=...; yp=...; ys=...}` のうち、その方向でゼロでない方の値(mm)で割ります。ゼロでない値が1つでない場合はエラーにします。1/2 補正はしません。
- **IW2D**: `*_precise.dat` を優先し、なければ `_precise` なしの `.dat`、さらに `data/wake*.txt` を読みます。欠損値 (NaN) は線形補間します。IW2D の wake は入力ファイルの `Impedance Length in m` の長さ分なので、部品の長さ分にするには `--element-length` を使います(読み取った長さとかけた倍率は画面に表示します)。

## GdfidL

### フォルダ構成

```
ROOT/
├── baseline/
│   ├── x0y0/        run.gdf, scratch.Wq_AT_XY.0001, scratch.WX_AT_XY.0001, scratch.WY_AT_XY.0001, cst_files/
│   ├── x0.5y0/      run.gdf, scratch.WX_AT_XY.0001, ...
│   ├── x0y0.5/      run.gdf, scratch.WY_AT_XY.0001, ...
│   ├── x0y0_Cu/     (resistive wall 込みの計算。なければ PEC だけを計算)
│   ├── x0.5y0_Cu/
│   └── x0y0.5_Cu/
├── circular29mm/
│   └── ...
└── racetrack29mm/
    └── ...
```

| フォルダ | driving particle | 証人位置 | 得られる量 |
|---|---|---|---|
| `x0y0` | 軸上 | (0,0)、(x<sub>w</sub>,0)、(0,y<sub>w</sub>) | 縦方向 wake、水平・垂直の quadrupolar wake |
| `x0.5y0` | x 方向にオフセット | (0,0) | 水平の dipolar wake |
| `x0y0.5` | y 方向にオフセット | (0,0) | 垂直の dipolar wake |

`x0y0` フォルダを持つサブフォルダを形状として自動で見つけます。フォルダ名を変えたいときは、`wakepost/gdfidl.py` の `FOLDERS` を書き換えてください。

### コマンドの使い方

`wakepost` をインストールしていない場合は、`wakepost` の代わりにリポジトリの直下で `python -m wakepost` と書きます。

```bash
# 読み取った計算条件だけを確認する(計算はしない)
wakepost gdfidl ROOT --check

# 全形状・全壁条件を計算し、out/ に CSV と図を書き出す
wakepost gdfidl ROOT -o out --plot

# 形状と壁条件を絞る
wakepost gdfidl ROOT -g baseline racetrack29mm -w PEC

# 非対称な構造(参照 wake を差し引く)
wakepost gdfidl ROOT --asym-x myGeometry
```

| オプション | 意味 | 既定値 |
|---|---|---|
| `ROOT` | 形状ごとのサブフォルダが入ったフォルダ | (必須) |
| `-g`, `--geometries` | 比較する形状 | `x0y0` を持つ全サブフォルダ |
| `-w`, `--walls` | `PEC`、`Cu` | PEC。全形状に `_Cu` フォルダがあれば Cu も |
| `-r`, `--reference` | 差 [%] の基準にする形状 | `baseline`(なければ最初の形状) |
| `-o`, `--outdir` | 出力先フォルダ | カレントフォルダ |
| `--check` | 計算条件の一覧だけを表示して終了 | — |
| `--plot` | `wakes_PEC.png`、`wakes_Cu.png` も出力 | 出力しない |
| `--no-wake-csv` | wake の CSV を出力しない | 出力する |
| `--pseudo-green` | `pseudo_green/<形状>_<壁>/` に pseudo-Green 関数を出力(計算時の σz) | 出力しない |
| `--asym-x` / `--asym-y` | その形状を x(y)方向に非対称として扱う | CalcBox から推定 |
| `--sym-x` / `--sym-y` | その形状を x(y)方向に対称として扱う | CalcBox から推定 |

#### 出力

- 画面: 各 run.gdf から読み取った計算条件の一覧と、loss / kick factor の表(括弧内は基準形状との差)
- `loss_kick_factors.csv`: 形状 × 壁条件ごとの値

| 列 | 内容 | 単位 |
|---|---|---|
| `k_z` | loss factor | V/pC |
| `k_Qx`, `k_Qy` | 水平・垂直の quadrupolar kick factor | V/pC/m |
| `k_Dx`, `k_Dy` | 水平・垂直の dipolar kick factor | V/pC/m |
| `k_z_gdfidl` | GdfidL 自身が出力した loss factor(確認用) | V/pC |
| `ref_subtracted_x`, `_y` | 参照 wake を差し引いたか | — |
| `k_*_vs_<基準>_%` | 基準形状(同じ壁条件)からの変化 | % |

- `wake_<形状>_<壁>.csv`: s [m] と5成分の wake(縦は V/pC、横は V/pC/m)
- `wakes_<壁>.png`(`--plot` 指定時)

### 自動で読み取るもの

旧版のノートブックで手入力していた設定(`cx_list`、`xsym_list`、`Qx_rev`、`skiprows` / `nrows` など)は不要です。

| 項目 | 読み取り元 |
|---|---|
| バンチ長 σ<sub>z</sub> | `run.gdf` の `-lcharge` の `sigma`(`define(B_LEN, ...)` も解決) |
| ソース位置 x<sub>0</sub>, y<sub>0</sub> | `run.gdf` の `xposition`、`yposition` |
| 証人位置 | scratch ファイルの subtitle `(x,y)=(...)`(後処理の `wxatxy` / `wyatxy`) |
| 1/2 補正の要否 | `run.gdf` の `cxlow`(`cylow`)と `pxlow`(`pylow`) |
| 背景材質の導電率 | `run.gdf` の `kappa` |
| データ行 | scratch ファイルの `BEGIN_DATA` 〜 `BEGIN_CHARGE` / `END_DATA` の間 |
| 対称性の推定 | `cst_files/parameters.inc` の CalcBox が ± 対称か |

`--check` で、これらが意図どおり読めているかを計算前に確認できます。

### 計算の内容

- 単位: GdfidL の wake [V/As] × 10<sup>−12</sup> → V/pC
- loss / kick factor: k = −Σ λ(s) W(s) Δs(λ は σ<sub>z</sub> のガウス分布。旧ノートブックと同じ符号の定義)
- quadrupolar: `x0y0` の計算で、証人位置のオフセットで割る
- dipolar: ソース位置のオフセットで割る。証人は軸上 (0,0) に置くこと
- **1/2 補正**: dipolar の計算で、オフセット方向の対称面(x = 0 または y = 0)を `electric` にして 1/4 モデルで計算した場合(`pxlow = 0*...` かつ `cxlow = electric`)。鏡像電荷で wake が2倍になるので、自動で 1/2 にします。1/2 モデル(`pxlow = 1.1*...`)では補正しません。
- **非対称構造**: 軸上の driving particle(`x0y0`)で証人位置 (0,0) に出る wake を参照として、quadrupolar / dipolar の wake から差し引きます(旧ノートブックの `wakex_ref` / `wakey_ref` と同じ)。
  - 参照曲線はファイル番号ではなく、subtitle の証人位置 (0,0) で探します。`x0y0` の後処理に `wxatxy=(0.,0.)`(y なら `wyatxy=(0.,0.)`)を入れておいてください。
  - 非対称と指定したのに、その方向を対称面で切ったモデル(`pxlow = 0*...`)だった場合は、エラーで止まります。

### 注意

- **σ<sub>z</sub>**: 計算したバンチ長で評価します。別のバンチ長の値が必要なら、その σ<sub>z</sub> で計算し直してください(関数 `wakepost.gdfidl.analyse(..., sigma_eval=...)` で長い方へ換算することはできますが、コマンドからは使いません)。
- **GdfidL の loss factor との差**: `k_z_gdfidl` はこちらの `k_z` より数 % 小さく出ることがあります。wake とバンチの s のずれ(1メッシュ程度)によるもので、メッシュが同じなら形状間の比較には影響しません。
- **dipolar の証人位置**: (0,0) 以外だと quadrupolar 成分が混ざります。その場合は警告を出します。

### ノートブックから使う

`examples/gd_process.ipynb` を開き、冒頭のセルで `ROOT`(既定は `../results`)、`GEOMETRIES`、`WALLS`、`ASYM` を設定して上から実行します。Python から直接使う場合の主な関数:

```python
from wakepost import gdfidl
r = gdfidl.analyse_geometry("ROOT/baseline", cu=False)        # 5成分をまとめて計算
r["Qx"]["factor"], r["Qx"]["s"], r["Qx"]["w"]                  # kick factor、s [m]、wake [V/pC/m]
rows, wakes = gdfidl.compare("ROOT", ["baseline", "racetrack29mm"], ["PEC", "Cu"], "baseline")
gdfidl.read_run("ROOT/baseline/x0.5y0")                        # run.gdf から読んだ条件
```

## リポジトリに入れないもの

`.gitignore` で、シミュレーションの結果(`results/`、`scratch.*`、IW2D の `*.dat` など)と、wakepost が書き出すファイル(`out/`、`pseudo_green/`、`loss_kick_factors.csv`、`wake_*.csv`、`wakes*.png`)を除外しています。
