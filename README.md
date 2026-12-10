# gd_wake — GdfidL の wake から loss / kick factor を出すツール

GdfidL の計算結果 (`scratch.*`) から wake potential を読み、ガウス分布バンチで重み付けして loss factor と dipolar / quadrupolar kick factor を求めます。複数の形状をまとめて計算し、基準の形状との差 [%] も出します。

使い方は2通りあり、中身の計算は同じです。

- **コマンド**: `python gd_wake.py ...` でターミナルから実行する
- **ノートブック**: `gd_process.ipynb` から `import gd_wake` して使う(図を見ながら調べるとき向け)

必要なもの: Python 3.8 以上、numpy。図を出すときは matplotlib。ノートブックを使うときは pandas。

## フォルダ構成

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

`x0y0` フォルダを持つサブフォルダを形状として自動で見つけます。フォルダ名を変えたいときは、`gd_wake.py` の `FOLDERS` を書き換えてください。

## コマンドの使い方

```bash
# 読み取った計算条件だけを確認する(計算はしない)
python gd_wake.py ROOT --check

# 全形状・全壁条件を計算し、out/ に CSV と図を書き出す
python gd_wake.py ROOT -o out --plot

# 形状と壁条件を絞る
python gd_wake.py ROOT -g baseline racetrack29mm -w PEC

# 非対称な構造(参照 wake を差し引く)
python gd_wake.py ROOT --asym-x myGeometry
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
| `--asym-x` / `--asym-y` | その形状を x(y)方向に非対称として扱う | CalcBox から推定 |
| `--sym-x` / `--sym-y` | その形状を x(y)方向に対称として扱う | CalcBox から推定 |

### 出力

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

## 自動で読み取るもの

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

## 計算の内容

- 単位: GdfidL の wake [V/As] × 10<sup>−12</sup> → V/pC
- loss / kick factor: k = −Σ λ(s) W(s) Δs(λ は σ<sub>z</sub> のガウス分布。旧ノートブックと同じ符号の定義)
- quadrupolar: `x0y0` の計算で、証人位置のオフセットで割る
- dipolar: ソース位置のオフセットで割る。証人は軸上 (0,0) に置くこと
- **1/2 補正**: dipolar の計算で、オフセット方向の対称面(x = 0 または y = 0)を `electric` にして 1/4 モデルで計算した場合(`pxlow = 0*...` かつ `cxlow = electric`)。鏡像電荷で wake が2倍になるので、自動で 1/2 にします。1/2 モデル(`pxlow = 1.1*...`)では補正しません。
- **非対称構造**: 軸上の driving particle(`x0y0`)で証人位置 (0,0) に出る wake を参照として、quadrupolar / dipolar の wake から差し引きます(旧ノートブックの `wakex_ref` / `wakey_ref` と同じ)。
  - 参照曲線はファイル番号ではなく、subtitle の証人位置 (0,0) で探します。`x0y0` の後処理に `wxatxy=(0.,0.)`(y なら `wyatxy=(0.,0.)`)を入れておいてください。
  - 非対称と指定したのに、その方向を対称面で切ったモデル(`pxlow = 0*...`)だった場合は、エラーで止まります。

## 注意

- **σ<sub>z</sub>**: 計算したバンチ長で評価します。別のバンチ長の値が必要なら、その σ<sub>z</sub> で計算し直してください(関数 `analyse(..., sigma_eval=...)` で長い方へ換算することはできますが、コマンドからは使いません)。
- **GdfidL の loss factor との差**: `k_z_gdfidl` はこちらの `k_z` より数 % 小さく出ることがあります。wake とバンチの s のずれ(1メッシュ程度)によるもので、メッシュが同じなら形状間の比較には影響しません。
- **dipolar の証人位置**: (0,0) 以外だと quadrupolar 成分が混ざります。その場合は警告を出します。

## ノートブックから使う

`gd_wake.py` と `gd_process.ipynb` を同じフォルダに置き、冒頭のセルで `ROOT`、`GEOMETRIES`、`WALLS`、`ASYM` を設定して上から実行します。主な関数:

```python
import gd_wake
r = gd_wake.analyse_geometry("ROOT/baseline", cu=False)       # 5成分をまとめて計算
r["Qx"]["factor"], r["Qx"]["s"], r["Qx"]["w"]                  # kick factor、s [m]、wake [V/pC/m]
rows, wakes = gd_wake.compare("ROOT", ["baseline", "racetrack29mm"], ["PEC", "Cu"], "baseline")
gd_wake.read_run("ROOT/baseline/x0.5y0")                       # run.gdf から読んだ条件
```
