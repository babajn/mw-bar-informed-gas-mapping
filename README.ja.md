# 天の川銀河の運動学的距離マッピング

[English](README.md) | 日本語

このリポジトリには、Jupyter ノートブックとコマンドラインで実行する次の3つの処理が含まれています。

- 観測された CO から分子ガスのマップを作る。
- シミュレーションを使って運動学的距離(KD)の誤差を測る。
- 銀河系の棒構造のモデルを平均して、棒構造を考慮した運動学的距離(BIKD)のマップを作る。

これとは別の [H I の処理](#exploratory-hi) では、同じ距離推定法を LAB の 21 cm 観測に当てはめます。どの処理も、図の PDF と PNG、数値配列の NPZ、設定・入力パス・ソフトウェアのバージョンを記録した JSON を出力します。
[掲載図との対応](#published-figures)

> この日本語版は英語版 [README.md](README.md) の翻訳です。内容が食い違う場合は英語版を正とします。

## 1. ノートブックを選ぶ

| やりたいこと | ノートブック | 別途入手が必要な入力 |
| --- | --- | --- |
| 観測された CO と回転曲線から、分子ガスの face-on マップを作る | [Milky Way molecular gas map from CO kinematic distances](notebooks/observed_co_kd_map.ipynb) | 全銀河の CO キューブ(展開後 1.37 GB) |
| シミュレーションの粒子の真の位置と比べて、距離の誤差を測る(face-on マップと経度–速度空間) | [Axisymmetric kinematic-distance errors in the Galactic plane and longitude–velocity space](notebooks/axisymmetric_kd_distance_errors_lv.ipynb) | 高分解能の ASURA ガススナップショット1つ(展開後 1.30 GB) |
| CO の BIKD マップと動径分布を作り、マップをメーザー視差による渦状腕と比較する | [Model-averaged bar-informed kinematic-distance map](notebooks/bikd_co_map.ipynb) | 全銀河の CO キューブと ASURA ガススナップショット30個(展開後 合計 14.57 GB) |
| 原子水素の BIKD マップを試験的に作る | [Milky Way atomic hydrogen map from bar-informed kinematic distances](notebooks/bikd_hi_map.ipynb) | LAB の `lab2.fit` キューブと、上と同じスナップショット30個 |
| 分子水素と原子水素を、文献の動径分布と比べる | [Compare molecular and atomic hydrogen in the Milky Way](notebooks/bikd_compare_co_hi.ipynb) | CO と H I の BIKD ノートブックが保存した NPZ と JSON |

2つの回転曲線の表は [rotation_curves/](rotation_curves/) に、GC20 ポテンシャルのファイルは [potentials/](potentials/) に入っています。[入力マニフェスト](inputs.sha256.json) には、各入力の想定パス・バイト数・SHA-256 ダイジェストが載っています。モデルとポテンシャルのソフトウェアを使う場合は、次を引用してください。
[Baba (2025)](https://doi.org/10.3847/1538-4357/adf2a3) ·
[AGAMA](https://doi.org/10.1093/mnras/sty2672)

### 観測天体の距離と誤差の分布を求める

銀経は度で、視線速度は LSR 基準の km/s で指定します。コマンドは、リポジトリのルートで、このプロジェクトの Python 環境を使って実行します。

```sh
# Error distribution for a distance adopted in an observational catalogue.
python -m mw_kd.distance_query kd --l-deg -27 --v-lsr-kms -77.5 \
  --d-kd-kpc 9.85 --output outputs/source_kd.json

# Use the far solution of the calibration rotation curve at a measured latitude.
python -m mw_kd.distance_query kd --l-deg -27 --b-deg 0.5 --v-lsr-kms -77.5 \
  --branch far --output outputs/source_kd_far.json

# Distance posterior using the CO or H I notebook's model settings.
python -m mw_kd.distance_query bikd --tracer co --l-deg 12 --v-lsr-kms 85 \
  --snapshot-root data/snapshots --workers 4 --output outputs/source_bikd_co.json
python -m mw_kd.distance_query bikd --tracer hi --l-deg 12 --v-lsr-kms 85 \
  --snapshot-root data/snapshots --workers 4 --output outputs/source_bikd_hi.json
```

**KD の誤差**
- **参照データ:** [同梱の参照データ](reference_distributions/fig5_kd_lookup.npz) には、Baba (2026a) Fig. 5 のシミュレーションから求めた、真の距離の分布が入っています。経度と速度を $1^\circ \times 5$ km/s のビンに分け、ビンごとに SPH 粒子の質量で数えたものです。
- **選んだガス:** $|b|<1^\circ$ と、元のガスの選択条件($|z|<0.1$ kpc を含む)を使っています。
- **範囲:** $-60.5^\circ\leq\ell<60.5^\circ$、$-350\leq v_{\rm LSR}<350$ km/s です。既定では、粒子が30個以上あるビンだけを使います。
- **回転曲線:** 参照データに含まれているので、標準の Python の依存パッケージだけで問い合わせられます(AGAMA は不要です)。
- **別の計算の参照データ:** [経度–速度のノートブック](notebooks/axisymmetric_kd_distance_errors_lv.ipynb) が出力する NPZ を `--lookup` で指定すると、その計算を使って問い合わせられます。

**KD の誤差の出力(JSON)**
- **区間ごとの値:** 採用した $d_{\rm KD}$ について、真の距離の区間と、それに対応する次の区間、各区間の確率(合計は1)が入ります。
  - 符号付きの誤差 $d_{\rm KD}-d_{\rm true}$(kpc)
  - 相対誤差 $(d_{\rm KD}-d_{\rm true})/d_{\rm true}$
- **パーセンタイル:** 16、50、84パーセンタイルは、各区間の中で真の距離が一様だとして計算し、そのあと誤差に変換します。
- **`null`:** 相対誤差の区間の上端が `null` のときは、上限がないことを表します。
- **距離の指定:** カタログの距離(`--d-kd-kpc`)か、円運動の解(`--branch near` または `--branch far`)のどちらかを明示してください。
  - `--branch` は、円運動の解が2つある場合にだけ使えます。銀緯を省略すると $b=0^\circ$ で解を計算します。
  - 近い解と遠い解のどちらを選んでも、同じ銀緯範囲で集計した同じ真の距離の分布を変換します。
- **確率の意味:** 確率は、選んだシミュレーションのガスの質量の割合です。

**BIKD の距離**
- **問い合わせの節:** BIKD の2つのノートブックには、それぞれのモデル設定で、1点の距離を問い合わせる節があります。
- **使うモデル:** Fig. 8(c) の30個のシミュレーションスナップショットを使い、150モデルの正規化した事後分布を等しい重みで平均します。必要なのはシミュレーションと、天体の座標・速度だけです(観測キューブは不要です)。
- **銀緯:** 省略すると銀河面上で評価します。$|b|<1^\circ$ の銀緯を与えると、同じ平面の速度場を、その視線方向に射影します。
- **出力:** `distance_kpc`、`distance_edges_kpc`、`probability_per_bin` が入ります。ビンの幅で割ると、kpc$^{-1}$ 単位の確率密度になります。
- **円運動への切り替えの記録:**
  - `fallback_model_fraction` は、視線全体で円運動に切り替えたモデルの割合です。
  - `fallback_probability` は、円運動で評価した距離に割り当てられた事後確率です。
- **モデルの記録:** `model_parameters` には、各モデルの棒のパターン速度(km/s/kpc)、棒の角度(度)、スナップショットの時刻(Myr)が入ります。
- **設定:** コマンドは、対応するノートブックの既定のプリセットを使います。別のプリセットは `--config` で指定します。

[CO のノートブック](notebooks/bikd_co_map.ipynb) · [H I のノートブック](notebooks/bikd_hi_map.ipynb)

**カタログをまとめて処理する場合**
- `mw_kd.kd_error_query.KDErrorLookup(path).query(...)` は、一度読み込んだ KD の参照データを使い回します。
- `mw_kd.bikd_distance_query.query(...)` には、経度、LSR 速度、銀緯を(ブロードキャストできる)配列で渡せます。結果の確率の配列は、最後の軸が距離になります。

## 2. 入力を入手して配置する

リポジトリを clone するか、GitHub からソースの ZIP をダウンロードして展開してください。以下の例は、この README があるディレクトリで実行します。コマンドは Linux または macOS のシェル用です。

観測 CO の KD マップと BIKD マップでは、どちらもモーメントマスク済みの **Full Galaxy Cube** を使います。ダウンロードして `data/COGAL_all_mom.fits` に展開してください。
[COGAL_all_mom.fits.gz をダウンロード](https://lweb.cfa.harvard.edu/rtdc/CO/download/COGAL_all_mom.fits.gz) ·
[Dame らのサーベイのページ](https://lweb.cfa.harvard.edu/rtdc/CO/CompositeSurveys/)

```sh
mkdir -p data
curl --fail --location https://lweb.cfa.harvard.edu/rtdc/CO/download/COGAL_all_mom.fits.gz \
  --output data/COGAL_all_mom.fits.gz
gzip -dk data/COGAL_all_mom.fits.gz
```

軸対称 KD の誤差解析と BIKD のアンサンブルでは、下の ASURA ガススナップショットのアーカイブを使います。アーカイブと `SHA256SUMS` は [シミュレーションデータのリリース](https://github.com/babajn/mw-bar-informed-gas-mapping/releases/tag/simulation-data-v1.0.0) からダウンロードしてください。アーカイブが入手できない場合は、論文の著者に必要なデータを依頼してください。その際は、使うノートブックの名前とこのリポジトリへのリンクを添えてください。
[著者(Junichi Baba)への問い合わせ](mailto:junichi.baba@sci.kagoshima-u.ac.jp)

BIKD のアーカイブは1ファイルにスナップショット1つなので、必要なパターン速度と時刻の分だけダウンロードできます。KD 誤差解析用のスナップショットは1つで大きいため、1つの gzip 圧縮 tar アーカイブを3つに分けて置いています。

| 解析 | ダウンロード元のファイル | ダウンロードサイズ |
| --- | --- | --- |
| 軸対称 KD の距離誤差 | `fig5-snapshot.tar.gz.part-00` 〜 `part-02` | 合計 0.57 GB |
| BIKD アンサンブル | `fig8c-omega-<OMEGA>-id<ID>.tar.gz`(30 ファイル) | 各 0.16 GB、合計 4.8 GB |
| アーカイブのチェックサム | `SHA256SUMS` | 3 KB |

BIKD のファイル名の `<OMEGA>` はパターン速度で、`32.5`、`35.0`、`37.5`、`40.0`、`42.5` km/s/kpc のいずれかです。`<ID>` はスナップショットの番号で、`0201`、`0221`、`0241`、`0261`、`0281`、`0301` のいずれかです。

軸対称 KD 誤差解析用の3つのパートをダウンロードするには、リポジトリのルートで次を実行します。

```sh
(
  set -e
  mkdir -p data
  cd data
  base=https://github.com/babajn/mw-bar-informed-gas-mapping/releases/download/simulation-data-v1.0.0
  for part in 00 01 02; do
    curl --fail --location -O "$base/fig5-snapshot.tar.gz.part-$part"
  done
  curl --fail --location -O "$base/SHA256SUMS"
)
```

BIKD のスナップショット30個をすべてダウンロードするには、次を実行します。

```sh
(
  set -e
  mkdir -p data
  cd data
  base=https://github.com/babajn/mw-bar-informed-gas-mapping/releases/download/simulation-data-v1.0.0
  for omega in 32.5 35.0 37.5 40.0 42.5; do
    for id in 0201 0221 0241 0261 0281 0301; do
      curl --fail --location -O "$base/fig8c-omega-$omega-id$id.tar.gz"
    done
  done
  curl --fail --location -O "$base/SHA256SUMS"
)
```

一部だけを取得する場合は、この例のパターン速度とスナップショット番号の並びを書き換えてください。

```sh
(
  set -e
  mkdir -p data
  cd data
  base=https://github.com/babajn/mw-bar-informed-gas-mapping/releases/download/simulation-data-v1.0.0
  for omega in 37.5; do
    for id in 0201 0241; do
      curl --fail --location -O "$base/fig8c-omega-$omega-id$id.tar.gz"
    done
  done
  curl --fail --location -O "$base/SHA256SUMS"
)
```

ファイルと `SHA256SUMS` は `data/` に保存してください。展開する前に、ダウンロードしたファイルをすべて照合します。お使いのシステムに合ったコマンドを使ってください。`--ignore-missing` は、ダウンロードしていないファイルの行を飛ばすオプションです。

```sh
(cd data && sha256sum --ignore-missing -c SHA256SUMS)   # Linux
(cd data && shasum -a 256 --ignore-missing -c SHA256SUMS)   # macOS
```

展開したファイルは、ノートブックの入力確認でリポジトリの [入力マニフェスト](inputs.sha256.json) と照合されます。

```sh
mkdir -p data/snapshots

# Axisymmetric KD distance errors: join the three parts and extract
cat data/fig5-snapshot.tar.gz.part-0[0-2] | tar -xzf - -C data/snapshots

# BIKD model ensemble map
for archive in data/fig8c-omega-*.tar.gz; do
  tar -xzf "$archive" -C data/snapshots
done
```

スナップショットのルートは、`out_runGK_*` ディレクトリの親ディレクトリです。個々のファイルをコピーしたりリンクしたりするときは、これらのディレクトリ名とその下の `out/` サブディレクトリを保ってください。下の例は、KD 誤差解析で使うスナップショットと、BIKD アンサンブルの30個のうちの1つを示しています。

```text
data/
├── COGAL_all_mom.fits
└── snapshots/
    ├── out_runGK_sg_B25LightE19GC20_smbh_hr/out/MilkyWayGasPA25FileID0251.dat
    └── out_runGK_B25LightE19GC20_smbh_Wp32.5/out/MilkyWayGasPA25FileID0201.dat
```

スナップショットのファイルにはヘッダーがありません。各列の意味は次のとおりです。

| 列 | 内容 | 単位 |
| --- | --- | --- |
| 1〜3 | 位置 | kpc |
| 4〜6 | 速度 | km/s |
| 10 | 質量 | 太陽質量 |
| 11 | 数密度 | cm⁻³ |
| 12 | 温度 | K |

ノートブックは、リポジトリの外にある既存のファイルも読み込めます。その場合は、最初のコードセルの `co_cube` または `snapshot_root` に、そのファイルの絶対パスを設定してください。

## 3. Python と AGAMA を準備する

Python 3.11 以降を使ってください。動作確認は Python 3.12 で行いました。リポジトリのルートで仮想環境を作って有効にし、ノートブックと数値計算の依存パッケージをインストールします。Debian や Ubuntu で、システムの Python に `venv` がない場合は、`python3-venv` パッケージを入れてください。

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt jupyterlab setuptools wheel
```

同じ環境に AGAMA をインストールします。AGAMA の使い道は次のとおりです。
- KD 誤差解析:軸対称ポテンシャルを評価する。
- 観測 CO のマップと BIKD のマップ:恒星密度の等高線を描く。

動作確認したコミットをソースからビルドするには、次のものが必要です。
- C++ コンパイラ
- `make`
- Python のヘッダー
- GSL の開発用ヘッダーとライブラリ

Debian や Ubuntu でディストリビューションの Python を使う場合は、`build-essential`、`python3-dev`、`libgsl-dev` などを入れます。固定したバージョンのソースをダウンロードし、リポジトリの外に展開してください。
[動作確認したコミットの AGAMA ソース](https://github.com/GalacticDynamics-Oxford/Agama/archive/f302756b8af2b763db58e278e30478517dc8eea3.tar.gz) ·
[AGAMA のインストール手順](https://github.com/GalacticDynamics-Oxford/Agama/blob/f302756b8af2b763db58e278e30478517dc8eea3/INSTALL)

リポジトリの仮想環境を有効にしたまま、展開した AGAMA のディレクトリ(`setup.py` があるところ)でビルドします。
- **任意のライブラリ:** Eigen、CVXOPT、UNSIO などについて聞かれたら、`n` と答えて構いません。
- **GSL:** 必須です。ビルドが GSL を見つけられない場合は、先に GSL をインストールしてください。標準以外の場所に入れた GSL を使うときは、そのインクルードディレクトリとライブラリディレクトリを `CPATH` と `LIBRARY_PATH` に設定します。有効にしている conda 環境に GSL を入れる方法もあります。
- **並列ビルド:** 固定したバージョンのソースは、並列ビルドではなく逐次ビルドで行います(`MAKEFLAGS=-j1`)。

```sh
cd /path/to/extracted/Agama
MAKEFLAGS=-j1 python setup.py bdist_wheel
python -m pip install dist/agama-*.whl
python -c 'import agama; print(agama.__file__)'
```

元の動作確認で使ったバージョンは次のとおりです。
- AGAMA:コミット `f302756b8af2b763db58e278e30478517dc8eea3`
- GSL 2.8、Python 3.12.11
- NumPy 2.0.2、SciPy 1.18.1、Astropy 8.0.2、Matplotlib 3.10.6

これらの数値計算パッケージのバージョンは [requirements-lock.txt](requirements-lock.txt) に固定してあります。KD 誤差の3次元のインタラクティブな図には Plotly を使います。Plotly は `requirements.txt` でインストールされます。動作確認では Plotly 7.2.0 を使いました。

## 4. 入力を確認して Jupyter で実行する

リポジトリのルートに戻り、環境を有効にしたまま JupyterLab を起動します。

```sh
python -m jupyterlab
```

[CO と H I の比較](#compare-co-hi) は、2つの BIKD 計算の結果が保存されてから、すべてのセルを実行します。マップを計算するノートブックは、次の手順で使います。

1. `notebooks/` から目的のノートブックを開き、この環境の Python カーネルを使います。最初のコードセルに、カーネルと計算に使う Python のパスが表示されます。リポジトリに `.venv` があれば、計算はそれを使います。AGAMA を別の環境に入れた場合は、そのセルの `python_executable` にその環境の Python を指定してください。
2. 初期設定(`verify_inputs = True`、`run_reconstruction = False`)のまま、すべてのセルを実行します。確認できた入力ごとに `OK` と表示され、確認が終わると入力確認のメッセージが出ます。見つからないパスやマニフェストとの違いは、コンソールに表示されます。
3. `run_reconstruction = True` にして、すべてのセルをもう一度実行します。
   - **入力確認:** 確認が済んでいれば、`verify_inputs = False` にして構いません。
   - **観測 CO のマップ:** 最初のコードセルで `rotation_curve = "sofue2017"`(論文の設定)または `"baba2025"` を選びます。
   - **BIKD アンサンブル:** 初回の実行では150モデルを計算します。
   - **メモリが少ないマシン:** シミュレーションを使うノートブックで `workers = 1` にしてください。
4. 結果を表示するセルでは、マップが表示され、主な NPZ の配列が `data` 辞書に読み込まれます。銀経–速度ノートブックでは、追加の NPZ の配列を `lv_data` 辞書に読み込みます。そのノートブックの最終セルでは、インタラクティブな3D図を表示し、単独で開ける `kd_errors_3d.html` を保存します。PDF、PNG、NPZ、JSON、HTML は `outputs/` に保存されます。保存済みの結果を見るだけなら、`verify_inputs = False`、`run_reconstruction = False` にします。

| ノートブック | 出力ファイル名(拡張子なし) |
| --- | --- |
| 観測 CO の KD マップ | `observed_co_kd_map_sofue2017` または `observed_co_kd_map_baba2025` |
| 軸対称 KD の距離誤差 | `axisymmetric_kd_distance_errors_lv/axisymmetric_kd_distance_errors` |
| 経度–速度空間での軸対称 KD の誤差 | `axisymmetric_kd_distance_errors_lv/axisymmetric_kd_distance_errors_lv`(NPZ)と `axisymmetric_kd_distance_errors_lv/kd_errors_3d`(HTML) |
| BIKD アンサンブルマップ | `bikd_model_ensemble_map` |
| Reid et al. (2019) の渦状腕を重ねた CO BIKD マップ(ノートブックの既定) | `bikd_model_ensemble_map_reid2019`(PDF と PNG) |
| H I BIKD マップ、高さ範囲を広げた版(ノートブックの既定) | `hi_cut_sensitivity/wide_height/bikd_hi_map` |
| H I BIKD マップ、基準の版 | `bikd_hi_map` |

### コマンドライン

```sh
# Observed CO KD map
python -m mw_kd fig1 --co-cube data/COGAL_all_mom.fits --rotation-curve sofue2017
python -m mw_kd fig1 --co-cube data/COGAL_all_mom.fits --rotation-curve baba2025

# Axisymmetric KD distance errors
python -m mw_kd fig5 --snapshot-root data/snapshots --workers 3

# BIKD model ensemble map
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m mw_kd fig8c \
  --snapshot-root data/snapshots \
  --co-cube data/COGAL_all_mom.fits \
  --workers 4
```

- **入力の確認だけを行う:** どのコマンドにも `--verify-inputs` を付けると、図を計算せずに入力のダイジェストだけを確認できます。
- **出力:** 既定の出力先は `outputs/` で、ファイル名はノートブックと同じです。
- **計算のまとまり:** BIKD アンサンブルの150枚のマップは、スナップショットごとに棒の角度5つをひとまとまりにして計算します。
- **キャッシュ:**
  - 保存場所は `outputs/.cache/<key>/` で、計算が終わったまとまりと、その入力の SHA-256 ダイジェストの記録(`inputs.json`)が入ります。
  - キャッシュのキーは、設定、関係する計算コード、入力の中身で決まります。同じ入力なら、移動やコピーをしても再利用されます。アーカイブのディレクトリ名と、スナップショットのルートからの相対パスは保ってください。
  - アンサンブル全体のキャッシュは約 265 MiB です。
- **出力の記録:** CLI はキャッシュがある場合でも入力のハッシュを計算します。出力の JSON には、入力パス、SHA-256 ダイジェスト、AGAMA のバージョンが記録されます。

古いキャッシュを消すには、BIKD の計算に `--clear-cache` を付け、目的の `--output` ディレクトリを指定します。今回の実行に使うキャッシュは残り、そのディレクトリ内の古いキャッシュだけが消えます。同じ出力ディレクトリを使う古いバージョンが動いている場合は、止めてから消してください。単体テストは `python -m unittest discover -s tests -v` で実行します。

## 他の CO(1–0) サーベイを使う

主 FITS 画像に入った、3次元の位置–位置–速度キューブを使います。満たす必要がある条件は次のとおりです。

| 項目 | 条件 |
| --- | --- |
| 座標格子 | 銀河座標の CAR 投影の等間隔格子 |
| 軸の順番 | FITS の軸 1、2、3 が速度、経度、緯度 |
| 速度 | 運動学的局所静止基準(LSRK)の電波速度。ヘッダーで単位を `m/s` か `km/s` と指定する |
| 輝度 | 主ビーム輝度温度(K) |

- **基準系のキーワードがない古いキューブ:** 速度の基準系を、サーベイの資料で確かめてください。
- **CO から水素への換算:** CO(1–0) の換算係数 `x_co_cm2_k_kms` を使います。

FITS の軸の順番が違うキューブは、ノートブックに渡す前に変換ツールで整えてください。
- **受け付ける速度軸と輝度の表記:** `VELO-LSR` と `VRAD` の速度軸、`K (Tmb)` などの輝度の表記を受け付けます。
- **アンテナ温度 `T_A*` と表記されたキューブ:** 変換するときに、サーベイの較正値を `--main-beam-efficiency` で指定する必要があります。マップを計算する読み込み処理は、アンテナ温度と明記されたキューブを受け付けません。
- **`K` と `K (Tmb)` の表記:** 変換ツールは、補正済みの主ビーム温度として扱います。サーベイがこれらの表記をアンテナ温度に使っている場合は、較正を確かめたうえで、`--force-main-beam-efficiency` と効率の値を一緒に指定してください。

```sh
python -m mw_kd.prepare_cube survey.fits data/survey_co.fits
```

変換ツールは、画素を並べ替え、ヘッダーの単位を整えて、新しい FITS ファイルを書き出します。キューブはメモリに読み込まれます。

変換の前後で行う必要があること:
- **速度の基準系:** LSRK 以外の基準系は、計算の前に、サーベイの基準系の情報を使って LSRK に変換してください。変換ツールは、明示された別の基準系があると警告を出し、そのまま残します(マップを計算するときの検査で引っかかります)。
- **格子:** 回転やせん断のある画像、CAR 以外の投影の画像は、変換の前に格子を作り直してください。
- **マスク:** サーベイの放射マスクかノイズのしきい値を適用してください。観測していないサンプルは NaN、観測したが放射が検出されないサンプルは有限のゼロにします。

ノートブックでは、`co_cube` を変換後のファイルにし、`verify_inputs = False`、`run_reconstruction = True` にします。入力マニフェストで確認できるのは論文で使った入力だけです。新しいサーベイの結果は、別の `output_dir` に保存してください。`sigma_inst_kms` は、そのサーベイの速度分解能に合わせて見直してください。

次の BIKD のオプションを使うには、BIKD の設定ファイルのコピーに書き加え、ノートブックの `config_path` または CLI の `--config` でそのコピーを指定します。

| キー | 論文の計算(既定) | 選べる設定 |
| --- | --- | --- |
| `empty_observed_pixels` | `"nan"` | `"zero"` にすると、緯度の範囲内に有限のサンプルがある視線について、放射がゼロのものも含めて観測範囲の面積に加えます。NPZ に、モデルによらない `observed_mask` が追加されます。 |
| `footprint_update` | `"archived"` は、元のコードの NumPy の添字付き `+=` による更新を再現します。1回の更新で複数の距離ビンが同じ画素に入ると、最後の寄与だけが残ります。 | `"accumulate"` は、すべての寄与を足し合わせます。新しい解析で、投影されたすべての寄与を数えたい場合はこちらを使ってください。 |

`"zero"` を有効にした BIKD マップでは、灰色はアンサンブルの推定値が得られない場所を表します。観測されていて密度がゼロのセルは、表示用の平滑化の前の段階で、色スケールの最下端の色になります。

一部の範囲しか観測していないサーベイでは、動径分布は各動径ビンのうち観測された方位角だけの平均になります。論文の計算(既定)では、再構成した密度が有限のセルだけを平均します。空のセルが除かれるため、平均が高めに出ることがあります。動径ビンを比べる前に、`models_per_pixel` と(あれば)`observed_mask` を確認してください。配列 `radial_profiles_msun_pc2` には、各モデルの動径分布が `model_parameters` の順(パターン速度、棒の角度、スナップショットの時刻)で入っています。

<a id="exploratory-hi"></a>
## H I BIKD マップ(試験的)

この H I への適用は未発表で、査読も受けておらず、Baba (2026a,b) の範囲外です。
- **未実施の検証:** Baba (2026b, 第3節) の、模擬観測を使ったクローズドループの検証は、H I ではまだ行っていません。
- **仮の値:** 加えた線幅 6 km/s は、説明のための仮の値です。
- **解釈の注意:** 中心部の棒のような構造などは、仮定した速度場を反映しているだけかもしれません。

[Baba (2026b)](https://doi.org/10.1093/pasj/psag045)

[H I のノートブック](notebooks/bikd_hi_map.ipynb) は、Leiden/Argentine/Bonn サーベイの、2チャンネルずつ平均した LAB 21 cm キューブ `lab2.fit` を使います。`data/lab2.fit` に置いてください。ノートブックは、銀河経度・緯度・速度の軸を計算に使う並びに入れ替えます。整えた後の FITS ファイルは約 463 MB です。ノートブックの「高さ範囲を広げた」プリセットで、2つの段階をコマンドラインから実行するには次のようにします。

```sh
python -m mw_kd.prepare_cube data/lab2.fit data/lab_hi_lsrk.fits
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m mw_kd bikd-hi \
  --hi-cube data/lab_hi_lsrk.fits --snapshot-root data/snapshots --workers 4 \
  --config configs/bikd_hi_extended_height.toml \
  --output outputs/hi_cut_sensitivity/wide_height
```

LAB キューブは CDS のアーカイブから入手できます。
- **動作確認したファイル:** 元の `lab2.fit` の SHA-256 は `d048db0ed9f794f5b3b37233642c0546cd2ed79ed8f55f1638121d980b966344` です。
- **格子の間隔:** 緯度と経度は 0.5 度、速度チャンネルは 2.061 km/s です。
- **経度の端点:** 経度の格子では、重複している端点の片方だけを使います。

`--verify-inputs` を付けると、元の LAB キューブとシミュレーションの入力をマニフェストと照合できます(任意)。次のコマンドは、FITS を整える前に実行できます。

```sh
python -m mw_kd bikd-hi --verify-inputs --hi-raw-cube data/lab2.fit \
  --snapshot-root data/snapshots
```

整えた FITS のダイジェストは、マップを計算すると出力の JSON に記録されます。整え済みのキューブがある場合は、ノートブックの `hi_cube` を書き換えて使ってください。銀河座標、LSR 速度、輝度温度(K)を使ってください。
[LAB のカタログとファイル一覧](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/VIII/76?format=html&tex=true) ·
[Kalberla et al. (2005)](https://doi.org/10.1051/0004-6361:20041864)

**2つの H I プリセットに共通する設定**
- **使うサンプル:** 全銀河経度のうち、`|b| <= 10 deg`、`|v_LSR| <= 250 km/s`、輝度 0.3 K 超のサンプルを使います。
- **線幅:** 説明のための仮の値として、ガウス型の線幅 6 km/s を加えます。SPH の速度分散は、等方性を仮定して視線方向に射影します。
- **速度場:** 150 の速度モデルと LSR の速度は、CO のアンサンブルと同じです。サンプルした H I 層の速度場を、銀河面の流れのモデルで近似しています。
- **距離ビンの分割:** フットプリントを置くときに、各距離ビンを2つのサンプルに分けます(`footprint_radial_subsamples = 2`)。各サンプルは、ビンの質量と面積を同じ割合で持ちます。このキーがない場合、計算は1サンプルとして扱います。
- **マップの表示:** フットプリントで覆われない画素は、薄い灰色で表示します。

H I のノートブックの既定は `hi_preset = "extended_height"` で、銀河面から 2 kpc 以内の放射を含めます。比較のノートブックは、この結果を `outputs/hi_cut_sensitivity/wide_height/` から読み込みます。[高さ 0.5 kpc までに制限した版](configs/bikd_hi.toml) を使うには、`hi_preset = "baseline"` を選んでください。

基準のプリセットには、次の限界があります。
- **太陽の近く:** ±10° の緯度の選び方では、太陽から約 2.9 kpc 以内で ±0.5 kpc の厚みの一部しかカバーできません。そのため、近くの H I の放射の一部が選択から外れます。
- **外側の円盤:** 外側でフレアした層も、±0.5 kpc の範囲を超えることがあります。
- **銀河中心方向:** ±250 km/s の速度範囲では、銀河中心方向の高速の放射が一部除かれます。
- **速度場:** 銀河面の流れの場は、銀河面から 0.1 kpc 以内の低温・高密度のシミュレーションガスから作っています。高さとともに回転が遅くなる効果(vertical rotation lag)は含めていません。

光学的に薄いとした換算式は
$N_{\rm HI}=1.823\times10^{18}\int T_B\,dv$ cm⁻²
です($T_B$ は K、$dv$ は km/s)。マップは原子水素の質量で、ヘリウム係数は 1.0 です。設定では 21 cm 放射を光学的に薄いとして扱っています。光学的厚みや自己吸収があると、推定値は低めに偏ることがあり、特に銀河の内側で影響が大きくなります。得られたマップと動径分布は、選んだ円盤の層と速度範囲についてのものです。[HI4PI による柱密度換算の議論](https://www.aanda.org/articles/aa/pdf/2016/10/aa29178-16.pdf#page=5)

H I の処理を使う場合は、BIKD 法について Baba (2026b) を、LAB のデータについて Kalberla et al. (2005) を引用してください。[Baba (2026b)](https://doi.org/10.1093/pasj/psag045) · [Kalberla et al. (2005)](https://doi.org/10.1051/0004-6361:20041864)

<a id="compare-co-hi"></a>
## 分子水素と原子水素の比較

**個々の BIKD ノートブックでの文献値の重ね描き**
- [CO](notebooks/bikd_co_map.ipynb) と [H I](notebooks/bikd_hi_map.ipynb) の BIKD ノートブックは、マップの PDF と PNG の動径分布パネルに、Nakanishi & Sofue (2016) の値を印と誤差棒で重ねて描きます。値は図から読み取ったものです。
- 文献値には、BIKD のパネルと単位をそろえるため、設定のヘリウム係数を掛けています。
- [参照用 CSV](reference_profiles/nakanishi_sofue_2016.csv) で下端が空欄の点は、論文の図の表示範囲より下まで延びているもので、下向きの三角で描きます。

[Nakanishi & Sofue (2016) の動径分布の図](https://www.ioa.s.u-tokyo.ac.jp/~sofue/news/2016-pasj-MW3D-III-nakanishi.pdf#page=8)

NPZ の結果が保存されていれば、ノートブックは運動学的距離を計算し直さずにマップと動径分布のパネルを描き直せます。コマンドラインでは、文献の動径分布を加えるには `--ns16` を、保存済みの BIKD の配列から描き直すには `--plot-only` を付けます。

CO のノートブックでは、Baba (2026b) の図9(a)で使った [Reid et al. (2019) の表2](https://doi.org/10.3847/1538-4357/ab4a11) の HMSFR メーザー視差に基づく6本の渦状腕を重ねます。曲線には表の銀河中心からの距離と、視差データの方位角範囲を使います。Fig. 9(a) と同じく、半径は Reid et al. (2019) の $R_0=8.15$ kpc の値のままで、マップの $R_0=8.3$ kpc には換算していません。非表示にするには `show_reid2019_loci = False` にします。保存済みの配列から同じ図をコマンドラインで描き直すには、`python -m mw_kd fig8c --plot-only --ns16 --reid2019-loci` を実行してください。

**比較のノートブック**

[比較のノートブック](notebooks/bikd_compare_co_hi.ipynb) は、CO の計算と、選んだ H I プリセットの計算が NPZ と JSON を保存してから開いてください。
- **プリセット:** 比較の既定は `extended_height` です。元の H I の結果を使うには、両方のノートブックで `baseline` を選びます。
- **描画:** マップの描き方は、個々の BIKD の図と同じです(青の対数スケール、黒のガスの等高線、赤の破線の恒星の等高線、太陽を中心とした経度と距離のガイド)。恒星の等高線は、AGAMA とモデルのポテンシャルで描きます。AGAMA を別の環境に入れた場合は、ノートブックの `python_executable` を設定してください。
- **質量の扱い:** 比較は水素の質量で行い、CO の結果からはヘリウムの寄与を除いています。
- **平均の取り方:** 1 kpc ごとの環状平均は、表示用の平滑化の前に、同じ face-on の画素の組で計算します。BIKD の線はアンサンブルの平均です。網かけの 16–84% の帯は、同じ画素について画素ごとのパーセンタイルを平均したもので、個々の BIKD の図と同じ定義です。

**文献値との比較**
- **重ねる値:** 論文の動径分布の図の左パネルから読み取った [H I と H₂ の値と誤差棒](reference_profiles/nakanishi_sofue_2016.csv) を重ねます。文献値の半径は、論文の値のままです。
- **比べるときの注意:** 2つの BIKD マップは、銀河面からの高さの範囲が違います。文献の再構成は、銀河定数、速度モデル、鉛直方向の積分の仕方が違います。
- **比のパネル:** BIKD の平均と、16–84% の帯の両端を、それぞれの環で論文(NS16)の中心値で割ったものです。

[Nakanishi & Sofue (2016)](https://doi.org/10.1093/pasj/psv108)

**出力ファイル**
- **既定(`extended_height`):**
  - 図:`outputs/co_hi_bikd_extended_height_comparison.{png,pdf}`
  - 環状平均、パーセンタイルの範囲、共通の面積の割合、参照点、比:`outputs/co_hi_bikd_extended_height_radial_profiles.csv`
- **基準の版(`baseline`):**
  - 図:`outputs/co_hi_bikd_comparison.{png,pdf}`
  - 数値:`outputs/co_hi_bikd_radial_profiles.csv`

## 動作確認

**論文の図を再現する3つのノートブック:** まっさらな Linux 環境で、Python 3.12 と JupyterLab 4.7 の依存パッケージを使って実行しました。
- **観測 CO のマップ:** 2つの回転曲線の両方で確認しました。
- **KD 誤差解析:** 選択後のガス粒子は 4,548,690 個で、$V_c(8.3\,\mathrm{kpc})=229.533\,\mathrm{km\,s^{-1}}$ が得られました。
- **BIKD アンサンブル:** 空のキャッシュから150モデルすべてを計算し、50個の動径ビンすべてで有限の平均が得られました。
- **入力の一致:** データのアーカイブから展開した31個のスナップショットと、サーベイからダウンロードした FITS キューブは、入力マニフェストと一致しました。分割版のアーカイブ(1ファイルにスナップショット1つ、fig5 は3分割)についても、展開したファイルがマニフェストと一致することを確認しています。

**H I の処理**
- **計算:** 高さの2つのプリセットと、緯度範囲を広げた2つの変形版のすべてで、空のキャッシュから150モデルを計算し、50個の動径ビンすべてで有限の平均が得られました。
- **フットプリントの分割:** 距離方向にフットプリントを2つに分けると、12 kpc 以内で覆われない画素の割合が 3.86% から 0.0039% に減りました。
- **入力の一致:** 元の LAB ファイル、ポテンシャル、30個のスナップショットは、入力マニフェストと一致しました。
- **比較のノートブック:** CO と H I の比較のノートブックは、2つの H I プリセットの両方で動きました。

**経度–速度の KD 誤差のノートブック:** `run_reconstruction = True` にして、最初から最後まで実行しました。Fig. 5 の選択後のガス粒子 4,548,690 個のうち、$|b|<1^\circ$ で経度–速度の範囲に入るのは 3,259,029 個でした。ノートブック全体の実行は、ワーカー3つで4分19秒、最大常駐メモリは 1.7 GiB でした。得られた配列は、同梱の参照データと一致しました。README の点の問い合わせは、どれも合計1の確率を返しました。CO の BIKD の問い合わせ($\ell=12^\circ$、$v_{\rm LSR}=85$ km/s)は150モデルすべてを使い、ワーカー6つで20秒かかりました。

**論文本文の設定:** `Omega = 37.5`、`t = 300 Myr`、棒の角度5つの1スナップショットについて、空のキャッシュから計算しました。$R=3.96\,\mathrm{kpc}$ での動径平均は 6.82 太陽質量/pc² で、同梱の再現用の設定では 7.55 でした。

**計測した実行時間とメモリ:** 次の表は、Linux で Python 3.12 を使い、`OMP_NUM_THREADS=1` と `OPENBLAS_NUM_THREADS=1` にして CLI を実行したときの実測値です。
- 時間には、入力の読み込みと図の保存を含みます。
- 最大常駐メモリ(最大 RSS)は、計測したコマンドについての値です。
- BIKD を複数のワーカーで動かす場合、システム全体のメモリは、ワーカー数とプロセス間でのメモリ共有によって変わります。

| 処理 | ワーカー数 | 経過時間 | 最大 RSS |
| --- | ---: | ---: | ---: |
| 観測 CO の KD マップ、回転曲線1つ | 1 | 39 秒 | 0.20 GiB |
| 軸対称 KD の距離誤差 | 3 | 155 秒 | 0.85 GiB |
| BIKD、スナップショット1つと棒の角度5つ、空のキャッシュから | 1 | 80 秒 | 1.11 GiB |

BIKD アンサンブル全体ではスナップショット30個を使い、ワーカー1つで数十分かかります。`workers` を減らすと、同時に処理するまとまりが減り、必要なメモリが少なくなります。

## 実装と来歴

### 論文本文との違い

同梱の既定の設定は、動作確認した図の計算を再現します。次の表は、論文の手法の記述と、公開した計算で使った値の違いです。

| 解析とパラメータ | 論文本文 | 同梱の既定値 |
| --- | --- | --- |
| 軸対称 KD、乱流の速度分散 | 7 km/s(Baba 2026a, §2.2) | `sigma_turb_kms = 1.0` |
| BIKD、LSR の回転速度 | 238 km/s(Baba 2026b, §2) | `v0_kms = 229.5` |
| BIKD、距離の事前分布の指数 | $p=1$(Baba 2026b, §§2.2.3, 3.1) | `prior_power = -0.5` |
| BIKD、加える熱的な線幅 | 7 km/s(Baba 2026b, §2.2.2) | `sigma_th_kms = 0.0` |
| BIKD、SPH の速度分散から作る尤度の分散 | $\sigma_{\rm 3D}^2/3$(Baba 2026b, 式 6) | `dispersion_variance_divisor = 1.0` |
| BIKD、ヘリウムの質量係数 | CO から分子水素への換算に、ヘリウムの係数は書かれていない(Baba 2026b, §4) | `helium_factor = 1.36` |

別の TOML を使う場合は、ノートブックの `config_path` または CLI の `--config` で指定し、別の出力ディレクトリを使ってください。
- **[7 km/s の KD 設定](configs/fig5_sigma7.toml):** 乱流の速度分散を変えます。
- **[論文本文の BIKD 設定](configs/fig8c_paper_text.toml):** 距離の事前分布、熱的な線幅、分散の割る数、LSR の速度を論文本文の値にし、`helium_factor = 1.0` にします。そのため、マップは分子水素だけの質量になります。
- **論文の計算の LSR 速度で、手法の変更だけを試す場合:** コピーした設定で `v0_kms = 229.5` にしてください。

以下で触れる元の研究用ノートブックは、著者の研究用の作業環境にある記録用のものです。このリポジトリには含まれていません。以下のセル番号は 0 から数え、ノートブック内の順番を指します。

### 観測 CO の KD マップ

**参照したノートブック:** 研究用の作業環境にある `paperBarRC/analysis/kd_NS2016.ipynb` です。最後に保存された図は、論文のパネルと一致します。CO の読み込み、回転曲線、再構成はセル 2、7、9 にあり、描画はセル 10 と 16 にあります。

**[観測 CO の設定](configs/fig1.toml) の内容**
- **距離の格子:** ノートブックと同じ、0.01〜40 kpc の200点です。
- **LSR の速度:** 229.5 km/s に固定しています。
- **マップ:** ±12 kpc の範囲を 300 × 300 のセルに分けます。
- **近い側と遠い側の重み:** $|b|\leq5^\circ$ の範囲の CO の緯度分布に、半値幅 60 pc の $\mathrm{sech}^2$ 成分2つ(非負)を当てはめて決めます。2つの解が 0.8 kpc より近い場合は、同じ重みにします。
- **質量と面積の配置:** 正の輝度を、キューブの緯度範囲全体にわたって使います。各ボクセルの質量と面積は、射影した位置のセルに、近い側と遠い側の重みと射影面積 $(s\cos b)^2\,\Delta l\,\Delta b$ を付けて加えます。

**描画:** ノートブックと同じく、ゼロで埋めた面密度のマップを 1.0 画素と 1.5 画素のガウスで平滑化します。表示は `jet` の色で、共通の対数スケール 0.1–10 $M_\odot\,\mathrm{pc}^{-2}$ を使い、恒星の等高線を重ねます。数値の出力には、平滑化前の質量、面積、面密度が入っています。

**元のコードとの一致:** Sofue の回転曲線での計算は、元の CO のセルを格子全体で直接再実行した結果と一致しました。面密度の差の絶対値は、最大で $1.7\times10^{-12}\,M_\odot\,\mathrm{pc}^{-2}$ でした。

**論文の計算での面積の数え方(`area_definition = "sky_footprint"`):** チャンネルごとの天球上のフットプリントを足し合わせます。
- **Σ の意味:** 得られる $\Sigma$ は、フットプリントで重み付けした柱密度の推定値です。サンプリングやマスクが同じなら、チャンネルの幅に比例します。
- **比べられない相手:** チャンネルの幅に依存するこのスケールのマップは、速度分解能の違うサーベイとも、BIKD の face-on 面密度のスケールとも、直接は比べられません。
- **ヘリウム:** 質量の換算には、係数 1.36 でヘリウムを含めています。

**別の数え方(`area_definition = "face_on"`、任意):** 経度、速度チャンネル、距離の解(近い側と遠い側)の組ごとに、face-on のフットプリントを1回だけ数えます。
- **面積の分け方:** その面積を、放射のある緯度の画素に、正の輝度に比例して分けます。射影した長さは $s\cos b\,\Delta l$ です。輝度の分母には、マップの範囲で切る前の、そのチャンネルで放射のある緯度の画素すべてを含めます。こうすると、面積の各取り分は、その質量と同じセルに入ります。
- **動径方向の幅:** フットプリントの動径方向の幅 $\Delta s$ は、チャンネル幅を、割り当てた側(近い側か遠い側)での数値的な速度勾配の大きさで割ったものです。接点の近くで幅が大きくなりすぎないよう、勾配に下限 `face_on_gradient_floor_kms_kpc`(既定 2 km/s/kpc)を設けています。
- **効果:** 質量を面積で割るときにチャンネル幅の因子が打ち消し合い、緯度のサンプリングが細かくてもフットプリントを重複して数えずに済みます。ただし、空間のサンプリング、マスク、距離の解の割り当てが変わると、結果は変わりえます。

**回転曲線**
- **`sofue2017`:** 表の半径を $8.3/8.0$ 倍、速度を $229.5/238$ 倍に換算し、元のノートブックと同じく線形補間します。
- **`baba2025`:** 追加の比較用で、Baba (2025) のポテンシャルの $m=0$ 成分の回転速度の表を使います。再構成と描画の手順は同じです。LSR の速度は 229.5 km/s のままで、表の太陽半径での回転速度(229.23 km/s)より約 0.27 km/s 大きくなっています。

[Sofue (2017) の表](https://www.ioa.s.u-tokyo.ac.jp/~sofue/htdocs/2017paReview/) ·
[Baba (2025)](https://doi.org/10.3847/1538-4357/adf2a3)

### 軸対称 KD の距離誤差

**[軸対称 KD の設定](configs/fig5.toml) の内容**
- **ポテンシャル:** Baba (2025) のポテンシャルの軸対称な $m=0$ 成分を選び、$V_0=V_c(8.3\,\mathrm{kpc})$ を求めます。
- **乱流の速度分散と事前分布:** 1 km/s と、一様な事前分布を使います。
- **距離の探索:** 0.01〜40 kpc の 1,000 点の視線方向の格子で探し、近い側と遠い側の解のうち、各粒子の真の距離に近いほうを選びます。
- **誤差の平均:** 2種類の誤差を、真の位置の 80 pc の画素で、粒子の質量で重み付けして平均します(論文の式 11–12 の定義どおり)。
- **描画:** 真の密度の等高線には、ノートブックと同じガウス平滑化を使います。密度の画像には、表示用に $1\,M_\odot\,\mathrm{pc}^{-2}$ を足しています。

**元のノートブックとの対応:** 記録用の `kd_map_barpot_Baba2026.ipynb` のセル 13(計算)と 27(描画)に、Sofue の回転曲線と 1 km/s を使った計算があり、論文の Sofue との比較と一致します。論文では、距離誤差のパネルで、真の面密度がごく低い所をマスクすると書いています。同梱の描画では、誤差の値がないセルをマスクするだけで、真の密度によるしきい値は追加していません。

**論文の図との比較:** $m=0$ で 1 km/s と 7 km/s の計算を、同じスナップショットと重み付けで行い、論文の軸対称の誤差のマップと比べました。
- **方法:** 論文の図の色を、両方の誤差パネルで有効で中立でない色を持つ 29,089 個の格子の中心で読み取り、色スケールを逆にたどって値に戻しました。
- **結果:** 平均絶対差のおおよその値は次のとおりです(7 km/s と 1 km/s の順)。
  - パネル (b):0.33 kpc と 0.10 kpc
  - パネル (c):4.02 と 1.02 パーセントポイント
- **注意:** これらの推定値は、PDF のパネルの表示範囲で切られた値を使っています。

**経度–速度空間での解析:** [経度–速度のノートブック](notebooks/axisymmetric_kd_distance_errors_lv.ipynb) は、同じスナップショット、ガスの選択条件、回転曲線、KD の推定を使います。これらのマップとヒストグラムは、Baba (2026a) には載っていない新しい解析です。
- **銀河面のマップ:** 最初に、次の3つを銀河面で描きます。Baba (2026a) の図 2、第 2.3 節、図 4(c)、式 10 に従っています。
  - 円運動の視線速度
  - 符号付きの KD の感度 $(\partial V_{\rm LSR}^{\rm circ}/\partial d)^{-1}$
  - 質量で重み付けした、円運動からずれた視線速度
- **経度–速度のビン:** 次に、$|b|<1^\circ$ の粒子を、経度とシミュレーションの LSR 速度で $1^\circ\times5$ km/s のセルに分けます($-60.5^\circ\leq\ell<60.5^\circ$、$-350\leq v_{\rm LSR}<350$ km/s)。セルごとに、質量で重み付けした誤差の統計量と、真の距離のヒストグラムを保存します。
- **解ごとの誤差:** 近い円運動の解を採用した場合、遠い解を採用した場合、円運動の解が1つしかない場合の誤差を、別の配列に保存します。
- **同梱の参照データとの関係:** `mw_kd.distance_query kd` が読む [同梱の参照データ](reference_distributions/fig5_kd_lookup.npz) の配列は、動作確認の実行でノートブックが出力した NPZ の配列と同じです。スナップショットのパスは、スナップショットのルートからの相対パスで記録しています。

### BIKD アンサンブルマップ

**[BIKD の設定](configs/fig8c.toml) の内容:** 記録用の `barKD_ensemble_mean.ipynb` のセル 49 にある、等しい重みの $5\times 5\times 6$ アンサンブルを選びます。観測の事後分布はセル 39 で定義されています。
- **銀河定数:** $R_0=8.3\,\mathrm{kpc}$、$V_0=229.5\,\mathrm{km\,s^{-1}}$ です。
- **事前分布と線幅:** 距離の事前分布は $s^{-0.5}$ に比例します。装置の線幅は 2 km/s で、加える熱的な線幅はゼロです。
- **尤度:** SPH の3次元の速度分散をそのまま使います。
- **ヤコビアン:** $\beta=1$ で、下限は 2 km/s/kpc です。
- **速度と積分範囲:** 速度は銀河面上で評価し、CO の放射は $|z|\leq0.15\,\mathrm{kpc}$ の範囲で積分します。
- **その他:** 元の計算と同じく、到達可能性の判定に 10 km/s の余裕を持たせています。質量の換算には、係数 1.36 でヘリウムを含めています。

**平均とパーセンタイル**
- **フットプリントの更新:** ノートブックの添字付きのフットプリント更新では、1回の更新で複数の距離ビンが同じ画素に入ると、最後の寄与だけが残ります。
- **アンサンブルの平均:** すべてのモデルが揃っている画素で定義します。
- **画素ごとのパーセンタイル:** 使えるモデルで計算します。
- **動径方向の帯:** セル 51 の描画と同じく、画素ごとのパーセンタイルのマップを方位角方向に平均したものです。NPZ には、個々のモデルの動径分布のパーセンタイルも入っています。

**元の関数との一致:** 150モデルすべてを計算し直しました。最初と最後のモデルについて、元のノートブックの関数で直接計算し直した結果と比べると、有効な格子のセルは同じで、面密度の差の絶対値は最大 $7.8\times10^{-12}\,M_\odot\,\mathrm{pc}^{-2}$ でした。

**論文の図との比較:** 比較の基準は、論文の手法の節のパラメータを使っていた以前の公開版です。いずれも画像から読み取った推定値です。
- **マップの色:** 論文の PDF で、軸や重ね描きの影響を減らすため、`Blues` の色スケールに近いマップの色を選んで比べました。RGB の平均絶対差(0–255 のスケール)は、11.76 から 1.89 に下がりました。
- **動径分布:** 青の平均の動径分布を、50個のビンの中心で読み取りました。対数での平均絶対差は、0.151 dex から 0.012 dex に下がりました。
- **最終結果と直接比べられない理由:** 保存されていた計算ログは149モデル分の報告で終わっています。元の150モデル分の配列は残っていないため、論文の最終結果と直接比べることはできません。

## ライセンスとデータの利用

| 対象 | 条件と表示 |
| --- | --- |
| プロジェクトのコード、ノートブック、テスト | MIT ライセンス、Copyright (c) 2026 Junichi Baba。[LICENSE](LICENSE) を参照してください。 |
| GC20 ポテンシャルのファイルと ASURA スナップショットのアーカイブ | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。Baba (2025) と、データを使った論文を引用してください。ポテンシャルについては [Baba (2025)](https://doi.org/10.3847/1538-4357/adf2a3) を、再構成については下の対応する論文を参照してください。 |
| `rotation_curves/mw_circular_speed_JB.dat` | [Baba (2025) のポテンシャル](https://doi.org/10.3847/1538-4357/adf2a3) から作った回転速度の表です。CC BY 4.0 で配布します。 |
| `rotation_curves/Sofue2017.dat` | [Sofue (2017, PASJ, 69, R1)](https://www.ioa.s.u-tokyo.ac.jp/~sofue/htdocs/2017paReview/) による第三者の表で、再現性のために変更せずに再配布しています。使う場合は Sofue (2017) を引用してください。 |
| `reference_distributions/fig5_kd_lookup.npz` | Baba (2026a) の図5で使ったシミュレーションのスナップショットから作った KD 誤差の参照データです。CC BY 4.0 で配布します。使う場合は Baba (2025) と Baba (2026a) を引用してください。[データの説明](reference_distributions/README.md)を参照してください。 |
| `reference_profiles/nakanishi_sofue_2016.csv` | 比較の図のために、[Nakanishi & Sofue (2016, PASJ, 68, 5)](https://doi.org/10.1093/pasj/psv108) の動径分布の図から読み取った値です。おおよその読み取り値で、論文の表の値ではありません。使う場合は Nakanishi & Sofue (2016) を引用してください。 |
| Dame らの CO の FITS キューブ | [元のサーベイ](https://lweb.cfa.harvard.edu/rtdc/CO/CompositeSurveys/) から入手してください。リポジトリとシミュレーションのアーカイブには、観測データは含まれていません。 |

<a id="published-figures"></a>
## 掲載図との対応

| 解析または比較 | 論文 |
| --- | --- |
| 観測 CO の KD マップ | [Baba (2026a), 図 1(b), 1(c)](https://doi.org/10.1093/pasj/psag021) |
| 軸対称 KD の距離誤差 | [Baba (2026a), 図 5](https://doi.org/10.1093/pasj/psag021) |
| BIKD アンサンブルマップ | [Baba (2026b), 図 8(c)](https://doi.org/10.1093/pasj/psag045) |
| HMSFR メーザー視差による渦状腕の重ね描き | [Baba (2026b), 図 9(a)](https://doi.org/10.1093/pasj/psag045) · [Reid et al. (2019), 表2](https://doi.org/10.3847/1538-4357/ab4a11) |
| 記録用ノートブックにある、Sofue の回転曲線でのシミュレーションとの比較 | [Baba (2026a), 図 9](https://doi.org/10.1093/pasj/psag021) |
