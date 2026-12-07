# KOPS Pipeline 使い方ガイド

KOPSの解析には、日付を指定して一括処理するCLIと、図や中間結果を見ながらセル単位で進めるNotebookがある。どちらも `src/kops/` の処理を使い、同じ設定で保存した結果は後続工程に渡せる。プロジェクト全体の配置は最上位のREADMEを参照する。 [KOPS pipeline](../README.md)

## CLIとNotebookの使い分け

| やりたいこと | 使う入口 |
| --- | --- |
| 一晩分を規定の設定で処理する、特定天体をまとめてやり直す | CLIで日付と必要に応じて `--objects` を指定する |
| 一次元化の確認図を画像ビューアで開く | 02のCLIを `--review` 付きで実行する |
| ダークの採否や感度フィットの次数を端末から選ぶ | 01・04のCLIを `--review` 付きで実行する |
| 画像・トレース・残差を見ながら設定を調整する | 該当工程のNotebookでプレビューを確認し、採用する設定で保存する |

## 初回の環境構築

以下のコマンドは `codes/` で実行する。セットアップで専用環境とJupyterカーネルを登録する。 [環境構築とカーネルの選択](docs/environment.md)

```bash
bash scripts/setup_environment.sh
```

## CLIで日付単位に実行する

Raw dataを `data_root/YYMMDD/spec/` に置き、設定と同じ観測日を指定する。準備を実行すると `work_root/YYMMDD/` に `obslog.tsv` と `night_param.yaml` ができる。

```bash
./prepare_night.py 260930
```

観測ログと当夜設定を確認してから、01から04まで進める。日付は `YYMMDD`、`YYYYMMDD`、`YYYY-MM-DD` を受け付け、出力先では `YYMMDD` に揃える。どのコマンドも `-h` で実行例とオプションを確認できる。

```bash
./prism_KOPS.py 260930 --plot
```

`prism_KOPS.py` は設定を共有して01〜04を順に実行する。準備は上記のコマンドで先に済ませる。`--plot` は03・04の校正後の一覧を開き、`--standard NAME` は04で使う標準星を指定する。一部の露出が失敗しても各工程の採否に従って後続へ進み、入力や設定などのエラーで工程全体が中断した場合はその場で止まる。すべての工程が成功した場合は終了コード0、一部の処理で失敗した場合は1を返す。

各工程を個別に実行する場合は次のとおり。

```bash
./preprocess_2d.py 260930
./extract_1d.py 260930
./calibrate_wavelength.py 260930
./calibrate_flux.py 260930
```

`--objects SN2026aaiv bd174708` は02〜04の処理対象を絞る指定。02・03で対象を絞る場合は、04で使う標準星も必要に応じて対象に含める。04では採用した標準星から感度を計算し、指定した天体の最終スペクトルを保存する。確認図には、感度計算で使った標準星も表示する。01は当夜の2D画像を一括処理する。初回の画面操作と確認手順は入門ガイドを参照する。 [初めて使う人向けの手順](USAGE_first.md)

## Notebookで工程ごとに実行する

`codes/` でJupyterLabを起動し、各Notebookで **Python (KOPS analysis)** カーネルを選ぶ。設定セルの `DATE` を揃える。`OBJECTS = []` は当夜の全対象を選ぶ。
開発時はVS CodeのJupyter拡張を推奨している。JupyterLabと同じ専用カーネルを選んで実行できる。

```bash
uv run --locked --all-extras jupyter lab
```

| Notebook | 主に確認すること | 保存方法 |
| --- | --- | --- |
| [01 前処理](notebooks/01_preprocess_2d.ipynb) | ダーク・画像の採否、使用マスター、減算後の品質。準備も実行するときは `RUN_PREPARE=True` を指定する。既存の当夜設定を使うときは `False`。 | `SAVE_RESULTS=True` で保存セルを実行 |
| [02 一次元化](notebooks/02_extract_1d.ipynb) | トレースの位置、開口と空の範囲、抽出結果 | `SAVE_RESULTS=True` で保存セルを実行 |
| [03 波長校正](notebooks/03_wavelength_calibration.ipynb) | 比較灯のピーク、波長フィット、校正済みスペクトル一覧 | プレビュー後に保存セルを実行 |
| [04 強度校正](notebooks/04_flux_calibration.ipynb) | 感度と残差、標準星、合成スペクトル | 採用次数を `DEGREE` に入れて保存セルを実行。`None` は設定値 |

CLIで処理した露出をNotebookで確認したり、Notebookで保存した結果をCLIの後続工程に渡したりできる。観測日、`main_param.yaml`、当夜設定、入出力ルートを揃える。工程をまたいで設定を揃える方法は日付単位の手順を参照する。 [日付単位の処理](docs/nightly_extraction.md)

## 共通設定と出力先

設定は `default_param.yaml` → `main_param.yaml` の共通設定 → 同ファイルの `observations.<日付>` → `work_root/YYMMDD/night_param.yaml` の順に適用する。対応するCLIオプションやNotebook設定を明示した場合は、その実行に限って優先する。`main_param.yaml` の `data_root` と `work_root` でデータと出力の場所を選ぶ。通常のパスは設定ファイルの位置を基準にする。既定の出力は日付単位でまとまる。

| `work_root/YYMMDD/` 以下 | 内容 |
| --- | --- |
| `night_param.yaml`、`obslog.tsv` | 当夜の設定と観測ログ |
| `01_preprocess/`、`02_extract/`、`03_wavelength/` | 減算済み2D、一次元抽出済み、波長校正済みのFITS |
| `result/` | 強度校正済みの最終FITSとTXT。個別・合成ともに保存 |
| `figures/` | 工程別の確認図 |
| `records/`、`04_flux/` | 採用一覧、QA、フィットの数値、実行記録 |
| `KOPS_reduction_YYMMDD.log` | CLIの詳細とNotebookの保存実行ログ |

01のファイル名に、02で `_a`、03で `_w`、04で `_f` を順に追加する。たとえば `SN2026aaiv_d4.fits` は `SN2026aaiv_d4_a_w_f.fits` になる。同じ出力先に再保存すると同名の成果物を更新する。一連の再解析を別の場所に残すときは、準備から04まで共通の別の `work_root` を指定する。02・03をやり直して失敗した露出は以前のFITSが残る場合があるため、次工程の入力可否は最新の実行記録とファイルのハッシュで確認する。

観測日をまたぐマスターダークは `work_root/master_dark/` にある。合成版を作るときは `./scripts/rebuild_master_dark.py 260930 --combine` を使う。 [マスターダークの蓄積と再集計](docs/preprocessing.md#マスターダークの蓄積と再集計)

## 準備 観測ログと当夜設定

| 項目 | 内容 |
| --- | --- |
| 入力 | `data_root/YYMMDD/spec/` の生FITSと共通設定 |
| 実行 | `./prepare_night.py 260930`、または01 Notebookの準備セルで `RUN_PREPARE = True` |
| 出力 | `obslog.tsv` と `night_param.yaml` |

FITSのファイル名、`OBJECT`、露光秒数、UTC、MJD、読み込み状態、詳細、SHA256を観測ログに記録する。当夜設定の `objects` に観測されたOBJECTを列挙する。共通または `observations.<日付>.objects` の明示ラベルを先に用い、それ以外は名前を小文字にして順に判定する。

| OBJECTの条件 | role |
| --- | --- |
| `He`、`Ar`、`Ne` で始まる | `lamp` |
| `dark` を含む | `dark` |
| `HR`、`HD`、`BD`、`Feige` で始まる | `standard` |
| 上記以外 | `science` |

自動判定と観測目的が異なる場合は、たとえば `night_param.yaml` に次のように指定する。01・02の実行時に有効なroleを観測ログの `object` 列の隣へ反映する。準備を再実行すると当夜設定を再生成する。編集後は準備の再実行を省き、役割やダークの選択を変えた場合は01から進める。 [prepare_night.py](prepare_night.py)・[night_inventory.py](src/kops/night_inventory.py)

```yaml
objects:
  "SN2026aaiv":
    role: science
  "bd174708":
    role: standard
  "He+Ar":
    role: lamp
```

## 01 前処理

| 項目 | 内容 |
| --- | --- |
| 入力 | 生FITS、当夜設定、必要に応じて保管マスター |
| 実行 | `./preprocess_2d.py 260930` または [01 Notebook](notebooks/01_preprocess_2d.ipynb) |
| 出力 | `01_preprocess/` のダーク減算済み2D FITSと当夜マスター、`records/01_preprocess/` の品質表・採用一覧、`figures/01_preprocess/` の確認図 |

`--list` は入力とダーク品質を確認する。対話端末では `--review` で確認図を開き、ダーク・減算後画像の採否を指定できる。入力例は `spec260930-0001.fits=exclude, spec260930-0002.fits=include`。実際の生FITS名に置き換える。Enterで自動判定を採用する。当夜設定に判断を残すには `preprocessing.dark_decisions` または `image_decisions` に生FITS名と `include` / `exclude` を指定する。Notebookの `DARK_DECISIONS`、`IMAGE_DECISIONS` でも指定できる。 [前処理とマスターダーク](docs/preprocessing.md)

### 01の計算手順

1. ダーク画像の判定領域から有限画素率と中央値を求める。有限画素率が既定の50%を下回る画像と、`max_dark_median` を超える画像を除く。現行の `main_param.yaml` にある3000カウントはKOPSの観測に基づく経験的な上限。判定を通過した露光10秒超のダークは、0 °Cで実測した `count = 0.53 × 露光秒 + 263` の±30%に入るか確認する。配布設定では `reference_enabled: true`。別の温度で運用する場合は、この判定を無効にするか、その温度で実測した係数を設定する。
2. 露光秒数・検出器設定・画像形状が一致する候補の中央値を比較する。各画像の中央値が群の中央値から `max(image_sigma × 1.4826 × MAD, image_floor)` を超えて離れた場合は除外する。既定値は5と10カウント。既定では採否判定を通過した候補が3枚未満の場合、群内判定は未実施として記録する。
3. 時間的に連続する撮像グループごとに、有限かつ有効な画素を選び、画素単位の反復クリッピング後に平均する。恒常的に高い画素は、各フレームの背景より高い状態が続く割合で判定する。マスターには品質情報、採用画素数 `NVALID`、平均の分散を保存する。単独ダークの代用は `allow_single` を有効にした場合に選べる。
4. 対象露出と露光時間・検出器設定・形状が一致し、温度が両方にあれば許容差も満たすマスターを選ぶ。`auto` の優先順は当夜の合成、当夜の単独代用、`master_library` に登録した外部マスター、アーカイブ。配布設定の `master_library` は `workdir/master_dark/combined/` の同梱マスターを参照する。アーカイブ内は対象日以前の観測分で作られた適合する合成版を優先し、個別版は新しい観測日から探す。`local` は当夜分、`library` は外部指定とアーカイブを使う。
5. 科学観測・標準星・比較灯から対応するマスターを画素ごとに引く。生画像と減算後を共通のスリット外領域で測る。現行の `preprocessing.image_quality.sample_regions` は `x=51〜1002, y=100〜282` と `x=51〜1002, y=631〜813`。座標は0始まりで両端を含む。有限画素不足や `residual_limit` 超過などを記録し、既定の `residual_action: hold` では異常画像を保留する。02へ渡せる画像とハッシュは `stage01_index.json` の採用一覧で確認する。

[dark_quality.py](src/kops/dark_quality.py)・[dark.py](src/kops/dark.py)・[dark_archive.py](src/kops/dark_archive.py)

## 02 一次元化

| 項目 | 内容 |
| --- | --- |
| 入力 | 01の採用済み2D FITSのうちscienceとstandard |
| 実行 | `./extract_1d.py 260930 --objects SN2026aaiv` または [02 Notebook](notebooks/02_extract_1d.ipynb) |
| 出力 | `02_extract/*_a.fits`、`records/02_extract/` のトレース・QA・実行記録、`figures/02_extract/` の確認図 |

`--list` で処理対象を確認できる。トレースの失敗図や誤追跡を確認したら、`night_param.yaml` の `objects.<OBJECT>.trace` かNotebookの `TRACE_OPTIONS` で中心や範囲を指定して再実行する。`initial_center` は0始まりの空間座標、`x_range` は分散方向の半開区間 `[start, stop)`。例えば中心が `y=410` に見える場合は `trace: {initial_center: 410, search_radius: 12}` を指定する。座標が既知なら `mode: fixed`、保存済みトレースを使う場合は天体設定の `trace_from` も選べる。 [02の実行と調整](docs/nightly_extraction.md)・[抽出の出力列](docs/extraction.md)

`--review` は処理後に成功・トレース失敗の確認図を各1枚開く。見たい露出が決まっている場合は、01のFITS名を `--review` の後に付ける。画面表示できない端末ではファイルの場所を表示する。全露出の確認図は `figures/02_extract/` に保存する。

```bash
./extract_1d.py 261006 --objects V488Sge_A --review
./extract_1d.py 261006 --objects V488Sge_A --review V488Sge_A_d6.fits
```

### 02の計算手順

1. 分散方向を選択範囲で中央値に畳み込み、空間プロファイルを作る。手指定がなければ、メディアンフィルタで平滑化したプロファイルとの差が最大の位置を初期中心とする。探索窓内の外側サンプルで背景直線を引き、残差のMADに対するピークの比で全体の有意性を判定する。
2. 分散方向を目安32 pixelのビンに分ける。トレース専用のコピーで外れ値をクリップし、各ビンの空間プロファイルの有意性を判定する。既定では閾値5、最低5ビン。`specreduce.tracing.FitTrace` が各ビンのピークをガウシアンで測り、既定2次のLegendre多項式で中心位置をフィットする。中心が探索窓を外れたり、既定の残差RMS 0.5 pixelを超えたりした場合は保留する。
3. 分散方向の各列で、トレース中心を基準に全幅10 pixelの開口を置く。開口と画素の重なり幅を重みにして有効画素を足すと `RAW_COUNTS` になる。空領域は中心から `[-25, -10]` と `[10, 25]` pixel。開口と画素を共有しない両側のサンプルに、既定ではシグマクリッピング付きの一次式を当て、開口内に積分した空のカウントを `SKY_COUNTS` とする。
4. `NET_COUNTS = RAW_COUNTS - SKY_COUNTS` を保存し、03・04へ渡す。開口の有効被覆率が既定の80%未満、または背景フィットが失敗した列の正味値はNaNになる。入力分散があれば、開口重みの二乗を掛けた和と背景モデルの分散を伝播する。入力分散がない場合、全分散 `VAR` はNaNで、空フィット由来の `SKY_VAR` は別に確認できる。トレース外挿、欠損、背景の失敗などは `DQ` に記録する。

[extraction.py](src/kops/extraction.py)・[workflow.py](src/kops/workflow.py)

## 03 波長校正

[Notebook](notebooks/03_wavelength_calibration.ipynb) と `calibrate_wavelength.py YYMMDD` は、02の抽出が成功した science / standard を処理する。天体の絞り込みは `--objects J00191270 HR718`。同夜の採用済み比較灯を各露出と同じ開口で抽出し、波長解を個別に求める。適合する比較灯が複数なら観測時刻が最も近いものを選ぶ。`--lamp-file` でファイル名を選べる。

入力は `02_extract/*_a.fits` と `01_preprocess/` の比較灯。`--plot` を付けると、今回保存できた波長校正済みスペクトルを全ページ表示する。まず `./calibrate_wavelength.py 260930 --list` で処理対象を確認できる。比較灯が複数あり、MJDの欠落や等距離で選べない場合は、例えば `--lamp-file He+Ar_d.fits` で01の成果物を指定する。

`main_param.yaml` の `wavelength` に比較灯名、線表、次数、探索半径を指定する。同じ項目を `night_param.yaml` に置くとその夜だけ上書きできる。線表のpixelは0始まり、wave_airは空気中Å、useは fit / check / ignore。既定のフィットはIRAFのHe+Ar同定図と261130のidentify記録で一致する13本にAr I 7147.042 Åと7948.176 Åを加えた15本（Ar I 9本、He I 6本）を使う。予測位置の探索窓に有意なピークが複数あればその線を保留する。CSVの `loo_residual_px` は内側の採用線を1本ずつ外して予測した内部残差。独立なcheck線を指定するまでは内挿範囲のWAVE_DQにもビット4が立つ。波長はNISTの表の値で、多重線には代表成分を用いた。線中心の系統誤差は個々の成分間隔と装置分解能に依存する。[He](https://physics.nist.gov/PhysRefData/Handbook/Tables/heliumtable2.htm)・[Ar](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable2.htm)

### 03の計算手順

1. 01のrole・装置条件と02の保存記録・ハッシュを照合する。02で保存した `TRACE_Y` と開口全幅を対応する比較灯に適用し、背景減算を無効にして分散方向の積分カウントを得る。対象のトレースは02の値を再利用する。
2. 比較灯の隣接差分から `1.4826 × MAD / √2` でノイズを推定する。ピークのprominenceが既定の5倍以上で、参照位置の既定±4 pixelに一意に対応するものを測る。最大画素とその両隣から放物線の頂点を求め、サブピクセルの線中心を得る。同一ピークを複数行が指す場合も除外する。
3. 採用線の `1 / 波長` をピクセルのLegendre多項式で最小二乗フィットする。規定は6次で、必要な採用線は次数＋3本。逆数を取って波長解とし、測定範囲内の極・折り返し・分散方向を確認する。Å残差を局所の分散絶対値で割った値がpixel残差で、採用線RMSの既定上限は0.5 pixel。
4. 内側の採用線を1本ずつ外した予測残差と、同じ採用線を結んだPCHIP補間との差を診断する。独立した `check` 線は隣接採用線の区間ごとに評価する。各ピクセルの中心と±0.5 pixelの端が両方とも採用線で支えられる範囲にあるときだけ、波長とビン端を保存する。

[wave_workflow.py](src/kops/wave_workflow.py)・[wavelength.py](src/kops/wavelength.py)・[wave_grid.py](src/kops/wave_grid.py)

### 03の出力と確認図

`workdir/YYMMDD/03_wavelength/` にネイティブピクセルのFITS、`workdir/YYMMDD/records/03_wavelength/` に線ごとのCSV、波長解と入力ハッシュのJSONを保存する。FITSの `WAVE`、`WAVE_LO`、`WAVE_HI` は空気中Åで、カウントは元のピクセルに積分されたまま。採用線の範囲をはみ出すビンはNaN。波長専用ビット `WAVE_DQ` は1が範囲外、2がPCHIPとのずれが0.5 pixel超、4が隣接採用線の区間に合格した検証線がないことを示す。元の抽出品質は引き続き `DQ` を参照する。

等間隔グリッドも必要な場合は `wavelength.grid_step_A` に幅（Å）を指定する。追加の `WAVE_GRID` 拡張は、各入力ビンとの重なりに比例して積分カウントを分配し、被覆される完全な出力ビンを昇順に保存する。幅で割ればÅあたりの密度になる。分散は重みの二乗で伝播し、隣接ビン間の共分散は格納しない。

各露出のフィット確認図 `*_wave.png` は `workdir/YYMMDD/figures/03_wavelength/` に保存する。CLIとNotebookは `overview/実行ID/` に保存したスペクトルの一覧（最大6枚／ページ）を出力する。Notebookでは各ページを表示し、`preview/` に選択した露出のプレビューも保存する。出力先を指定した場合はその直下に `figures/03_wavelength/` を作る。CLIとNotebookのフィット確認図は同じ配置。左列の上から採用波長解と参照線、Å単位の残差と採用線RMS、ピクセル単位の残差と一線除外の予測残差を表示する。右列には比較灯の全体・拡大、局所分散、PCHIPとの差を表示する。

各回の処理対象・採否と出力一覧は `wave_run_*.json` に記録する。再実行で保存に成功すると同名の成果物を更新する。失敗時は以前の成功結果を保持するので、その回の結果の選択には実行記録を使う。線の再同定に失敗したときは、取得できた比較線は `records/03_wavelength/failed/`、確認図は `figures/03_wavelength/failed/` に実行ID別に保存する。端末には集計、理由は夜別ログに出る。

## 04 強度校正

[Notebook](notebooks/04_flux_calibration.ipynb) と `calibrate_flux.py` は同じ03成果物と感度フィットを使う。標準星のマスクを適用した100 Å帯域から5・6・7次の対数Chebyshev感度を比較する。通常使う次数は `main_param.yaml` の `flux.degree` で指定し、当夜だけ変更するときは `night_param.yaml` の `flux` を編集する。

```bash
./calibrate_flux.py 260930 --objects SN2026aaiv --compare-only
./calibrate_flux.py 260930 --objects SN2026aaiv --review
./calibrate_flux.py 260930 --objects SN2026aaiv --degree 5
./calibrate_flux.py 261130 --objects J00191270 --plot
```

- `--compare-only` は比較図と帯域・RMSの記録を保存する。`--review` は感度比較図を既定の画像ビューアで開き、採用次数の入力を待つ。入力例は `6`。Enterで利用可能な設定次数を採用し、`q` で終了する。画面表示を使えない端末では保存先を表示する。`--degree` は選んだ次数を直接適用する。
- 標準星の反復露出は03の後で品質を確認して帯域合成し、感度を求める。対象は各露出を04で校正した後、同夜・同一天体のフラックス密度を合成する。個別FITSに加えて OBJECT_coadd_a_w_f.fits を保存する。合成FITSの NEXP と EXPTIME は波長ビンごとの寄与枚数と実効露光時間。
- `--no-coadd` は単露出処理。自動選択では、候補を露出単位で比較する。手動で反復露出の標準星を使う場合は `--standard` にFITS名を指定する。`--coadd-exclude FITS` で特定の03成果物を合成から外し、校正可能な個別結果は残せる。Notebookでは `COADD` と `COADD_EXCLUDE`、設定では `flux.coadd` と `flux.coadd_exclude` が対応する。
- CLIとNotebookは天体ごとに、左上に感度計算で採用した標準星のスペクトル、右上に対象の合成スペクトルを表示する。合成がない場合は右上に単一露出を表示し、露出が複数なら下段に個別のスペクトルも並べる。採用標準星の露出が複数なら左上で重ねる。CLIの `--plot` とNotebookの最終セルは全ページを表示する。ページ画像は `figures/04_flux/overview/実行ID/` に保存する。
- 04では各単露出と合成FITSに対応する2列テキストも保存する。ファイル名は日付、天体名、必要に応じて露出番号または coadd、秒数の順。例は 261016_SN2026aaiv_d1_600s.txt と 261016_bd254655_coadd_300s.txt。列は空気中波長［Å］とフラックス密度［erg s⁻¹ cm⁻² Å⁻¹］。有効点を波長の昇順で書き出す。品質フラグ・分散・波長ビン端はFITSを参照する。
- 最終FITSとテキストは `workdir/YYMMDD/result/`、感度比較のCSV・JSONと実行記録は `workdir/YYMMDD/04_flux/`、確認図は `workdir/YYMMDD/figures/04_flux/` に保存する。CLIの `--output-dir` またはNotebookの `OUTPUT_DIR` で別の出力ルートを指定できる。03の出力先を変えたときはCLIの `--wave-dir` またはNotebookの `WAVE_DIR` に03の出力ルートを指定する。
- 標準星は `standard` とラベル付けし、参照表を `main_param.yaml` の `flux.standards` に登録する。指定がないときは観測時刻とエアマスの差から自動で選ぶ。`--standard` や当夜設定で天体名を指定すると、その天体を優先する。FITS名を指定するとその1露出から感度を求める。既存観測のうち、同梱する参照表5天体分を登録している。Feige34を使った過去の観測の再解析には、例えば `--standard Feige34 --reference /path/to/feige34.fits` のように手元の参照表を指定する。当夜の既定標準星は main_param.yaml の observations.日付.flux.standard で指定できる。観測FITSの `OBJECT` に接尾辞が付く場合は、その名前を `flux.standards` に登録する。同じ星の吸収線マスクを引き継ぐ場合は、例えば `BD254655_A` の登録に `mask_object: bd254655` を設定する。[観測用標準星カタログ](reference_data/standards/CATALOG.md)・[標準星データの出所](reference_data/standards/SOURCES.md)
- `*_a_w_f.fits` の `SPECTRUM.FLUX` は空気中波長でのフラックス密度。大気消光とテルリックの補正は未適用で、結果は暫定値。品質ビットと分散の扱いは強度校正の出力仕様を参照。[04 強度校正](docs/flux_calibration.md)

### 04の計算手順

1. 03の最新の成功記録、元画像・02成果物・比較灯の照合を通ったFITSを使う。利用するビンには有限の波長と正味カウント、正の波長ビン幅、95%以上の開口被覆率、背景フィットの成功が必要。これらの成果物から登録済みの標準星を選び、校正には選んだ標準星と同じ装置設定の露出を使う。自動選択では設定次数で感度を計算でき、対象と装置設定が一致する露出数が多い候補を優先する。次に、利用できる時刻・エアマスの両方を比較できる候補を優先し、`時刻差［分］/60 + エアマス差/0.1` が最小の候補を選ぶ。差は、品質確認を通った標準星露出の露光時間加重平均と各対象露出との差の絶対値の中央値。片方が欠ける場合は分かる量だけで比較する。対象が複数ある実行でも、各対象を含めて標準星を1天体選ぶ。比較値と候補の採否は `standard_checks.selection` に記録する。CALSPECは真空波長のビン端を空気波長へ変換し、ビンの積分量を保つ密度に直す。ESOは表の波長とビン幅、IRAFのAB等級表は公表帯域幅とAB等級から換算したフラックス密度を使う。
2. 標準星の連続光を測るため、マスク範囲に重なる波長ビンを感度推定から外す。範囲は大気吸収帯、空輝線、標準星ごとの明瞭な吸収線と繰り返し現れた未同定の特徴に設定している。宇宙線候補は13 pixelの移動中央値からの正のピークで、局所ノイズの6倍以上かつ幅2.6 pixel以下を2D画像で再確認する。開口内の空間方向に集中し、繰り返し同じ検出器座標に出るものやダーク品質ビットで確認できるものは固定画素候補、単発で2Dの有意性・カウント条件を満たすものは過渡候補とする。標準星では固定画素・過渡候補を感度推定から除外し、最終スペクトルでは該当ビンに品質フラグを立てる。設定 `flux.exclude_wave_bit2` では、03の波長解とPCHIPの差が大きいビンも感度推定から除ける。
3. 4400–9700 Å内の100 Å帯域（IRAF AB表では公表帯域）で、各波長ビンの `NET_COUNTS` を帯域との重なりに比例して配分する。参照表が有効な重なりの合計が帯域幅の80%以上で、カウントと参照積分が正の帯域を使う。帯域の感度 `R` は、観測カウントの合計を露光秒数と、同じ有効区間の参照フラックス積分で割った値。
4. 同じ標準星に複数露出があれば、8帯域以上が共通する露出の組で帯域感度の比を比較する。比の対数の中央値から求めた比が既定で `1/1.5〜1.5` に収まり、相互に整合する過半数の組を一つ選べる場合に、共通帯域の感度を露光時間で重み付けして合成する。選べない場合は使用する1露出を指定する。
5. `log(R)` を5・6・7次のChebyshev多項式で最小二乗フィットする。各次数で最低限必要な帯域数は次数＋3。帯域に対する復元値と、200 Åの波長ブロックを外して予測した復元値を別々に評価する。予測RMSは候補次数に共通の内挿帯域で比較する。採用次数は設定または解析者が選ぶ。感度が定義される波長中心で `FLUX = NET_COUNTS / (EXPTIME × 波長ビン幅 × R)` を計算する。`FLUX_VAR` は入力分散に同じ係数の二乗を掛けた値。
6. 04で個別校正した同夜・同一天体・同装置設定の露出を合成する。中央値で最も波長ビン幅が広い露出を共通グリッドに選び、重なり幅に基づいてフラックス密度を移す。各出力ビンを完全に被覆できる露出に限り、露光時間で重み付けして平均する。スパイク候補のビンは合成から除外する。ビンごとの実効露光時間と寄与枚数を保存する。

[flux_workflow.py](src/kops/flux_workflow.py)・[flux_bands.py](src/kops/flux_bands.py)・[flux_masks.py](src/kops/flux_masks.py)・[flux_coadd.py](src/kops/flux_coadd.py)

## コードと関連資料

| 場所 | 内容 |
| --- | --- |
| `codes/` 直下 | 準備と01〜04の実行コマンドおよび共通設定 |
| `scripts/` | 環境構築、マスターダーク再集計、検証用コマンド |
| `notebooks/` | 工程ごとの実行・可視化 |
| `src/kops/` | CLIとNotebookで共有する処理 |
| `configs/`、`reference_data/` | 比較灯の線表、単画像抽出用設定、標準星参照表 |
| `tests/` | 回帰テスト。実行コマンドは `uv run --locked --all-extras python -m pytest -q` |

- [01 前処理](docs/preprocessing.md)
- [02 一次元抽出と出力列](docs/extraction.md)
- [04 強度校正の出力と品質フラグ](docs/flux_calibration.md)
- [専用環境とNotebookカーネル](docs/environment.md)
