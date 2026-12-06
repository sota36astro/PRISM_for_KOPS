# KOPS 分光解析コード

KOPS 0.4.0。第01段階で既存darkの規則を移植した2D一次処理を行い、第02段階でspecreduce.FitTraceによるtrace推定、sky減算、部分ピクセルを扱うboxcar一次元抽出を実行する。03で比較灯を使って各露出の波長を校正する。04で公開標準星の参照表を用いて強度校正する。CLIとNotebookは同じ処理を使う。

配置は親ディレクトリの[README](../README.md)を参照。コードはここ、入力は`../data/YYMMDD/spec`、前段dark処理の出力と成果物は`../workdir/YYMMDD`。天体別のディレクトリは作らない。

## 実行

この`codes`内で:

```bash
bash scripts/setup_environment.sh
uv run --locked --all-extras kops-preprocess 261130
uv run --locked --all-extras kops-extract 261130
uv run --locked --all-extras kops-extract 261130 --objects J00191270 HR718
uv run --locked --all-extras kops-extract 261130 --list
./scripts/calibrate_wavelength.py 261130
uv run --locked --all-extras jupyter lab notebooks/03_wavelength_calibration.ipynb
uv run --locked --all-extras jupyter lab notebooks/02_extract_1d.ipynb
```

`scripts/prepare_night.py YYMMDD` で、生FITSの `OBJECT` が一晩分 `workdir/YYMMDD/night_param.yaml` の `objects` に列挙される。prepareは全OBJECTの `role` に役割を仮入力する。個別設定があれば優先し、それ以外はOBJECT名を大文字・小文字を区別せず上から順に判定する。① `He` を含む → `lamp`、② `dark` を含む → `dark`、③ `HR`・`HD`・`BD` で始まる → `standard`、④ それ以外 → `science`。01の前に例外だけ編集する（例：標準星として使うFeige34は `standard`）。prepareを再実行すると `night_param.yaml`（手動ラベル、メモ、採否を含む）と `obslog.tsv` を再生成する。編集後は01・02から再実行する。01 Notebookの全セルを再実行する場合は `RUN_PREPARE=False` で当夜設定を引き継ぐ。01と日付指定の02は開始時に `obslog.tsv` の各露出の `role` 列を更新する。01はdarkをマスター作成に使い、02はscienceとstandardを自動抽出する。lampは対応する保存トレースを使った比較灯抽出に回せる。

準備・01・02のCLIは、工程、画像ごとの処理結果、保存・失敗件数を端末に表示する。対話端末では処理済み件数を進捗バーで更新する。詳細な品質統計、失敗理由、成果物の場所は `workdir/YYMMDD/KOPS_reduction_YYMMDD.log` に実行ごとに追記する。`--output-dir` 指定時はその出力先にログを置く。`--list` は一覧表示のみ。単画像の `--config` は入力の観測日ディレクトリまたはFITSの観測日を使い、日付不明の場合は `KOPS_reduction_undated.log` に記録する。

Notebookは **Python (KOPS analysis)** カーネルを選ぶ。設定セルの`DATE`と`OBJECTS`を入力し、空リストなら全天体。共通設定は `main_param.yaml`、観測日別の調整は `workdir/日付/night_param.yaml` で行う。

- [第01段階の2D前処理Notebook](notebooks/01_preprocess_2d.ipynb)
- [ダーク判定の測定帯をスライダーで試すNotebook](notebooks/01_test_dark_bands.ipynb)
- [一次元抽出Notebook](notebooks/02_extract_1d.ipynb)
- [第01段階の実行済みNotebook](test_outputs/stage0_cli/00_preprocess_2d.final.executed.ipynb)
- [第01段階から接続した第02段階の実行済みNotebook](test_outputs/stage0_pipeline/01_extract_1d.executed.ipynb)
- [移植前・全体指定での実行済みNotebook](test_outputs/date_workflow/01_extract_1d.all.executed.ipynb)
- [移植前・複数天体指定での実行済みNotebook](test_outputs/date_workflow/01_extract_1d.selected.executed.ipynb)

日付・天体選択、保存先、失敗時の扱いは[日付単位の処理](docs/nightly_extraction.md)を参照。従来の単画像`--config`も利用でき、比較灯は対応する天体の保存traceを明示して抽出する。

各工程の最終FITSは、01のファイル名に02で `_a`、03で `_w`、04で `_f` を順に追加する。例：`SN2026sqf_d2_a_w_f.fits`。03は旧形式の02成果物 `*_1d.fits` も読み込み、校正結果は新しい `*_a_w.fits` で保存する。

## 03 波長校正

[Notebook](notebooks/03_wavelength_calibration.ipynb) と `scripts/calibrate_wavelength.py YYMMDD` は、02の抽出が成功した science / standard を処理する。天体の絞り込みは `--objects J00191270 HR718`。同夜の採用済み比較灯を各露出と同じ開口で抽出し、波長解を個別に求める。適合する比較灯が複数なら観測時刻が最も近いものを選ぶ。`--lamp-file` でファイル名を選べる。

`main_param.yaml` の `wavelength` に比較灯名、線表、次数、探索半径を指定する。同じ項目を `night_param.yaml` に置くとその夜だけ上書きできる。線表のpixelは0始まり、wave_airは空気中Å、useは fit / check / ignore。既定のフィットはIRAFのHe+Ar同定図と261130のidentify記録で一致する13本にAr I 7147.042 Åと7948.176 Åを加えた15本（Ar I 9本、He I 6本）を使う。予測位置の探索窓に有意なピークが複数あればその線を保留する。CSVの `loo_residual_px` は内側の採用線を1本ずつ外して予測した内部残差。独立なcheck線を指定するまでは内挿範囲のWAVE_DQにもビット4が立つ。[未同定線の候補と実測プロファイル](docs/hear_candidates.md)と[15線での次数比較](docs/hear_degree_comparison.md)を参照。波長はNISTの表の値で、多重線には代表成分を用いた。線中心の系統誤差は個々の成分間隔と装置分解能に依存する。[He](https://physics.nist.gov/PhysRefData/Handbook/Tables/heliumtable2.htm)・[Ar](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable2.htm)

`workdir/YYMMDD/wavelength/` にネイティブピクセルのFITS、線ごとのCSV、波長解と入力ハッシュのJSONを保存する。FITSの `WAVE`、`WAVE_LO`、`WAVE_HI` は空気中Åで、カウントは元のピクセルに積分されたまま。採用線の範囲をはみ出すビンはNaN。波長専用ビット `WAVE_DQ` は1が範囲外、2がPCHIPとのずれが0.5 pixel超、4が隣接採用線の区間に合格した検証線がないことを示す。元の抽出品質は引き続き `DQ` を参照する。

等間隔グリッドも必要な場合は `wavelength.grid_step_A` に幅（Å）を指定する。追加の `WAVE_GRID` 拡張は、各入力ビンとの重なりに比例して積分カウントを分配し、被覆される完全な出力ビンを昇順に保存する。幅で割ればÅあたりの密度になる。分散は重みの二乗で伝播し、隣接ビン間の共分散は格納しない。

各露出のフィット確認図 `*_wave.png` は `workdir/YYMMDD/figures/03_wavelength/` に保存する。Notebookは同じディレクトリの `preview/` に個別のプレビュー図、`overview/実行ID/` に今回保存した全天体・全露出のスペクトル一覧（最大6枚／ページ）を保存し、各ページを表示する。出力先を指定した場合はその直下に `figures/03_wavelength/` を作る。CLIとNotebookのフィット確認図は同じ配置。左列の上から採用波長解と参照線、Å単位の残差と採用線RMS、ピクセル単位の残差と一線除外の予測残差を表示する。右列には比較灯の全体・拡大、局所分散、PCHIPとの差を表示する。

各回の処理対象・採否と出力一覧は `wave_run_*.json` に記録する。再実行で保存に成功すると同名の成果物を更新する。失敗時は以前の成功結果を保持するので、その回の結果の選択には実行記録を使う。線の再同定に失敗したときは、取得できた比較線は波長校正出力の `failed/`、確認図は確認図ディレクトリの `failed/` に実行ID別に保存する。端末には集計、理由は夜別ログに出る。

## 04 強度校正

[Notebook](notebooks/04_flux_calibration.ipynb) と `scripts/calibrate_flux.py` は同じ03成果物と感度フィットを使う。標準星のマスクを適用した100 Å帯域から5・6・7次の対数Chebyshev感度を比較し、既定は6次。観測日の `night_param.yaml` の `flux` で個別に上書きできる。

```bash
./scripts/calibrate_flux.py 261017 --objects SN2026sqf --compare-only
./scripts/calibrate_flux.py 261017 --objects SN2026sqf --review
./scripts/calibrate_flux.py 261017 --objects SN2026sqf --degree 5
./scripts/calibrate_flux.py 261130 --objects J00191270
```

- `--compare-only` は比較図と帯域・RMSの記録を保存する。`--review` は図のパスを表示して採用次数の入力を待つ。`--degree` は選んだ次数を直接適用する。
- 標準星の反復露出は03の後で品質を確認して帯域合成し、感度を求める。対象は各露出を04で校正した後、同夜・同一天体のフラックス密度を合成する。個別FITSに加えて OBJECT_coadd_a_w_f.fits を保存する。合成FITSの NEXP と EXPTIME は波長ビンごとの寄与枚数と実効露光時間。
- --no-coadd は単露出処理。--coadd-exclude FITS で特定の03成果物を合成から外し、校正可能な個別結果は残せる。Notebookでは COADD と COADD_EXCLUDE、設定では flux.coadd と flux.coadd_exclude が対応する。
- Notebookの最終セルで、今回校正できた各露出と合成スペクトルを一覧表示する。ページ画像は `figures/04_flux/overview/実行ID/` に保存する。
- 04では各単露出と合成FITSに対応する2列テキストも保存する。ファイル名は日付、天体名、必要に応じて露出番号または coadd、秒数の順。例は 261016_SN2026aaiv_d1_600s.txt と 261016_bd254655_coadd_300s.txt。列は空気中波長［Å］とフラックス密度［erg s⁻¹ cm⁻² Å⁻¹］。有効点を波長の昇順で書き出す。品質フラグ・分散・波長ビン端はFITSを参照する。
- 書き出し先は `workdir/YYMMDD/flux/`、図と比較CSV・JSONは `workdir/YYMMDD/figures/04_flux/`。`--output-dir` で別版を残せる。03の出力先を変えたときは `--wave-dir` で読む場所を指定する。
- 標準星は `standard` とラベル付けし、参照表を `main_param.yaml` の `flux.standards` に登録する。標準星が複数天体ある場合は `--standard` に天体名を指定する。FITS名を指定するとその1露出から感度を求める。既存観測の標準星6天体分を登録している。当夜の既定標準星は main_param.yaml の observations.日付.flux.standard で指定できる。[標準星データの出所](reference_data/standards/SOURCES.md)
- `*_a_w_f.fits` の `SPECTRUM.FLUX` は空気中波長でのフラックス密度。大気消光とテルリックの補正は未適用で、結果は暫定値。品質ビットと分散の扱いは設計を参照。[04 強度校正](docs/flux_calibration_design.md)

## 検証と制限

```bash
uv run --locked --all-extras python -m pytest -q
```

第01・第02段階を含む70テストが成功。01 Notebookは8セル・3図でCLIと一致した。第01段階は8画像を保存し、異常な3画像を保留。第02段階へ渡す天体画像は6露出となり、5露出を抽出できた。J035000の正常背景の1露出はtrace品質条件を満たさず、失敗理由を記録した。

第01段階は同日の全raw 2Dを一括処理し、採用したDARKSUBだけを第02段階へ渡す。保存するたびに同名の解析成果物を上書きする。別版を残す場合は`--output-dir`またはNotebookの`OUTPUT_DIR`で別の場所を指定する。元画像の変更、darkの再減算、宇宙線の自動除去、最適抽出は行わない。分散未提供なら総分散はNaNとして残す。

## 文書

| 文書 | 内容 |
| --- | --- |
| [第01段階の処理と設定](docs/preprocessing.md) | raw・dark品質、外部master、保留と採用一覧 |
| [slit外の調査結果](docs/slit_free_dark_investigation.md) | 長時間露光と上下端の背景異常 |
| [日付単位の処理](docs/nightly_extraction.md) | 現在のCLI・Notebook・配置と設定 |
| [抽出の詳細](docs/extraction.md) | aperture、sky、Net、DQ、coverage |
| [専用環境](docs/environment.md) | uv、固定依存、カーネル登録 |
| [FitTraceの導入・検証](docs/specreduce_validation.md) | trace実装の変更と初期比較 |
| [公開trace実装の調査](docs/trace_methods.md) | specreduce・ASPIRED・PypeIt・IRAF |
| [実現可能性](feasibility.md) | 公開ソフトの比較と構成選定 |
| [構成設計](architecture.md) | 一次元抽出・波長・強度校正の分担 |
| [04 強度校正の設計](docs/flux_calibration_design.md) | 公開実装との比較、初期フィット、検証手順 |
| [標準星参照データの出所](reference_data/standards/SOURCES.md) | 配布元、版、原典、取得ファイルのハッシュ |
| [要件](requirements.md) / [受入条件](acceptance.md) | 全体パイプラインの目標と未完の範囲 |

`input_facts.json`・`input_manifest.csv`・`testdata.local.yaml`は初期調査時点の記録。初回コピーの記録は`../archive/261130/before_raw_only/legacy_data/copy_manifest.json`。現在は`data/261130/spec`に生FITS40枚のみを置く。
