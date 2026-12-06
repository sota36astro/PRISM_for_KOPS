# 日付と天体で一次元抽出を実行する

KOPS 0.3.0 / 2026年12月2日

## 配置と入力

`codes`、`data/YYMMDD/spec`、`workdir/YYMMDD`を同じ親ディレクトリへ置く。設定ファイルは `codes/main_param.yaml`。パスはこのファイルのある場所を基準に解決するため、呼び出し時の作業ディレクトリに依存しない。

| 設定 | 既定値 | 役割 |
| --- | --- | --- |
| `data_root` | `../data` | 読み取り用の生データのルート |
| `work_root` | `../workdir` | dark処理の出力と新しい成果物のルート |
| `date_directory` | `{date}/spec` | 生FITSの入力先 |
| `work_date_directory` | `{date}` | 当夜の設定と処理結果の保存先 |
| `defaults.trace` | Gaussian FitTrace、2次Legendre等 | 共通trace設定 |
| `defaults.extraction` | 幅10 pixel、sky減算等 | 共通抽出設定 |
| `objects` | 空 | FITS OBJECTごとのrole・trace・背景等の上書き |
| `observations` | 空 | 日付ごとの入力先・除外画像・共通設定・天体設定 |

読み込み順は `codes/default_param.yaml` → `codes/main_param.yaml` → `workdir/日付/night_param.yaml`。旧レイアウトは `--settings codes/pipeline.yaml` を明示したときに利用できる。

選択対象は指定日の直下にある、primary HDUが2Dで `SPREDUCE=DARKSUB` のFITS。`workdir/日付`を先に探し、次に`data/日付/spec`を探す。同名の処理済み画像はworkdirを優先し、重複を実行記録へ残す。再帰検索はしない。生画像、master dark、一次元化済み画像等は対象外。空のOBJECTは自動でファイル名から推測しない。

観測日はフォルダ名で選ぶ。現在の入力の`DATE`は処理日なので、観測日の判定には使わない。日付は `261130`、`20261130`、`2026-11-30`の形式を受け付け、配置はすべて`261130`へ正規化する。

入力がrawだけの場合は、先に既存dark処理を実行する。その出力を同日のworkdirへ置く。異常にdarkが高い画像は前段で除外する。一次元化で除外基準を緩めたり、dark減算をもう一度実行したりはしない。

## CLI

パイプライン全体のルートから:

```bash
uv run --project codes --locked --all-extras kops-extract 261130
uv run --project codes --locked --all-extras kops-extract 261130 --objects J00191270
uv run --project codes --locked --all-extras kops-extract 261130 --objects J00191270 HR718
uv run --project codes --locked --all-extras kops-extract 261130 --list
```

`codes`内からなら `uv run --locked --all-extras python scripts/extract_1d.py 261130` でも同じ処理になる。

天体名はFITSの`OBJECT`に対して完全一致で選び、大文字・小文字と前後の空白を区別しない。指定しなければ標準星を含む全science/standard画像。指定した天体の全露出を選び、露出合成は行わない。存在しない天体を指定した場合は一覧を示して処理前に停止する。候補確認には`--list`を使う。

一枚が入力・trace・抽出・保存で失敗しても、残りの画像は処理する。終了コードは全画像保存成功なら0、画像ごとの失敗があれば1、日付・天体名・設定等のエラーなら2。失敗画像のスペクトルを生成できた扱いにはしない。

既存の解析成果物は既定で上書きする。再計算の保存先を変える場合:

```bash
uv run --project codes --locked --all-extras kops-extract 261130 \
  --objects J00191270 HR718 --output-dir workdir/261130/recheck
```

CLIの`--output-dir`だけは呼び出し時の作業ディレクトリが基準。生データ側への出力は拒否する。

## 天体・日付別の調整

ディレクトリを分ける代わりに、設定で対応関係を持たせる。

```yaml
objects:
  HR718:
    role: standard
    extraction:
      background_intervals: [[-10, -6], [6, 10]]
      min_background_pixels: 6
observations:
  "261130":
    exclude_files: [J00191270_d1.fits]
    defaults:
      trace:
        x_range: [80, 1000]
    objects:
      J00191270:
        trace:
          initial_center: 453.3
```

優先順位は、共通defaults、日付別defaults、天体別設定、Notebookの明示的な共通上書き。天体設定は共通`objects`とその日付の`objects`を統合する。保存traceを天体に指定した場合は、継承したtrace推定設定を置き換える。位置の自動合わせは行わないため、別天体・別露出への流用は確認が必要。

比較灯は画像内の天体を自動traceする対象ではない。`role: arc`や比較灯を示すヘッダー・名称で識別し、日付バッチの自動traceから除外する。対応する天体の保存traceを指定した、既存の単画像設定で抽出する。

```bash
uv run --project codes --locked --all-extras python codes/scripts/extract_1d.py \
  --config codes/configs/extract_hear.yaml
```

従来の `--config` による単画像モードも維持する。日付モードと同時には指定しない。

## Notebook

`codes/notebooks/02_extract_1d.ipynb`の設定セル:

```python
DATE = '261130'
OBJECTS = []  # 全天体
# OBJECTS = ['J00191270', 'HR718']
OUTPUT_DIR = None  # 同日のworkdir
SAVE_RESULTS = False
TRACE_OPTIONS = {}
EXTRACTION_OPTIONS = {}
```

入力一覧、trace、背景減算と抽出、露出ごとの図、保存済みCLI結果との比較、保存の順に進める。失敗画像は状態と理由を表に残す。設定を変えたら、設定セルとそれ以降を再実行する。再trace前に前回のtrace・抽出結果を消すため、失敗後に古い結果を保存しない。

CLIとNotebookは `ExtractionSession` と `ExtractionBatch` から同じ処理関数を呼ぶ。Notebookの通常実行は保存しない。`SAVE_RESULTS=True`のときだけ成果物と実行記録を保存する。

## 共有workdirの内容

```text
workdir/261130/
├── dark減算済みの画像やmaster品質情報（前段で配置）
├── J00191270_d2_a.fits
├── J00191270_d2_trace.json
├── J00191270_d2_qa.json
├── J00191270_d2_diagnostics.png
├── HR718_d2_a.fits
├── HR718_d2_trace.json
├── He+Ar_d_a.fits
└── extraction_run_日時_識別子.json
```

名前には入力FITSのbasenameを使い、天体サブディレクトリを作らない。実行記録に日付、入力元、指定天体、選択・除外、各画像の状態・理由・成果物を保存する。標準星・対象星・比較灯を同じ観測日のファイルとして参照できる。

## 検証

43テストが成功。日付形式、全天体・単天体・複数天体、未検出天体、raw画像・比較灯の除外、workdir優先、ローカル設定、共通出力先、処理の途中失敗、上書き防止、CLIとNotebook相当の段階実行、保存traceと共通設定の組み合わせ等を確認した。従来の数値・分散・入出力・IRAF比較試験も含む。

コピーした63 FITSは元ファイルとSHA256が一致し、参照するdarkの品質マップもコピー先だけで解決できる。日付だけのCLIは3天体・8露出を選び、5露出を保存。J035000の3露出は現在のtrace条件で失敗し、理由を一覧に記録して他の処理を継続した。既知の異常画像J00191270_d1はテスト設定で明示的に除外した。

Notebookは全体指定とJ00191270・HR718の複数指定の両方を、新規の専用カーネル・別作業ディレクトリから実行。いずれも8コードセルが完了し、5枚の診断図とCLIとの数値一致を確認した。記録は `codes/test_outputs/date_workflow/`。

今の配置への移行に合わせて専用環境を `codes/.venv` に再構築し、同名の `kops-analysis` カーネルを更新した。依存パッケージは同じuv.lockで固定されている。移行前の出力は `codes/test_outputs/` に保持した。

## CLI表示

端末には工程・画像別結果・件数を表示し、詳細は観測日のログに追記する。

同名の成果物は今回の計算が成功した場合に更新する。今回の成否と図のパスは実行記録から確認できる。

## 第01段階を実行した日

0.4.0では同日の`stage01_index.json`があれば、その採用一覧を使う。raw側に残った以前のDARKSUBや、保留した画像は再投入しない。第01段階の保存途中・出力欠落・変更を検出したら停止する。[第01段階の説明](preprocessing.md)を参照。
