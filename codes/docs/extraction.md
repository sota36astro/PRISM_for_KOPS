# 一次元抽出の使い方

2026年12月2日の0.3.0で`codes`・`data/日付`・`workdir/日付`の配置と日付・天体指定を追加した。現在の起動・配置・設定は[日付単位の処理](nightly_extraction.md)を参照。以下の単画像設定や数値処理の説明も利用できる。

実装日 2026年12月2日

既存dark処理が出力した2D FITSから、traceの推定、空背景の推定と減算、部分ピクセルを扱うboxcar抽出を行う。元の分散方向のピクセルを保持し、波長校正・強度校正・露出時間での規格化はこの段階では行わない。

## 起動

[専用環境の手順](environment.md)でPython 3.12系の`.venv`を構築し、`uv.lock`の固定依存で実行する。specreduceも専用環境へ自動で導入する。IRAF/PyRAFとDS9本体はこの段階の実行には不要。

開発先で以下を実行する。

```bash
uv run --locked --all-extras python scripts/extract_1d.py --config configs/extract_j00191270.yaml
uv run --locked --all-extras python scripts/extract_1d.py --config configs/extract_hr718.yaml
uv run --locked --all-extras python scripts/extract_1d.py --config configs/extract_hear.yaml
```

比較灯の例は、最初のコマンドで保存した対象星のtraceを読み込む。標準星の位置で比較灯を抽出する場合は、標準星のtraceと別の出力先を指定した設定を用意する。比較灯から点源のtraceを自動検出しない。

別の露出・出力先で実行する例は次のとおり。既存の解析成果物は既定で上書きする。

```bash
uv run --locked --all-extras python scripts/extract_1d.py \
  --config configs/extract_j00191270.yaml \
  --input /home/sotagoto/iriki/KOspec/J00191270/261130/spec/J00191270_d3.fits \
  --output-dir test_outputs/my_extraction
```

YAML内の相対パスはYAMLファイルの所在が基準。CLIで上書きしたパスは起動時の作業ディレクトリが基準になる。観測データのディレクトリから実行する必要はない。`--no-plot`で画像出力を省略できる。

## 設定で調整する項目

| 項目 | 意味 |
| --- | --- |
| `trace.initial_center` | 探索開始の空間座標。0始まり。未指定なら空間プロファイルから探索 |
| `trace.mode` | `auto`はspecreduce.FitTraceのGaussian中心とLegendre曲線、`fixed`は指定位置で固定 |
| `trace.x_range` | trace推定に使う分散方向の範囲 `[start, stop)`。範囲外は外挿フラグ付きで残す |
| `trace.bin_width` | trace推定binの目安の列数。bin数を切り上げ計算してほぼ等分する。出力はビニングしない |
| `trace.degree` | traceのLegendre多項式の次数。IRAFの項数とは異なる |
| `trace.min_snr` / `trace.max_rms` | binのピークsignificanceと、中心位置に対する曲線fitのRMSの採用条件 |
| `trace.clip_sigma` | trace推定専用の外れ値mask。既定5、`null`で無効。抽出画像・maskは変更しない |
| `trace_from` | 保存済みtraceのJSON。`trace`設定との同時指定はしない |
| `extraction.aperture_width` | 空間方向の全幅。中心から左右に半分ずつ取る |
| `extraction.background_intervals` | traceからの相対座標で指定する空背景領域 |
| `extraction.background_degree` | 背景モデル。0は定数、1は傾きを含む直線 |
| `extraction.background_sigma` | 背景画素の外れ値除外。`null`で無効化 |
| `extraction.min_background_pixels` | 背景fitに必要な独立画素数 |
| `extraction.min_coverage` | アパーチャの有効面積割合の下限。下回る列はNET_COUNTSをNaNにする |

背景領域をアパーチャと重ねる設定は拒否する。境界画素が両方にかかる場合も、その画素を独立な背景データとして重複使用しない。欠損した点源の光を面積比で推測して増やさず、実際に利用できた部分だけ積算する。

## 保存される結果

入力が`J00191270_d2.fits`の場合、指定出力先に次を作る。

| ファイル | 内容 |
| --- | --- |
| `J00191270_d2_a.fits` | `SPECTRUM`表と`DQDEF`表を持つ1D FITS |
| `J00191270_d2_trace.json` | 別の露出や比較灯に渡せるtraceと、その元画像・形状・座標規則 |
| `J00191270_d2_qa.json` | QA、設定、元画像・品質参照のSHA256、利用パッケージの版 |
| `J00191270_d2_diagnostics.png` | 画像全体とtrace周辺の拡大図への重ね描き、空間プロファイル、trace fit、抽出結果、coverage |

`SPECTRUM`の主な列は`PIXEL`、`TRACE_Y`、`RAW_COUNTS`、`SKY_COUNTS`、`NET_COUNTS`、`VAR`、`SKY_VAR`、`COVERAGE`、`NBG`、`DQ`、`DARK_DQ`。`PIXEL`と`TRACE_Y`は0始まりのピクセル中心。`NET_COUNTS`が背景減算後の値で、秒あたりやÅあたりには変換していない。

`VAR`は入力の分散がある場合、アパーチャの重みと背景fitの共分散を伝播したもの。分散画像がなければNaNを保存し、`VAR_UNKNOWN`を付ける。`SKY_VAR`だけは背景の残差から推定できる場合があるが、対象光子・読み出し雑音を含む総分散ではない。

外部の分散画像はYAMLの`variance_reference`で指定できる。`VAR`拡張を持つ入力も読める。値の単位は入力画像の単位の二乗であることが必要。ゲイン等が未知の現在の入力から電子数のPoisson分散を捏造しない。分散を提供した場合の計算も、採用したtrace・背景モデルと独立な画素誤差を条件とする。

## 確認図の全体図と拡大図

確認図の左側に全入力画像、右側に元の6パネルを置く。左側はx・yのピクセルを同じ縮尺で表示して元画像の縦横比を保ち、全ての空間・分散ピクセルを表示する。trace中心は赤、apertureはオレンジ、sky領域は水色。ピンクの破線枠が右側の6パネルの左上にある拡大図の範囲に対応する。全体図・拡大図ともDS9の`bb`配色を使う。全体図はasinh、拡大図は独立した表示範囲のlinear表示とする。表示のストレッチは抽出値に影響しない。

拡大図はtrace周囲約40ピクセルを基本とし、広いapertureやsky領域を指定した場合は、それらが入るよう範囲を広げる。背景減算を無効にした比較灯などでは、skyのマークは表示しない。

トレースに失敗した露出も02 Notebookの診断図セルで表示する。左の全体像に初期中心（緑）、探索窓（水色）、拡大範囲（紫）を示し、右に得られたビンの検出S/N、フィット結果、停止理由を表示する。CLIは出力先の `trace_failures/` に露出別PNGを保存し、日付指定時は実行記録にもパスを残す。`--no-plot` で図の保存を省略できる。

CLIの保存PNGとNotebookは同じ描画関数を使う。既にNotebookを開いている状態でコードを更新した場合は、専用カーネルを再起動して全セルを再実行すると新しい図が反映される。全体図は対象の位置確認を助けるもので、天体の同定が自動で検証済みになるわけではない。

## 既存 dark の品質情報

`DQFILE`・`NVFILE`は入力画像の所在を基準に解決する。既存BPMの2/4/8は無効、1/16/32は注意情報として扱い、元のビットは`DARK_DQ`へ別に保持する。`NVALID=0`の画素も抽出から除く。品質参照が読めない場合は注意を残し、品質が揃った扱いにしない。

FITSヘッダーにカウント単位がない場合は、検出器から得たカウントとして保持する。ADUや電子数への変換は仮定しない。既存darkの減算を重ねて実行することもない。

## Notebook で確認する

[`02_extract_1d.ipynb`](../notebooks/02_extract_1d.ipynb)を開き、**Python (KOPS analysis)** カーネルを選んで再起動し、先頭から実行する。入力・設定、trace、背景減算と抽出、診断図、保存済みCLIとの比較、保存の7コードセルがある。

初期設定はJ00191270の2露出目。`CONFIG_PATH`を`extract_hr718.yaml`へ変えれば標準星でも確認できる。`TRACE_OPTIONS`や`EXTRACTION_OPTIONS`を変更したら、そのセルから先を再実行する。保存は`SAVE_RESULTS=True`の場合だけ行い、指定した新しい出力先に設定と結果をまとめる。

Notebook環境を別に用意する場合の依存関係は`pyproject.toml`の`notebook` extraに定義した。コードとNotebookは同じ共通モジュールを呼ぶ。CLI結果との比較は条件を変えた場合には一致しなくてよいので、変更内容と差を確認する。

## 検証済みの範囲と残る作業

合成データで部分ピクセル、背景の傾きと外れ値、欠損、画像端、trace推定と失敗、既知分散のMonte Carlo比較、品質参照、FITS往復、上書き防止等を確認した。テストは次で実行する。

```bash
uv run --locked --all-extras python -m pytest -q
```

2026年12月2日のFitTrace導入後の環境では26件が成功。うち2件はローカルのIRAF抽出との回帰比較で、データのない環境ではskipする。一次元抽出Notebookは新しいJupyterカーネルで全セルを実行し、初期設定のNET_COUNTSとDQがCLIに一致すること、図が表示されることを確認した。

FitTraceでは対象星の2・3露出目、標準星3露出、比較灯を抽出した。対象星の1露出目は高背景でtraceが不安定となり停止した。異常にdarkが高い画像は前段のdark処理で除外する方針とする。標準星2露出目の3列は背景画素不足等でNaNとなり、QAに記録した。詳細は[移行の検証結果](specreduce_validation.md)を参照。

この基本版では最適抽出、アパーチャ内の宇宙線の自動除去、trace位置誤差・較正誤差などの全系統誤差の伝播は行っていない。孤立したスパイクは診断で確認する。波長校正・強度校正・複数露出の合成は次段階で追加する。
