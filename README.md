# KOPS pipeline

工程は **01 preprocess（2D一次処理） → 02 一次元化 → 03 波長校正 → 04 強度校正**。04の感度比較と暫定強度校正まで利用できる。
第01段階は元のdark処理の品質規則を移植し、IRAF/PyRAF・DS9本体に依存しない。

```text
KOPSpipeline/
├── codes/              # Python、設定、Notebook、専用環境
├── data/YYMMDD/spec/        # 元画像。読み取り専用として扱う
└── workdir/YYMMDD/     # master、採用2D、1D、QA、保留画像・実行記録
```

各露出の最終FITS名は工程ごとに末尾を追加する。例：

| 工程 | FITS名 |
|---|---|
| 01 preprocess | `SN2026sqf_d2.fits` |
| 02 一次元化 | `SN2026sqf_d2_a.fits` |
| 03 波長校正 | `SN2026sqf_d2_a_w.fits` |
| 04 強度校正 | `SN2026sqf_d2_a_w_f.fits` |

天体別のディレクトリは作らず、同じ日の対象星・標準星・比較灯を共有する。

[第01段階のNotebook](codes/notebooks/01_preprocess_2d.ipynb) / [第02段階のNotebook](codes/notebooks/02_extract_1d.ipynb) / [03 波長校正のNotebook](codes/notebooks/03_wavelength_calibration.ipynb) / [04 強度校正のNotebook](codes/notebooks/04_flux_calibration.ipynb) / [dark処理の設定](codes/docs/preprocessing.md) / [slit外の調査結果](codes/docs/slit_free_dark_investigation.md)

## 実行

初回に `bash codes/scripts/setup_environment.sh` で専用環境を構築する。
`codes/scripts`から:

```bash
./preprocess_2d.py 261130 --list     # rawとdark品質の確認のみ
./preprocess_2d.py 261130            # その日の2Dを一括処理
./preprocess_2d.py 261130 --review   # 採否を端末で変更
./extract_1d.py 261130               # 採用した天体画像を一次元化
./calibrate_wavelength.py 261130     # 波長校正
./calibrate_flux.py 261017 --review  # 感度比較・次数選択・保存
```

スクリプトは既存の専用Pythonを自動選択する。ルートからの `uv run --project codes --locked --all-extras kops-preprocess 261130` / `kops-extract 261130` も利用できる。

Notebookは **Python (KOPS analysis)** カーネルを使う。01 Notebookでは日付、slit外の領域、採否、外部master、確認する画像を変更して段階実行できる。02 Notebookの`OBJECTS=[]`はその日の全天体。指定すれば単天体・複数天体の全露出を選ぶ。保存は明示した場合だけ行う。

## slit外の検査とmaster選択

上下端の帯をdark・対象・標準星・比較灯で共通に測り、減算後も残差が大きい画像は保留にする。今回のKOspec試験では、対象等11枚中8枚を保存し、3枚を保留にした。900秒darkの経験上限超過は2/10枚、1800秒は3/8枚。この一晩だけでは露光時間との因果関係は確定しない。

外部masterは設定で選択できる。`auto`は通常合成 → 承認した外部master → 許可した単独代用の順。`library`なら外部masterのみ。露光時間・検出器・サイズ等を照合し、別露光へのスケーリングやレベル合わせは行わない。外部masterを使っても対象画像のslit外検査は省略しない。

## 検証データと保存先

261130は01・02の採用時点での通し試験。現在の `data/261130/spec` には元データとSHA256が一致する生FITS40枚だけを置く。準備CLI、01、02を順に実行し、現在の当夜設定で生成した結果を `workdir/261130` に保存した。01で8枚採用・3枚保留、標準星と対象星6枚のうち02で5枚抽出、J035000_d2はトレースRMS超過で停止。[今回の抽出結果とIRAFの比較](workdir/261130/iraf_comparison.png)

処理済み入力23枚と初回コピー記録は `archive/261130/before_raw_only/legacy_data`、以前の作業結果は同階層の `workdir` に保管した。旧記録内の絶対パスは当時の位置を示す。

再保存は別の出力先を指定する。第01段階を別のwork_rootで試す場合は、第02段階も同じ設定を使う。[詳しい実行方法](codes/docs/preprocessing.md)

観測前処理の準備には `codes/scripts/prepare_night.py 261130` を実行する。生成した `workdir/261130/obslog.tsv` を確認し、`workdir/261130/night_param.yaml` に標準星の指定、露出の採否、解析メモを記入する。準備を再実行すると当夜設定とobslogが初期化される。編集した設定を使うときは01または02から再実行する。保存された解析成果物は同じ出力先で更新される。各PCで普段編集するのは [main_param.yaml](codes/main_param.yaml)。未指定の項目には [default_param.yaml](codes/default_param.yaml) が適用される。[段階別の再解析規定](codes/requirements.md#個人pcでの設定と段階別の再解析)
