# PRISM for KOPS

**Version 1.1.0**

*Pipeline for Reduction and Inspection of Spectroscopic Measurements*

KOPSの生スペクトル画像から、観測日ごとに波長・強度校正済みの一次元スペクトルを作るPythonパイプラインです。観測日を指定して一括処理するCLIと、画像やフィットを確認しながら進めるJupyter Notebookがあり、どちらも共通の解析処理を使います。

## 入力と処理の流れ

一晩分の生FITSを `data/YYMMDD/spec/` にまとめます。科学観測のほかに、ダーク減算用のダーク、波長校正用のHe+Ar比較灯、強度校正用の分光標準星が必要です。適合する当夜ダークがない場合は、`workdir/master_dark/combined/` に同梱した同じ露光時間のマスターを優先します。観測した標準星に対応する参照スペクトルは設定で指定します。

| 工程 | 処理と成果物 |
| --- | --- |
| 準備 | FITSを一覧化し、観測ログ `obslog.tsv` と観測日ごとの設定 `night_param.yaml` を生成 |
| 01 前処理 | ダークの品質を確認し、採用したマスターを引いた2D画像を保存 |
| 02 一次元化 | スペクトルの中心線を追跡し、空の寄与を引いた正味カウントを `*_a.fits` に保存 |
| 03 波長校正 | 比較灯の輝線でピクセルと空気中波長を対応させ、`*_a_w.fits` に保存 |
| 04 強度校正 | 標準星から求めた感度を適用し、個別および合成スペクトルをFITSと2列TXTに保存 |

最終FITSの例は `SN2026aaiv_d4_a_w_f.fits` です。TXTは空気中波長［Å］とフラックス密度［erg s⁻¹ cm⁻² Å⁻¹］の2列です。現行の強度校正は大気消光・テルリックの個別補正前の値を出力します。

## ディレクトリ構成

```text
PRISM_for_KOPS/
├── README.md
├── codes/                 # CLI、Notebook、設定、参照データ、ガイド
├── data/YYMMDD/spec/      # 生FITS
└── workdir/
    ├── master_dark/       # 観測日をまたいで使うマスターダーク
    └── YYMMDD/
        ├── obslog.tsv、night_param.yaml、KOPS_reduction_YYMMDD.log
        ├── 01_preprocess/、02_extract/、03_wavelength/
        ├── 04_flux/、records/    # 感度比較、採否、実行記録
        ├── figures/              # 工程別の確認図
        └── result/               # 最終FITS・TXT
```

`data/` と `workdir/` は標準の配置です。実際の入出力先は `codes/main_param.yaml` の `data_root` と `work_root` で確認できます。

## 使い方

1. 初回はリポジトリのルートで `bash codes/scripts/setup_environment.sh` を実行し、専用環境とNotebookカーネルを作ります。
2. 生FITSを観測日の `spec/` に置き、`codes/` から `./prepare_night.py YYMMDD` を実行します。観測ログと当夜設定を確認し、必要に応じて天体の分類やダークの選択を調整します。
3. CLIでは `./prism_KOPS.py YYMMDD` で01から04まで一括実行できます。工程ごとに確認する場合は各CLIコマンドまたはNotebookを使います。校正結果は `result/`、採否やフィットの確認図は `figures/` にあります。

## 更新方法

クローン済みのリポジトリのルートで、手元の変更を確認してから `main` の更新を取り込みます。

```bash
git status --short --branch
git switch main
git pull --ff-only origin main
```

`codes/main_param.yaml` だけを手元で編集している場合は、その変更を一時退避して更新できます。

```bash
git stash push -m "Local PRISM settings" -- codes/main_param.yaml
git pull --ff-only origin main
git stash pop
```

設定に競合が出たら `codes/main_param.yaml` を開き、手元の入出力パスと取り込んだ設定を確認してから保存してください。`codes/uv.lock` が更新されたときは `bash codes/scripts/setup_environment.sh` を再実行します。Notebookを開いたまま更新したときは、カーネルを再起動して先頭のセルから実行します。

- [初めて使う人向けの手順](codes/USAGE_first.md)
- [工程別の使い方とアルゴリズム](codes/USAGE.md)
- [標準星の参照データと出所](codes/reference_data/standards/SOURCES.md)
- [同梱マスターダークの収録内容と使い方](workdir/master_dark/README.md)
