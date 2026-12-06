# 第01段階: 2D画像の一次処理とdark品質検査

KOPS 0.4.0 / 2026年12月3日

既存の `~/iriki/kSIRIUS/data/code/spectra_dark.py` と `spectra_dark_quality.py` の処理を移植した。撮影順・連番・UTC日付・検出器条件でのdark撮影群、画像の中央値/MAD判定、画素クリッピング、NVALID/BPM、単独代用の規則を継承する。PyRAFの和÷採用枚数と減算はNumPyに置き換えた。IRAF・DS9本体は不要。元のスクリプトと生FITSは変更していない。

工程は、01 2D一次処理 → 02 一次元抽出 → 03 波長校正 → 04 強度校正。現在の第01段階はdark処理・品質検査・記録を実装しており、bias/flat等の追加較正は未実装。

## 日付単位のCLI

`codes/scripts`で:

```bash
./preprocess_2d.py 261130 --list
./preprocess_2d.py 261130
./preprocess_2d.py 261130 --review
```

日付だけで、その日の全raw 2D画像を一括処理する。dark以外の対象星・標準星・比較灯もすべて含む。`--list`は統計と一覧のみで保存しない。`--review`は端末で採否を変更できる。専用環境が構築済みなら、スクリプトは起動時に専用Pythonを選ぶ。環境を自動インストールする処理は行わない。

ルートからは `uv run --project codes --locked --all-extras kops-preprocess 261130` でもよい。

入力は `data/日付/spec`。`SPREDUCE`が付いた処理済み画像や2D以外は再処理しない。出力は `workdir/日付`。`--output-dir`で変更できるが、第02段階と自動連携するには、その出力先を`work_root/日付`として共有する設定が必要。検証用の別work_rootでの連携も試験済み。

同じ出力先に再保存するとマスター、DARKSUB画像、採用一覧を更新する。前回採用された画像が今回は保留・失敗になった場合、02は最新版の採用一覧にある画像だけを使う。

## slit外の測定領域

検出器の上下端に同じ幅の帯を設け、外周の不安定な端を避ける。既定は:

```yaml
preprocessing:
  quality:
    stat_mode: edges
    spatial_axis: 0
    edge_rows: 64
    edge_trim: 8
    dispersion_trim: 8
```

1032×1056の画像なら、0始まりで下端y=8..71、上端y=960..1023、x=8..1047。両帯の中央値と上下別の中央値を保存し、確認図に水色の枠を描く。画面では原画像の縦横比とDS9のbb配色を使い、数値は元の検出器カウントのまま。電子数・ADUへの変換を仮定しない。

この領域が実際にslit・散乱光・overscan等の影響を受けていないかは装置と画像で確認する。`section: 'x1:x2,y1:y2'`は1始まり・両端を含む領域指定で、指定時はdarkの統計領域を置き換える。`spatial_axis: 1`なら帯は列方向になる。出力画像の切り出しは行わない。

## dark画像の採否

1. 判定領域の有限画素数と画像中央値を調べる。
2. 設定した装置の独立な経験基準があれば、許容範囲で判定する。
3. 露光時間・画像サイズ・検出器設定が同じプール内で、既存の中央値/MAD検査を行う。
4. 採用画像に既存の画素単位クリッピングを適用し、有効な画素の和をNVALIDで割る。

既存コードの `0.55 × EXPTIME + 200`、±30%はKOspec試験用の経験式としてローカル設定へ移した。普遍的な暗電流の理論式とは扱わない。公開設定の`reference_enabled`はfalse。今回のS12071データを使うローカル設定ではtrueで、10秒以下には適用しない。移植元に由来するTSVの`theoretical_*`列名は互換性のため残すが、内容はこの経験基準である。

相対的な中央値/MADだけでは異常画像が多数派の場合を見逃し得る。複数日の正常darkや承認したマスターを蓄積し、検出器条件・露光時間・温度等で確認した基準を使う。今回の一晩を使って作った基準を同じデータで検証済みとする循環的な評価はしない。

恒常高値は合成値に残し、BPMのbit1で記録する。bit2/4/8は無効、bit16は恒常高値検査未実施、bit32は単独代用。これらは第02段階の既存の読込規則と一致する。

## 対象星・標準星・比較灯の採否

選択したマスターを減算し、上下のslit外領域の残差中央値を別々に測る。どちらかの絶対値が`residual_limit`を超える場合、既定の`residual_action: hold`では保留する。KOspecの今回の試験値は100 count。公開設定では閾値はnullで、他の装置へ同じ数値を無検証に適用しない。

高いslit外残差は、暗電流・読み出し・温度・迷光等による背景異常の候補。この値だけで物理的原因を確定しない。背景の一律加減算や、明るさを合わせる操作は行わない。

`dark_decisions`と`image_decisions`で `include` / `exclude` を指定できる。自動除外を上書きして採用した事実も記録し、科学的検証済みとはしない。判定領域に十分な有限画素がない画像を強制採用することは拒否する。

## 外部マスターダーク

通常は当夜の生darkからマスターを作る。品質を確認したマスターFITSを `workdir/master_dark/` にコピーしておくと、当夜に適合するダークがない露出だけ自動で補える。サブディレクトリも検索する。ここへ置く操作を使用承認とするので、当夜の成果物は自動登録しない。

```yaml
preprocessing:
  master_source: auto
  master_archive: master_dark  # work_root からの相対パス。nullで自動検索を無効化
  master_archive_update: true  # 01の保存後に個別マスターを自動登録
  master_archive_combine: false  # 観測日をまたいだ合成と合成版の自動選択を停止
  master_library:              # 個別に指定する場合のみ
    - path: ../data/masters/master_dark_900.fits
      approved: true
```

`auto` は当夜の通常合成、当夜の単独代用（`allow_single: true` の場合）、個別指定した適合マスター、アーカイブの順で選ぶ。アーカイブでは観測日以前で露光時間と装置条件が一致するマスターを新しい順に調べる。同じ観測日内では対象の観測時刻に近い順とする。日付はマスターの `OBSNIGHT`、旧ファイルではFITSの観測日時（MJDまたはUTC日付）で判定する。自動候補は `SPREDUCE=DARKAVG` かつBPM・NVALID付きの2D FITSで、HOLD・REJECTEDや品質検査不合格は飛ばして前の日へ遡る。採用元パスとSHA256は実行記録に残る。`local`ならその日のdarkだけ、`library`なら外部masterだけを使う。`library`で一日分を処理する場合は、その日に必要な露光時間のmasterをすべて用意する。

CLIで明示する例:

```bash
./preprocess_2d.py 261130 --master ../path/to/master900.fits
./preprocess_2d.py 261130 --master-source library --master ../path/to/master900.fits
```

露光時間・画像サイズ・DETECTOR・記録されたgain/readout/binning/BUNIT等を照合し、温度が両方にあれば許容差（既定2）も確認する。欠落する設定や温度は未検証として記録する。型や露光時間が違うものを自動的に変換しない。暗画像にはbias成分も含まれるため、単純な露光時間スケーリングは避ける。[Astropyのdark処理ガイド](https://www.astropy.org/ccd-reduction-and-photometry-guide/v/3.0.0a1/notebooks/03-04-Handling-overscan-and-bias-for-dark-frames.html)、[ccdproc.subtract_darkの仕様](https://docs.astropy.org/projects/ccdproc/en/stable/api/ccdproc.subtract_dark.html)

BPM/NVALIDのない外部masterは、`allow_unknown_quality: true`またはCLIの`--allow-unknown-master-quality`を明示した場合だけ使用できる。この場合は品質未知として引き継ぎ、採用枚数や品質マップを捏造しない。外部VARの意味は保持し、無条件に「平均の分散」へ読み替えない。

適合するmasterがなければ、その画像の処理は失敗として記録する。未補正画像を正常なDARKSUBとして出力しない。外部masterを使っても対象画像自身の異常な背景が消えるとは限らず、減算後のslit外検査は省略しない。

## Notebook

`notebooks/01_preprocess_2d.ipynb`で次を変更できる。

- 観測日、上下端の幅・余白、残差の閾値
- darkの採否 `DARK_DECISIONS`
- `MASTER_SOURCE`と外部マスターのパス
- 対象・標準星・比較灯の採否 `IMAGE_DECISIONS`
- 確認するraw画像 `IMAGE_TO_INSPECT`

CLIとNotebookは同じ01処理を使い、既定では既存の当夜設定を読む。Notebookで観測準備を明示的に再実行する場合は `RUN_PREPARE=True` を使う。YAML内の外部マスターの相対パスは設定ファイル基準で、CLIの `--master` とNotebookの `EXTERNAL_MASTERS` に直接指定する相対パスは作業ディレクトリ基準。残差による保留を無効にする指定はCLIの `--residual-limit none` とNotebookの `RESIDUAL_LIMIT = None` が対応する。

初期値はYAMLの設定を継承する。採否の表と図を見て設定を変え、該当セル以降を再実行する。darkの再評価は前回のmasterと減算結果を無効化する。画像の採否を変える場合は減算・検査セルを再実行する。`SAVE_RESULTS=True`で出力する。結果の確認だけなら `False` にする。

## 出力と第02段階への受け渡し

```text
workdir/261130/
├── dark900_20261130_g03.fits          # primary平均、BPM、NVALID、master VAR
├── J00191270_d2.fits                 # 単一HDUの減算画像
├── stage01_index.json                 # 第02段階が使う採用一覧
└── stage01_runs/実行ID/
    ├── manifest.json
    ├── obslog.tsv
    ├── dark_quality.tsv
    ├── image_quality.tsv
    ├── anomaly_rates.tsv
    ├── quality_overview.png
    └── quarantine/J00191270_d1.fits   # DARKHOLD、抽出対象にしない
```

減算画像のDQFILE/NVFILEは使用masterのBPM/NVALIDを参照する。master VARは採用サンプルを条件とする平均の推定分散で、対象光子・読み出し等を含む総分散ではない。減算画像の総分散は未知のまま残す。

以前の観測日の `stage0_index.json` とその実行記録も読み込めるため、番号変更に伴う再解析は不要。同じ夜に新旧両方の採用一覧がある場合は `stage01_index.json` を使う。

第02段階は採用一覧があればそれを優先し、data側の古いDARKSUB画像や、保留した画像が復活しない。ファイルの変更・欠落・不正な参照先や保存途中の状態があれば停止する。元rawとmasterの入力ハッシュも保存直前に確認する。

## 検証

70テストが成功。既存の43テストに加え、slitに強い光があっても上下端が正常なら採用すること、画像全体の背景異常の保留、単独代用、外部masterの切替・不足・不一致、整数FITSの二重スケーリング防止、BPM/NVALID/分散、原画像不変性、保留画像の復活防止、保存途中検出等を確認した。

元コードと同じfull領域・経験基準を指定した比較では、29dark・5撮影群について画像採否、画素採否、BPM、NVALID、ノイズ推定が一致した。実データのCLIと01 Notebookは8コードセル・3診断図で結果が一致。第02段階との連携試験と、ローカルdarkなしで外部masterを使う実データ試験も実施した。

第01段階の採用一覧を使った第02段階の最終確認では、対象・標準星6枚中5枚が抽出できた。J035000_d2はトレースRMS 0.836 pixelが上限0.5 pixelを超えて停止した。背景検査の合格だけで抽出成功を保証しない。02 Notebookも専用の新規カーネルで8コードセル・5診断図を実行し、CLIと一致した。検証先は`test_outputs/stage0_pipeline/extraction`で、既存の1D出力は上書きしていない。

## マスターダークの蓄積と再集計

標準設定では、01の保存が終わると品質検査済みの通常合成マスターを master_dark/inputs/観測日 にコピーする。元のraw露出を含む同夜の最新版で登録を置き換える。再実行で採用raw露出数が二重に増えることはない。単独代用や要レビューのマスター、今回別の夜から借りたマスターは合成元に追加しない。

現在の設定では個別マスターを使う。既存の合成版は引き続き master_dark/combined に保管する。
検出器温度が記録されるようになったら preprocessing.master_archive_combine: true で合成を有効にできる。有効時は温度が記録されたマスターを、露出秒数、画像形状、検出器設定、温度帯ごとに合成する。元のマスターのNVALIDを各画素の重みにし、無効画素を除く。VARはマスター内とマスター間の散らばりから平均の分散を計算する。合成版が対象日より新しい夜を含む場合は、対象日以前の個別マスターを検索する。既存の手動保管FITSも個別の候補として扱う。

既存の01成果物から再集計する場合は codes ディレクトリから次を実行する。日付はアーカイブの設定を読むための指定で、集計元は workdir の各日の01成果物。

    ./scripts/rebuild_master_dark.py 261130

テスト実行などで共有アーカイブの更新を止めるには01 CLIの --no-archive-update または preprocessing.master_archive_update: false を使う。
