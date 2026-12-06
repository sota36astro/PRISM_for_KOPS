# 一次元抽出の初期検証結果

この文書は独自trace実装の初期検証記録。現在のFitTrace版は[移行・検証結果](specreduce_validation.md)を参照。

検証日 2026年12月2日

Pythonのboxcar抽出、既存dark品質情報の取込、再利用できるtrace、FITSと診断図の出力を検証した。原観測ディレクトリは読み取りのみで、成果物は開発先の`test_outputs/261130`に保存した。

## テスト

`python3 -m pytest -q`で24件が成功した。合成点源と背景勾配、欠損・部分画素、trace fit、既知分散の2000実現による比較、入力軸の反転、BPM/NVALID、FITS往復、readonly指定、上書き防止、実データの回帰比較を含む。

## IRAF との比較

比較範囲は0始まりの分散ピクセル80–999。既存IRAF抽出が100 countより大きく、Python結果が有限の点を使った。アパーチャは全幅10 pixelで、traceの推定や背景領域・背景fit・外れ値除外には違いがある。IRAF出力への一致は工程移行の比較であり、絶対的な真値への誤差ではない。

| 項目 | J00191270 の2露出目 | HR718 の2露出目 |
| --- | --- | --- |
| 比較点数 | 920 | 915 |
| Python / IRAF の中央値 | 1.00906 | 1.00098 |
| 絶対相対差の中央値 | 1.18% | 0.60% |
| 絶対相対差の95%点 | 4.12% | 2.24% |
| trace fitのRMS | 0.0664 pixel | 0.0287 pixel |
| 抽出できた列数 | 1056 / 1056 | 1051 / 1056 |

比較図は[iraf_comparison.png](../test_outputs/261130/iraf_comparison.png)、数値と両入力のハッシュは[iraf_comparison.json](../test_outputs/261130/iraf_comparison.json)にある。保存済みの抽出結果から比較を再作成するスクリプトは`scripts/compare_iraf_extraction.py`。比較成果物も上書きしない。

対象星・標準星の1・3露出目も同じ設定で処理した。対象星1露出目の背景積分値の中央値は約22652 countで、2露出目の約148 countより著しく高い。trace fitのRMSは約0.198 pixelだった。抽出関数の成功と科学解析への採用判断は分けて扱う。露出ごとのQAは`additional_frame_checks.json`にも保存した。

## Notebook

`notebooks/02_extract_1d.ipynb`の全7コードセルを、新しいJupyterカーネルで先頭から実行した。Notebook所在とは異なる作業ディレクトリで実行し、診断画像を1枚生成した。初期設定で得たNET_COUNTSとDQは、同じ設定のCLI結果に一致した。

画像を含む実行済みコピーは[01_extract_1d.executed.ipynb](../test_outputs/261130/01_extract_1d.executed.ipynb)。ソースNotebookは出力を持たない状態で保存し、ユーザーが設定を変えて再実行できるようにした。

## 品質上の制限

現入力には分散画像とカウント単位の情報が揃っていないため、総分散を既知とはせずVARはNaN、状態はREVIEW_REQUIREDとした。trace推定範囲外の列には外挿フラグを付けた。HR718の5列は背景推定に必要な画素数を満たさず、NET_COUNTSをNaNにした。背景領域や閾値を変えた際は、欠落が減ったことだけでなく背景fitが妥当かを確認する。

孤立した大きなスパイクの自動除去、最適抽出、波長校正と強度校正は今回の検証対象に含めていない。分光処理全体の受入条件21項目がすべて完了したという意味でもない。
