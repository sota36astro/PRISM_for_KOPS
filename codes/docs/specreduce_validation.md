# specreduce.FitTraceへの移行と検証

2026年12月2日 / KOPS 0.2.0 / specreduce 1.9.0

## 変更

自動traceの各binのGaussian中心測定とLegendre曲線のfitを、独自のSciPy・NumPy実装から `specreduce.tracing.FitTrace` に変更した。CLIとNotebookは引き続き同じ `fit_trace` を呼ぶ。モデルは従来との比較のため2次を明示し、最適次数の自動選択は行っていない。

KOPS側には入力mask、探索位置・範囲、低信号の棄却、座標の変換、RMS判定、保存・診断を残した。`FitTrace`に渡す画像は指定した空間窓と分散範囲のコピー。bin数は範囲の列数を `bin_width` で割って切り上げ、ほぼ等間隔に分ける。今回の920列・`bin_width=32`は29bin、各31〜32列となる。

`trace.clip_sigma=5`のAstropy sigma clippingをbin内の分散方向に適用し、trace推定用のmaskだけ更新する。各binの平均profileについて、周辺部の一次背景とMADから求めたピークのsignificanceが `min_snr` 未満なら、そのbinをFitTraceへ渡す前にmaskする。この指標はGaussian中心の推定誤差ではない。独自の中心fitや最終曲線の再fitは行わない。抽出に使う画像・mask・分散と、背景減算・boxcar積算の数式は変えていない。

`Trace.method` / FITSの`TRMETHOD`は `specreduce.FitTrace`。trace JSONとQAに使用版、モデルと次数、domain、bin端、空間窓、trace専用の除外数、警告を保存する。既存のtrace JSONも読める。

公開実装の参照: [specreduce tracing.py](https://docs.astropy.org/projects/specreduce/en/stable/_modules/specreduce/tracing.html)。binの測定点表示には1.9.0の非公開属性 `_bin_peaks` を使っている。対応版を `>=1.9,<1.10` に制限し、実行版は `uv.lock` に固定した。属性・最終モデルが取得できなければ停止し、独自fitへ切り替えない。

## 確認図

全入力画像を左側、従来の6パネルを右側に配置した。図全体は23×10、左右幅の比は9:14。全体図は空間・分散ピクセルを同じ縮尺で描画し、元の縦横比を保つ。

全体図・拡大図ともDS9の `bb` を使う。[DS9公式ソースのBBColorMap](https://github.com/SAOImageDS9/SAOImageDS9/blob/master/tksao/colorbar/default.C)のRGB制御点をMatplotlibへ移した。正規化強度 t に対して R=clip(2t,0,1)、G=clip(2t−0.5,0,1)、B=clip(2t−1,0,1) に対応する。DS9でcontrast=1、bias=0.5、反転なしの場合の配色。表示範囲・stretchは別の設定なので、DS9の任意の画面と画素色がすべて一致するという意味ではない。全体図のasinh、拡大図のlinear表示は維持した。

## 実データ

新しい成果物は `test_outputs/specreduce/261130/`。従来の `test_outputs/dedicated_env/261130/` の成果物は比較用に保持している。

| 入力 | trace RMS [pixel] | 抽出可能列 |
| --- | ---: | ---: |
| J00191270_d2 | 0.03801 | 1056 / 1056 |
| J00191270_d3 | 0.04786 | 1056 / 1056 |
| HR718_d1 | 0.07497 | 1055 / 1056 |
| HR718_d2 | 0.02424 | 1053 / 1056 |
| HR718_d3 | 0.02549 | 1054 / 1056 |

比較灯 `He+Ar_d` もJ00191270_d2の保存traceを使って抽出した。HR718_d2の3列は背景支持点不足等でNetがNaNとなる。失敗列数が減ったこと自体を正しさの根拠にはしない。全結果は誤差情報の不足などにより `REVIEW_REQUIRED` としている。

J00191270_d1は異常に高い背景を持ち、今回の設定ではtrace RMS=1.086 pixelとなり、上限0.5 pixelで停止した。品質条件を緩めたり別方式へ自動で切り替えたりはしていない。利用者の方針として、異常にdarkが高い画像は前段のdark処理で除外して一次元抽出へ渡さない。この画像は参考試験として記録する。高い値の原因すべてを本試験だけでdarkと断定するものではなく、dark本体・判定基準は今回変更していない。

## 移行前との比較

同じ入力を処理した保存成果物間の差。範囲はゼロ起点の `80 <= x < 1000`。Net差は両方が有限かつ100 count超の列で、旧実装を分母にした絶対相対差。

| 入力 | 中心差の最大値 [pixel] | Net差の中央値 | Net差の95 percentile |
| --- | ---: | ---: | ---: |
| J00191270_d2 | 0.04309 | 0.03025% | 0.11498% |
| HR718_d2 | 0.08276 | 0.03513% | 0.13588% |

binの区切り、平均とmedian、Gaussian背景モデル、外れ値処理が異なるため、RMSの大小だけで新旧の優劣は決められない。この表も真の中心や光量に対する精度の証明ではない。

既存IRAF抽出との比較では、J00191270_d2は比の中央値1.00906、絶対相対差の95 percentileは4.128%。HR718_d2はそれぞれ1.00157、2.230%。従来と同程度の一致を確認した。

比較を再現する補助スクリプト:

```bash
.venv/bin/python scripts/compare_trace_backends.py
.venv/bin/python scripts/compare_iraf_extraction.py --products test_outputs/specreduce/261130
```

比較出力は上書きしないので、再実行時は必要な入力成果物を持つ新しい出力場所を指定する。

## 環境・Notebook・テスト

専用`.venv`へspecreduce 1.9.0、specutils 2.5.0と間接依存を追加し、`pyproject.toml`と`uv.lock`を更新した。システム環境とカーネル名は変更していない。環境記録は `test_outputs/specreduce/environment.json`。

26テストが成功した。曲がった合成trace、欠損・外れ値、非0から始まる分散範囲、指定範囲外の強い混入源、探索窓外の明るい星、低信号での停止、元画像・maskの不変性、traceの保存・再利用を確認した。これまでの背景・積算・分散伝播・入出力試験と2件のローカルIRAF比較も含む。DS9 bbと配置は生成PNGを目視確認した。

Notebookは専用カーネルを新規に起動して7コードセルを実行し、NetとDQがCLIに一致すること、診断図1枚が表示されることを確認した。実行済みコピーは `test_outputs/specreduce/01_extract_1d.executed.ipynb`。source Notebookでは移行前の出力を消し、traceを再推定する前に古いtrace・抽出結果を無効化するようにした。開いているカーネルは再起動して先頭から実行する。

原画像40枚のSHA256が既存manifestと一致することも確認した。

## 制限

FitTraceでも天体の同定、暗い天体の追跡、混入源や極端な背景に対する成功は保証されない。1.9.0はGaussian中心が探索範囲を外れると前の推定値へ戻す処理を持ち、その発生を専用の公開フラグでは取得できない。診断図・significance・RMSだけで全失敗を検出できるとは扱わない。固定位置や保存traceを使う場合も位置確認が必要。

保存traceの自動位置合わせ、最適抽出、抽出画像そのものの宇宙線除去、波長校正・強度校正は今回追加していない。

## Notebookのモジュール再読み込み

起動セルでKOPS本体、extraction、io、diagnosticsを依存順に再読み込みする。これにより、既存カーネルに移行前のTraceクラスと関数が残る場合も、最初のセルからの全セル再実行で更新できる。版を表示し、第三者パッケージ自体はreloadしない。

新規カーネルの7セル実行に加え、移行前の実際のextraction定義と古い描画関数を同じカーネルへ読み込ませた状態からも、全セル実行・FitTraceへの移行・CLIとの一致・図の表示を確認した。正常な実行済みコピーは `test_outputs/specreduce/01_extract_1d.reload.executed.ipynb`、復旧試験は `01_extract_1d.stale_kernel_recovery.executed.ipynb`。エラー時のNotebookは `01_extract_1d.stale_import_error.ipynb` として別保存した。
