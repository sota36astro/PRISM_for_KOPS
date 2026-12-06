# KOspec の Python 処理の実現可能性

調査日 2026年12月1日

## 一次元抽出の実装状況

2026年12月2日、まずNumPy・SciPy・Astropyによる部分ピクセルboxcar抽出を基本版として実装した。既存環境でtrace・背景・誤差と品質の扱いを明示的に検証するための選択で、追加ライブラリの導入は行っていない。CLIとNotebookは同じ関数を利用する。[実装と検証結果](docs/extraction_validation.md)を参照。以下の公開ソフト比較は選定の背景として残し、必要な段階で部品の採用を検討する。

## 判断と採用方針

**Python化を進める価値がある。** 現データは単一画像のFITSで、既存の抽出・波長較正の結果も残っており、移行を段階的に検証できる。今回の波長解による偽構造はNumPy・SciPy・Astropyだけで再現できた。処理条件を保存し、実行のたびに同じ診断を出せることが、半自動化の直接の利点になる。

推奨は、既存ライブラリに装置別の入出力と品質検査を組み合わせる構成。一般的なFITS処理や抽出アルゴリズムをすべて書き直す必要はない。一方、今回の失敗を防ぐ品質判定は、公開ソフトの標準設定をそのまま使うだけでは保証できない。パッケージの変更より、まず波長解・光量の定義・検証用データを明確にする。

## 既存 dark 処理を再利用する方針

ユーザーの既存dark処理を使い、新規開発を一次元抽出・波長校正・強度校正の3段階に絞る。`/home/sotagoto/iriki/kSIRIUS/data/code/spectra_dark.py`と付属の品質処理・READMEを確認できた。減算済み単一HDU FITSに`SPREDUCE=DARKSUB`、`DARKFILE`、`DQFILE`、`NVFILE`を記録する形式は、今回の入力と整合する。

既存dark処理の内部にはPyRAF/DS9依存があるが、生成済みFITSを入口にすれば新規3段階の依存先から分離できる。dark本体を改変・再実行せずに、品質参照を読む部分を追加する。BPMの無効ビット2/4/8と、注意情報の1/16/32を区別する。

各段階は基本スクリプトとして単独実行でき、Jupyter Notebookで中間結果を見ながら確認する。最後に同じ関数と保存設定を組み合わせた統合コードを用意する。詳細は[構成案](architecture.md)を参照。

## 実データで確認できた条件

テスト入力は `/home/sotagoto/iriki/KOspec/J00191270/261130/spec`。原画像40枚はいずれも配列形状が1032行×1056列で、主HDUに画像を持つ。`DISPAXIS=1`で分散方向はFITSの第1軸、NumPy配列では列方向に対応する。

| データ | 枚数と露出時間 | 初期試験への用途 |
| --- | --- | --- |
| J00191270 | 3枚、900秒 | 抽出、露出ごとの比較、偽構造の回帰試験 |
| HR718 | 3枚、5秒 | 標準星の抽出、感度曲線の自己整合性 |
| J035000 | 3枚、1800秒 | 別対象への設定依存性の確認 |
| He+Ar と He | 各1枚、300秒 | 比較線の確認と波長解 |
| dark | 5秒10枚、900秒10枚、1800秒8枚、300秒1枚 | 露出時間別マスターと品質検査 |

既存マスターダークには`NVALID`と`BPM`拡張がある。300秒マスターは1枚からのfallbackである。現ディレクトリの原画像にはbias・flatとして分類できるフレームがなく、ゲイン・読み出し雑音・温度・飽和値・ビニング・カウント単位も必要なヘッダー情報が揃っていない。原画像の値を最初から電子数と見なすことはできない。

IRAFの一次元抽出は形状`(2, 1, 1056)`で、band 1が背景減算後のスペクトル、band 2が背景モデル。これを単純にsqueezeして1本の配列と見なしてはいけない。対象と標準星の現行抽出はそれぞれ2露出目から作られており、3露出の合成ではない。

現在の波長解では元ピクセル番号が増すと波長が減り、局所分散も大きく変化する。線形・等間隔の入力を仮定する処理は適さない。装置の光学系の種類は、この調査では確定していないため、プリズムなど特定の物理モデルを既定値として固定しない。

## 公開ソフトの比較

以下は公式ドキュメント・公開リポジトリの機能を、本データへの適合性と保守負担から評価したもの。各ソフトでKOspecの全処理を動作確認した結果ではない。

| 候補 | 公開機能と位置づけ | 本件での評価 |
| --- | --- | --- |
| **Astropy と ccdproc** | FITS・単位・不確かさの基礎と、bias/dark/flatなどの画像補正 | Astropyは基礎として採用。dark処理は既存実装を使い、ccdprocは将来のflat等で必要になった場合に検討する。[ccdproc公式](https://docs.astropy.org/projects/ccdproc/en/stable/reduction_toolbox.html) |
| **specreduce** | trace・背景・boxcar/optimal抽出を扱う部品群。1D波長解と再サンプリングも提供 | **抽出処理の第一候補**。装置ごとのQAや運用手順を追加しやすい。[公式概要](https://docs.astropy.org/projects/specreduce/en/stable/index.html)、[抽出](https://docs.astropy.org/projects/specreduce/en/stable/extraction.html) |
| **ASPIRED** | 画像処理、trace、抽出、波長・フラックス較正をつなげられる汎用ツールキット | **一式導入の比較候補**。自作範囲を減らせる可能性がある。KOspecの強い非線形分散・逆向き波長・マスクと分散の受け渡しを実証する。[公式](https://aspired.readthedocs.io/en/latest/) |
| **RASCAL** | 比較線の候補対応をRANSACなどで探索する波長較正ライブラリ | 後段の自動同定候補。初期版では確認済みの線対応を優先し、最小RMSだけで自動採用しない。[公式](https://rascal.readthedocs.io/en/latest/) |
| **easyspec** | 長スリット原画像の補正から抽出、波長・フラックス較正、線解析までのチュートリアルがある | 有力な比較対象・実装例。撮像測光やMCMC解析まで含む範囲は初期版には不要なので、全体依存の必要性は低い。[公式リポジトリ](https://github.com/ranieremenezes/easyspec) |
| **PyLongslit** | 装置非依存の長スリット処理。点源の1D抽出とフラックス較正を提供 | 手順と診断図の参考。公式方針が手動・単一天体の処理を優先しており、半自動の連続処理には運用の追加が必要。bias・flatを含む入力条件も現データと差がある。[公式](https://kostasvaleckas.github.io/PyLongslit/index.html) |
| **PypeIt** | 装置別の設定・読み出し処理を持つ大規模な分光リダクション基盤 | 将来の選択肢。公式対応表にKOspec/KOPSはなく、新装置クラス・メタデータ・波長テンプレートなどの追加が必要で、今回の初手としては作業範囲が広い。[対応表](https://pypeit.readthedocs.io/en/stable/spectrographs/spectrographs.html)、[新装置追加](https://pypeit.readthedocs.io/en/stable/dev/new_spectrograph.html) |
| **PyKOSMOS と PyDIS** | 長スリット処理の公開コードと例。PyDISは廃止・アーカイブされPyKOSMOSを案内している | 処理例の参考。PyKOSMOSが参照するKOSMOSと本件のKOspecは別装置であり、名称の類似から対応済みとは判断しない。[PyKOSMOS](https://github.com/jradavenport/pykosmos)、[PyDIS](https://github.com/StellarCartography/pydis) |

specutilsはスペクトルのデータ構造や再サンプリング・解析に使えるが、原画像から全工程を自動処理するパイプラインそのものではない。`FluxConservingResampler`も、元ピクセルの積分カウントと波長密度の違いをアダプタ側で明示して使う必要がある。[再サンプリング仕様](https://specutils.readthedocs.io/en/stable/api/specutils.manipulation.FluxConservingResampler.html)

## 推奨構成と代替案

標準構成を、Astropy・NumPy・SciPy・Matplotlibを基礎にspecreduce等の部品を組み合わせたものとする。darkは既存処理に任せ、ccdprocによるdarkの再実装は行わない。specutilsはspecreduceのデータ構造などで利用する。自前部分は、KOspecのヘッダー解釈、処理設定、ファイル対応、波長解の比較とQA、承認済み設定の再利用、成果物の保存に集中させる。

波長較正は確認済みの線位置と波長を受け取り、NumPy/SciPy等で候補モデルを比較する小さな独立モジュールにする。specreduceにも既知の線対応を使うfitと自動探索の両方があるが、どちらを使っても共通のQAを通す。[波長較正仕様](https://docs.astropy.org/projects/specreduce/en/stable/wavelength_calibration/wavelength_calibration.html)

ASPIREDが同じ受入条件を満たし、KOspec向けの補助コードを少なくできるなら、その部品や処理経路を採用できる。採用しても3段階の独立した基本スクリプトとNotebookの境界は維持する。この判断は最初の実証試験で行う。異なる内部データ形式を運用中に混在させることは避け、選んだ処理系の入出力を共通の境界で包む。

specreduce・ASPIRED・easyspecの公開ライセンスはBSD 3-Clause、PyKOSMOSはMITである。コードや参照データを取り込む際は、選んだ版のライセンス・出典を一緒に保存する。標準星表と比較線表の出典はソフト本体と別に管理する。[specreduce](https://raw.githubusercontent.com/astropy/specreduce/main/licenses/LICENSE.rst)、[ASPIRED](https://github.com/cylammarco/ASPIRED)、[easyspec](https://github.com/ranieremenezes/easyspec/blob/main/LICENSE)、[PyKOSMOS](https://github.com/jradavenport/pykosmos)

## 環境と保守

現在の実行環境はPython 3.12.3、NumPy 1.26.4、SciPy 1.11.4、Astropy 6.0.0、Matplotlib 3.6.3。ccdproc・specreduce・specutils・ASPIREDは、確認した環境には入っていない。

specreduceの公式リリース一覧では1.9.0が2026年5月6日に公開され、1.8から引き継ぐ要件としてSciPy 1.14以上、specutils 2.0以上などを示している。現環境にそのまま追加できると想定せず、開発用の独立環境で採用版と依存関係を固定する。開発ブランチと公開版の仕様は区別する。[公式リリース](https://github.com/astropy/specreduce/releases)

初期版からCLIとJupyter Notebookの両方を用意し、PNG等の診断を共有する。Notebookで各段階を確認・調整できるようにし、採用した処理条件は外部設定へ保存する。実行中にインターネットから較正表を取得せず、入手済みの表を版とハッシュ付きで参照できるようにする。

## 利点と残る負担

最も大きい利点は、今回のような「採用線のRMSは小さいが、その間の波長解が歪む」失敗を毎回同じ方法で検出できること。観測ごとに変えたアパーチャ、背景領域、採用線、次数、除外露出をファイルに残せるため、再処理の比較も容易になる。IRAF本体に変更を加える必要もない。

残る負担は、装置情報の整理、標準星参照データの確認、比較線の追加・点検、実データでの受入試験である。ソフトの交換だけで不足した較正情報は補えない。完全自動の線同定や絶対測光精度の保証より、品質を表示して人が修正できる処理を先に作る方が、現状に合っている。

## 要件作成への移行条件

公開ソフトに必要な基本処理があり、現データで段階的な検証ができるため、要件作成に進む。実装の最初に依存環境と代表データでの動作を実証し、そこで主な処理ライブラリを確定する。確認事項は、ゲイン等の装置値、標準星の同定と参照表、消光曲線、flat/biasの運用、装置設定の識別方法である。これらは初期要件の作成を妨げないが、最終成果物の品質区分を決める。
