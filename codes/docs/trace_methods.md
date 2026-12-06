# Trace推定の公開実装とKOPSでの選択

調査日: 2026-12-02。**この文書は移行前の調査記録。現在はFitTraceに移行済みで、[導入・検証結果](specreduce_validation.md)を参照。**

対象は空間方向の天体中心 y(x) を追う処理。波長解の多項式fitとは区別する。

## 判断

調査時点のKOPS実装は、SciPy・NumPyを使った独自の基本版であり、specreduce・ASPIRED・PypeItのtrace関数は呼んでいない。中心位置の測定と滑らかな曲線のfitを分ける構成は公開実装にもある。Legendreを使う選択は妥当だが、2次を全データに最適とする根拠はない。

次の比較対象には `specreduce.FitTrace` のGaussian方式を優先する。現在の構成と対応させやすく、抽出・背景・品質管理を保ちながらtrace推定だけ比較できるためである。これは本調査からの設計判断であり、外部パッケージの実データ試験はまだ実施していない。この調査段階では既定値・依存環境・Notebookを変更していない。

## 公開コードの比較

| 実装 | 中心・位置変化の測り方 | 曲線モデルと次数 | 手動指定・失敗への対応 |
| --- | --- | --- | --- |
| specreduce `FitTrace` | 分散方向をbinに分け、平均した空間profileから最大位置・centroid・Gaussianを選ぶ | 既定は1次の通常多項式。Legendre、Chebyshev、splineも指定可能 | 初期位置・探索窓・fit範囲を指定。`ArrayTrace`で既知の位置列を渡せる |
| ASPIRED `TwoDSpec.ap_trace` | 部分画像間の空間profileを相互相関し、相対的な位置ずれを追跡 | `np.polyfit`。確認したコードでは `fit_deg=3` が既定 | 暗い部分を除外してfit。`add_trace`で位置列を供給可能 |
| PypeIt `objs_in_slit` / `fit_trace` | 初期traceの周囲で中心を測り直し、曲線fitと反復。天体traceでは一様窓、続いてGaussian窓で重みをつけたcentroid | Legendreが既定の基底。係数数を指定して外れ値を棄却 | 標準星traceを平行移動して初期形状に利用。手動位置も指定可能 |
| IRAF `aptrace` / `apall` | 分散方向に複数列を加算し、`center1d`で中心位置を測る | Legendre、Chebyshev、spline。`aptrace`の既定 `order=2` は2項＝1次 | 対話的に点・範囲・関数を修正。参照apertureを利用可能 |

参照した一次資料:

- [specreduce v1.9.0 tracing.py](https://docs.astropy.org/projects/specreduce/en/stable/_modules/specreduce/tracing.html): `FitTrace.__post_init__`、Gaussianによる各binの中心測定、有限な点を残した後のAstropy fitter呼び出しを確認。既定のbin数は分散pixel数であり、32列まとめはKOPS側の選択。`centroid`分岐は累積量が半分になる位置を求めており、PypeItのmomentに基づくcentroidと同じ処理ではない。最終曲線fitにはKOPSと同じ反復sigma clippingは入っていない。
- [ASPIRED twodspec.py](https://aspired.readthedocs.io/en/latest/_modules/aspired/twodspec.html#TwoDSpec.ap_trace): `ap_trace`の `nwindow=20`、`fit_deg=3`、`np.polyfit`を確認。[解説](https://aspired.readthedocs.io/en/latest/background/aptrace.html)はprofileを加算と説明するが、確認したソースの窓内profileは `np.nanmedian(..., axis=1)` だった。実装比較ではソースを優先した。Gaussianは整列後profileの位置・幅推定にも使われるが、各窓を独立Gaussian fitして位置列を作る方式とは異なる。
- [PypeIt findobj_skymask.py](https://pypeit.readthedocs.io/en/stable/_modules/pypeit/core/findobj_skymask.html#objs_in_slit): 天体traceの初期形状、2段階の `fit_trace` 呼び出しと手動apertureの処理を確認。[trace.py](https://pypeit.readthedocs.io/en/stable/_modules/pypeit/core/trace.html#fit_trace)では `masked_centroid` と `TraceSet` の反復。Gaussianの重みをつけた重心測定は、Gaussian profile自体のパラメータfitとは異なる。`order`は内部で `ncoeff` に渡されるため、KOPSの `degree` と数値をそのまま対応させない。
- [IRAF aptrace公式説明](https://iraf.readthedocs.io/en/latest/tasks/noao/twodspec/apextract/aptrace.html): `nsum`、`step`、`center1d`、fit関数、項数、棄却、databaseの係数形式を確認。既定値と各観測で保存された設定は別である。

`stable` / `latest` の参照先は今後変わり得る。ここでは上記の公開ソースを読んだ結果を記録した。外部パッケージのインストール、速度・成功率の比較、KOPSデータへの外部実装適用は行っていない。

## 調査時点のKOPS実装との対応

`src/kops/extraction.py` の `_centroid` と `fit_trace` が対象。既定で32列ずつmedianを取り、局所的なGaussian＋一次背景をSciPyのrobust least squaresでfitする。その中心位置列を、正規化した分散座標でNumPyのLegendre多項式にfitし、外れ値を反復棄却する。2次は初期値として選んだもので、自動で最適次数を選んでいるわけではない。

同じ次数・同じ点・同じ重み・同じ範囲なら、通常多項式とLegendreは同じ多項式空間を表す。基底の名前だけで曲線の柔軟さが変わるわけではなく、次数・点選択・測定方法・外れ値処理が比較の中心になる。

原データのIRAF databaseも確認した。

- `database/ap_home_sotagoto_iriki_KOspec_J00191270_261130_spec_J00191270_d2`
- `database/ap_home_sotagoto_iriki_KOspec_J00191270_261130_spec_HR718_d2`

両方とも `curve` 内の関数コードは2（Legendre）、項数は3なので、保存された実際のIRAF traceも2次。これはIRAFの既定 `order=2` とは異なる。2次という選択に実例はあるが、IRAFと現在の中心測定・棄却方法は同一ではない。

## 今回のデータで次数を比較

既存の2次traceで採用された測定点を固定し、1〜4次でfitし直した。J00191270_d2は29点、HR718_d2は28点。点を1つずつ除外してfitし、その点の位置を予測するleave-one-bin-outも計算した。単位は空間方向pixel。

| データ | 次数 | fit RMS | 1点除外予測のRMS |
| --- | ---: | ---: | ---: |
| J00191270_d2 | 1 | 0.07133 | 0.07754 |
| J00191270_d2 | 2 | 0.06640 | 0.07563 |
| J00191270_d2 | 3 | 0.05188 | 0.05887 |
| J00191270_d2 | 4 | 0.05171 | 0.06096 |
| HR718_d2 | 1 | 0.03564 | 0.03970 |
| HR718_d2 | 2 | 0.02873 | 0.03501 |
| HR718_d2 | 3 | 0.01795 | 0.02210 |
| HR718_d2 | 4 | 0.01790 | 0.02335 |

3次は平均的な残差・除外点の予測で良かったが、J00191270の最大残差は2次0.14837 pixelに対して3次0.19315 pixelと増えた。測定点自体は真のtraceではなく、点選択も2次の結果に依存する。隣接binの相関もあり、この比較だけで3次を正解とはしない。

同じ画像・mask・抽出幅・背景設定を使って2次と3次のNetも再計算した。背景fitと棄却はそれぞれのaperture位置で再実行している。

| データ | fit範囲内の中心差の最大値 | Net相対差の中央値 | Net相対差の95 percentile | 比較列数 |
| --- | ---: | ---: | ---: | ---: |
| J00191270_d2 | 0.11056 pixel | 0.03437% | 0.21759% | 920 |
| HR718_d2 | 0.06962 pixel | 0.01999% | 0.10539% | 914 |

比較範囲はゼロ起点の `80 <= x < 1000`。Netは両方が有限・100 count超・coverage 0.8以上の列で、2次を分母にした絶対相対差。低信号部・範囲外の外挿・他の露出にはこの数値を一般化しない。今回の抽出幅10 pixelでは差は小さいが、次数選択の検討は残る。

数値、入力ハッシュ、再現コードは `test_outputs/trace_method_review/` に保存。再実行は同じ専用環境で、別checkoutなど既存出力のない場所を使用する。

```bash
.venv/bin/python test_outputs/trace_method_review/reproduce.py /absolute/path/to/KOPS_analysis_pipeline
```

このコードは既存の結果を上書きしない。productionコードと設定、原画像、既存FITS・Notebook成果物は変更していない。

## 次の実装判断に必要な比較

1. 同じ入力mask・探索窓・分散範囲を使い、現実装とspecreduceのGaussian方式を並べる。bin幅に対してspecreduceはbin数を指定する点に注意し、区切りと代表座標も揃えて比較する。
2. 1〜3次を候補にし、点の残差だけでなく、範囲端・外挿の挙動、bin幅を変えたときの安定性、抽出Netへの影響を確認する。
3. 暗い天体、複数天体、欠損・宇宙線を含む例で、失敗や誤った天体の追跡を確認する。公開パッケージでも初期位置・探索窓・手動traceの指定が必要になる。
4. 標準星などから形状を借りる場合は位置ずれの推定と確認を設ける。現在の `trace_from` は保存位置列をそのまま使い、自動で位置合わせする機能はない。

既存パッケージを採用する場合も、KOPSのdark品質bit、欠損を勝手に補正しない抽出、診断図、QA保存、CLIとNotebookの共通入口は維持する。
