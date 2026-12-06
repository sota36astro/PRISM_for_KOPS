# KOPS 標準星参照データの出所

将来の標準星観測は、装置の波長域をカバーする公開分光測光標準から選ぶ。観測の `OBJECT`、カタログ名、参照ファイルの版を明示的に対応付ける。参照データを更新するときは原本を保存し、URL、取得日、SHA-256、波長の媒体、フラックス単位、利用条件をここへ追記する。

## Feige 34 同梱原本

- ファイルは [feige34_stis_006.fits](feige34_stis_006.fits)。HST/STIS CALSPECの版 `006`。原本のバイト列を保持。
- 配布元はNASAのHSTデータを扱うSTScI。[CALSPEC標準星一覧](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec)・[取得した原本](https://ssb.stsci.edu/cdbs/calspec/feige34_stis_006.fits)
- 取得日は2026-12-05。SHA-256は `cc3fb9c95ddbec29dbe38fd9b3cd597e96fb6824944b8c763b3b67e8cdc5fac2`。
- `SCI` 表の `WAVELENGTH` は真空Å、`FLUX` は `FLAM`（erg s⁻¹ cm⁻² Å⁻¹）。3305行、約1148.6–10236.1 Å。`DATAQUAL=1` は良好、0は不良。統計誤差・系統誤差・参照スペクトルのFWHMは原本列を参照。
- 原本ヘッダーのフラックス尺度はBohlin, Hubeny & Rauch (2020)。引用時は原典に加えてNASA、STScI、HST/STISおよびCALSPECを明記する。[フラックス尺度の論文](https://doi.org/10.3847/1538-3881/ab94b4)・[STScIの利用方針](https://www.stsci.edu/copyright)・[MASTのデータ利用方針](https://plarchv1.stsci.edu/publishing/data-use)

## HR 718 開発時の比較データ

- HR 718（ξ² Cet）のCTIO/Hamuy参照データ。ESO配布表の16 Å帯域版を2026-12-05に取得した。中心は3300–10420 Å。第2列のフラックス尺度は 10⁻¹⁶ erg s⁻¹ cm⁻² Å⁻¹。KOPS旧IRAFの測定表と中心が一致する406帯域で、旧参照値÷ESO参照値の中央値は1.00426だった。[ESOのHR718ページ](https://www.eso.org/sci/observing/tools/standards/spectra/hr718.html)・[取得した原本](https://ftp.eso.org/pub/usg/standards/ctiostan/fhr718.dat)・[Hamuyの原著データ](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/II/179)
- SHA-256は `e6bd7e67fbc7c9fcdebdd51312088990ad4d2d6b0ae86d025e84a672523ddb19`。参照用の原本は [fhr718.dat](fhr718.dat)。開発時のコピーとSHA-256が一致する。公開配布物への原本同梱に必要な当該CTIOデータ固有の条件は確認中。ESO Science Archiveの一般再配布方針は別途参照できる。[ESOデータアクセス方針](https://www.eso.org/cms/eso-data-access-policy.html)

## BD+25 4655 同梱原本

- 観測FITSの OBJECT は bd254655。STScI公開の bd_25d4655_002.fits を原本のまま同梱する。TARGETID は BD+25D4655。旧版CALSPECの IUE＋Oke 合成参照で、可視域は Oke の地上観測。[CALSPEC配布ディレクトリ](https://ssb.stsci.edu/cdbs/calspec/)・[取得した原本](https://ssb.stsci.edu/cdbs/calspec/bd_25d4655_002.fits)・[Oke 1990](https://ui.adsabs.harvard.edu/abs/1990AJ.....99.1621O/abstract)
- 取得日は2026-12-06。SHA-256は d5ab550ce19a37b9f93adbaa3a0e377fe48fa6cbf0050669929ad24bfc919c37。無名のバイナリ表に5111行。WAVELENGTH は真空Åで約1148.6–9202.5 Å、FLUX は FLAM。DATAQUAL 列はなく、有限で正の参照フラックスを帯域積分に使う。統計誤差・系統誤差・FWHMは原本の列を参照。
- 暫定強度校正用。CALSPECの旧版地上データの精度と、参照表が約9200 Åで終わる点に留意する。[ESOのBD+25 4655ページ](https://www.eso.org/sci/observing/tools/standards/spectra/bd25d4655.html)・[STScIの利用方針](https://www.stsci.edu/copyright)


## BD+17 4708 原本

- 観測FITSの OBJECT は bd174708。CALSPECの [bd_17d4708_stisnic_007.fits](bd_17d4708_stisnic_007.fits)。TARGETID は BD+17D4708。真空波長約1710.6–24787.4 ÅとFLAMを収録。取得日は2026-12-06、SHA-256は 3db81e3d5973e17b2c7041aa1c6b5bde71a531db8aa2e614163b5866a2262837。[STScI公開原本](https://ssb.stsci.edu/cdbs/calspec/bd_17d4708_stisnic_007.fits)・[CALSPEC標準星表](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec.html)
- 長期の微小な光度変化が報告されており、260930の暫定強度校正で使う。[Rubin et al. 2022](https://doi.org/10.3847/1538-4365/ac7b7f)

## HD 338808 と HD 217086 の旧帯域校正表

- HD 338808 は BD+25 3941 と同一天体。[天体の識別](https://simbad.u-strasbg.fr/simbad/sim-id?Ident=HD+338808)・[Stone標準星の一覧](https://mthamilton.ucolick.org/techdocs/standards/Stds_Stone.html)
- HD 338808 の [bd253941_irscal.dat](bd253941_irscal.dat) の SHA-256は 304585f0d9561f0be69a392687bf93c1a1a1afd221f454791685d1b910fdf44e。HD 217086 の [hd217086_irscal.dat](hd217086_irscal.dat) は 6e91bc2dead87172cf6a8cd45580f4111e98b766ee1b98077552cad0dfdffd84。いずれも2026-12-06にIRAF 2.18.1のirscalから取得。ファイル名に出所を付け、バイト列は原本のまま保存。[BD+25 3941の原本](https://raw.githubusercontent.com/iraf-community/iraf/v2.18.1/noao/lib/onedstds/irscal/bd253941.dat)・[HD 217086の原本](https://raw.githubusercontent.com/iraf-community/iraf/v2.18.1/noao/lib/onedstds/irscal/hd217086.dat)
- 各78帯域。中心は3200–8370 Å。列は空気波長の帯域中心、AB等級、幅［Å］。IRAF standardの既定ゼロ点で波長フラックス密度に換算し、公開帯域に含まれる波長だけを比較する。HD 217086は古いKitt Peak測定間の不一致が報告されているため補助用とする。[IRAF standardの仕様](https://iraf.readthedocs.io/en/latest/tasks/noao/onedspec/standard.html)・[Massey & Gronwall 1990](https://adsabs.harvard.edu/pdf/1990ApJ...358..344M)
