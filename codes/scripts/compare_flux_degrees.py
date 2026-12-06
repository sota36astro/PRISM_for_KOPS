#!/usr/bin/env python3
"""Compare degree 3–8 Chebyshev response fits on the existing KOPS standard-star trial."""
import matplotlib.pyplot as plt
import numpy as np

from check_flux_reference import comparison_parser, metrics, standard_bands, validate_bands, write_csv

DEGREES = range(3, 9)
MAIN = 'spectral_mask'
STRICT = 'also_exclude_wave_bit2'
STARS = ['Feige34_d', 'HR718_d1', 'HR718_d2', 'HR718_d3']
EXPOSURE_COLORS = ['#1a608f', '#9b6e28', '#008772', '#894191']
DEGREE_COLORS = ['#616575', '#908125', '#4381a8', '#007c72', '#a34d74', '#bd551a']


def sweep(name, stem, mode, bands):
    scores, band_rows, models = [], [], {}
    common = None
    for degree in DEGREES:
        model, held = validate_bands(bands, degree)
        if common is None:
            common = held.keys()
        if held.keys() != common:
            raise ValueError(f'{stem}: cross-validation bands differ by degree')
        models[degree] = model
        fit_ratios = [band.recovery(model) for band in bands]
        fit = metrics(fit_ratios)
        predicted = metrics(list(held.values()))
        red_error = [held[band.start] for band in bands if 8400 <= band.start < 8900 and band.start in held]
        scores.append(dict(object=name, exposure=stem, mode=mode, degree=degree, fit_bands=fit['n'],
                           held_out_bands=predicted['n'], fit_rms_pct=fit['rms_pct'],
                           held_out_rms_pct=predicted['rms_pct'], held_out_max_abs_pct=predicted['max_abs_pct'],
                           red_median_signed_pct=metrics(red_error)['median_pct']))
        for band, ratio in zip(bands,fit_ratios,strict=True):
            band_rows.append(dict(exposure=stem, mode=mode, degree=degree, start_A=band.start,
                                  center_A=band.center, coverage_A=band.coverage,
                                  fit_error_pct=100*(ratio-1),
                                  held_out_error_pct=100*(held[band.start]-1) if band.start in held else None))
    return scores, band_rows, models


def transfer_checks(main_models, standard_by_exposure):
    rows = []
    for source, target in [('HR718_d2','HR718_d3'),('HR718_d3','HR718_d2')]:
        for degree, model in main_models[source].items():
            bands = [b for b in standard_by_exposure[target] if model.domain[0]<=b.center<=model.domain[1]]
            rows.append(dict(response_from=source, applied_to=target, degree=degree,
                             **metrics([b.recovery(model) for b in bands])))
    return rows


def draw_summary(scores, transfer, output):
    fig, axes = plt.subplots(2, 2, figsize=(10.4,7.4), layout='constrained', sharex=True)
    for ax,mode,field,title in [
        (axes[0,0],MAIN,'fit_rms_pct','Fitted bands'),
        (axes[0,1],MAIN,'held_out_rms_pct','Held-out 200 Å blocks'),
        (axes[1,0],STRICT,'held_out_rms_pct','Held out, excluding 03 model-disagreement bins'),
    ]:
        for stem,color in zip(STARS,EXPOSURE_COLORS,strict=True):
            values=[r[field] for r in scores if r['mode']==mode and r['exposure']==stem]
            ax.plot(DEGREES,values,'o-',ms=4,color=color,label=stem.removesuffix('_d'))
        ax.set_title(title,loc='left',fontsize=10)
        ax.set_ylabel('RMS residual (%)')
        if mode == STRICT:
            ax.set_yscale('log')
    axes[0,0].legend(fontsize=8,frameon=False,ncols=2)
    ax = axes[1,1]
    for source,color in [('HR718_d2',EXPOSURE_COLORS[2]),('HR718_d3',EXPOSURE_COLORS[3])]:
        values=[r['rms_pct'] for r in transfer if r['response_from']==source]
        other='d3' if source.endswith('d2') else 'd2'
        ax.plot(DEGREES,values,'o-',ms=4,color=color,label=f'{source[-2:]} response → {other}')
    ax.set_title('HR718 response applied to the other exposure',loc='left',fontsize=10)
    ax.set_ylabel('RMS residual (%)')
    ax.legend(fontsize=8,frameon=False)
    for ax in axes.flat:
        ax.set_xticks(list(DEGREES))
        ax.grid(axis='y',alpha=.23)
    fig.suptitle('KOPS flux calibration   |   Polynomial degree sweep',fontsize=15)
    fig.supxlabel('Chebyshev degree')
    fig.savefig(output/'flux_degree_summary.png',dpi=160)
    plt.close(fig)


def draw_wavelength_details(main_models, standard_by_exposure, band_rows, output):
    fig, axes = plt.subplots(4, 3, figsize=(14.4,10.1), sharex='col', layout='constrained')
    ticks = [5000,6000,7000,8000,9000]
    for i,stem in enumerate(STARS):
        response, fit, held = axes[i]
        bands = standard_by_exposure[stem]
        models = main_models[stem]
        points=np.array([band.center for band in bands])
        x=np.linspace(points[0],points[-1],1000)
        response.scatter(points,[band.response() for band in bands],color='#303641',s=9,zorder=3)
        for degree,color in zip(DEGREES,DEGREE_COLORS,strict=True):
            response.plot(x,np.exp(models[degree](x)),lw=1.2,color=color,label=str(degree))
        response.set_yscale('log')
        response.set_ylabel(f'{stem.removesuffix("_d")}\ncount cm² / erg',fontsize=9)
        source = {(row['degree'],row['start_A']):row for row in band_rows
                  if row['exposure']==stem and row['mode']==MAIN}
        for panel,field in [(fit,'fit_error_pct'),(held,'held_out_error_pct')]:
            for degree in DEGREES:
                shade = [source[degree,b.start][field] for b in bands]
                valid = np.array([v is not None for v in shade])
                starts=np.array([b.start for b in bands])[valid]
                values=np.array([v for v in shade if v is not None])
                # Each rectangle spans its 100 Å band; white gaps carry no tested value.
                grid=np.full((1,53),np.nan)
                grid[0,(starts-4400)//100]=values
                im=panel.pcolormesh(np.arange(4400,9800,100),[degree-.5,degree+.5],
                                    grid,cmap='RdBu_r',vmin=-15,vmax=15,shading='flat')
            panel.set_yticks(list(DEGREES))
            panel.set_xlim(4400,9700)
            panel.set_xticks(ticks)
    axes[0,0].legend(title='Degree',ncols=3,fontsize=8,title_fontsize=8,frameon=False,loc='lower left')
    for idx,title in enumerate(['Response and measured bands','Fitted-band residuals','Held-out 200 Å block residuals']):
        axes[0,idx].set_title(title,loc='left',fontsize=11)
    cbar = fig.colorbar(im, ax=axes[:,1:],shrink=.76,extend='both',pad=.018)
    cbar.set_label('Recovered − reference (%) of reference')
    fig.suptitle('KOPS standard stars   |   Where the flux residuals change',fontsize=15)
    fig.supxlabel('Air wavelength (Å)')
    fig.savefig(output/'flux_degree_wavelength.png',dpi=156)
    plt.close(fig)


def main():
    args=comparison_parser(__doc__).parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    main_models, standard_by_exposure = {}, {}
    summary, residuals = [], []
    for name,stem,measurements in standard_bands(args):
        for mode,bands in measurements.items():
            scores, band_rows, models = sweep(name,stem,mode,bands)
            summary.extend(scores)
            residuals.extend(band_rows)
            if mode == MAIN:
                main_models[stem] = models
                standard_by_exposure[stem] = bands
    transfer=transfer_checks(main_models,standard_by_exposure)
    draw_summary(summary,transfer,args.output)
    draw_wavelength_details(main_models,standard_by_exposure,residuals,args.output)
    write_csv(args.output/'degree_metrics.csv',summary)
    write_csv(args.output/'degree_residuals.csv',residuals)
    write_csv(args.output/'degree_transfer.csv',transfer)


if __name__=='__main__':
    main()
