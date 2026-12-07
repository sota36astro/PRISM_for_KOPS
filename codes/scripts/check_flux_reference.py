#!/usr/bin/env python3
"""Compare the masked standard-star spectra with local CALSPEC and ESO references."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from check_continuum_masks import classify, continuum, inspect_spikes, read_sample, write_csv


from kops.flux_bands import (
    DEFAULT_DEGREE, measure_bands, metrics, read_calspec, read_eso, validate_bands,
)


def plot_exposures(results, name, output, degree):
    fig, axes = plt.subplots(3, len(results), figsize=(max(6.4,5.4*len(results)),8.4),
                             squeeze=False, sharex='col', layout='constrained')
    for col,(stem, bands, model, cv, strict_starts) in enumerate(results):
        flux, sensitivity, residual = axes[:, col]
        w = np.array([b.center for b in bands])
        measured = np.array([b.response() for b in bands])
        recovered = np.array([b.recovery(model) for b in bands])
        ref = np.array([b.reference.sum()/b.coverage for b in bands])
        clean = np.array([b.start in strict_starts for b in bands])
        xfit = np.linspace(w.min(),w.max(),400)
        for ax in (sensitivity, residual):
            ax.grid(axis='y',alpha=.2)
        flux.plot(w,ref,'o',color='#17719b',ms=4,label='Reference')
        flux.plot(w,ref*recovered,'x',color='#c5541f',ms=5,label='Recovered KOPS')
        flux.set_yscale('log')
        flux.set_title(stem,loc='left',fontsize=11)
        sensitivity.semilogy(xfit,np.exp(model(xfit)),color='#167168',lw=1.6,label=f'Degree {degree}')
        sensitivity.scatter(w[clean],measured[clean],color='#167168',s=19)
        sensitivity.scatter(w[~clean],measured[~clean],facecolors='none',edgecolors='#666',
                            s=23,label='Includes 03 model-disagreement bins')
        residual.axhspan(.9,1.1,color='#22806e',alpha=.11)
        residual.axhline(1,color='.45',lw=.7)
        residual.scatter(w,recovered,color='#167168',s=21,label='Used in fit')
        test = [b for b in bands if b.start in cv]
        residual.scatter([b.center for b in test],[cv[b.start] for b in test],marker='x',
                         color='#9a4c84',s=25,label='200 Å block left out')
        residual.set_xlabel('Air wavelength (Å)')
        residual.set_ylim(min(.8,min([*recovered,*cv.values()])-.04),
                          max(1.2,max([*recovered,*cv.values()])+.04))
    axes[0,0].set_ylabel('Flux density\n(erg s⁻¹ cm⁻² Å⁻¹)')
    axes[1,0].set_ylabel('Response\n(count cm² / erg)')
    axes[2,0].set_ylabel('Recovered / reference')
    for ax in axes[:,0]: ax.legend(fontsize=8,loc='best',frameon=False)
    fig.suptitle(f'{name}   |   Degree {degree} continuum comparison',fontsize=15)
    fig.savefig(output/f'{name}_reference.png',dpi=145)
    plt.close(fig)


def cross_check(models, bands, output):
    fig, ax = plt.subplots(figsize=(9,4.25),layout='constrained')
    rows = []
    for source,target,color in [('HR718_d2','HR718_d3','#17719b'),('HR718_d3','HR718_d2','#b55325'),
                                ('HR718_d2','HR718_d1','#777777')]:
        model = models[source]
        sample = [b for b in bands[target] if model.domain[0]<=b.center<=model.domain[1]]
        ratio = np.array([b.recovery(model) for b in sample])
        ax.plot([b.center for b in sample],ratio,'o',ms=4,color=color,label=f'{source} response → {target}')
        rows.append(dict(response_from=source, applied_to=target, **metrics(ratio)))
    ax.axhline(1,color='.45',lw=.8)
    ax.axhspan(.9,1.1,color='#22806e',alpha=.11)
    ax.set(xlabel='Air wavelength (Å)',ylabel='Recovered / reference',title='HR718 response transferred between exposures')
    ax.legend(loc='best',fontsize=9,frameon=False)
    fig.savefig(output/'HR718_cross_exposure.png',dpi=145)
    plt.close(fig)
    write_csv(output/'cross_exposure.csv',rows)
    return rows


def comparison_parser(description):
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--workdir',type=Path,default=project.parent/'workdir')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--feige34', type=Path, required=True,
                        help='Local CALSPEC feige34_stis_006.fits for the historical comparison')
    parser.add_argument('--hr718',type=Path,default=project/'reference_data/standards/fhr718.dat')
    return parser


def standard_bands(args):
    """Measure both mask selections once, with the same cross-exposure spike checks."""
    references = {'Feige34': read_calspec(args.feige34), 'HR718': read_eso(args.hr718)}
    exposures = read_sample(args.workdir)
    candidates = {obs['stem']: inspect_spikes(obs) for obs in exposures}
    classify([c for records in candidates.values() for c in records])
    for exp in exposures:
        name, stem = exp['obj'], exp['stem']
        if name not in references:
            continue
        _, keep, strict, _, _, _ = continuum(exp, candidates[stem])
        yield name, stem, {
            'spectral_mask': measure_bands(exp, keep, references[name]),
            'also_exclude_wave_bit2': measure_bands(exp, strict, references[name]),
        }


def main():
    parser = comparison_parser(__doc__)
    parser.add_argument('--degree', type=int, choices=range(3,9), default=DEFAULT_DEGREE,
                        help=f'Chebyshev degree (default: {DEFAULT_DEGREE})')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    groups = {'Feige34': [], 'HR718': []}
    models, bands_by_obs, summary = {}, {}, []
    band_rows = []
    for name, stem, measurements in standard_bands(args):
        rows = {}
        for mode, b in measurements.items():
            model, cv = validate_bands(b, args.degree)
            ratios = [band.recovery(model) for band in b]
            summary.append(dict(exposure=stem, mode=mode, fit_bands=len(b),
                                fit_rms_pct=metrics(ratios)['rms_pct'], **metrics(list(cv.values()))))
            band_rows.extend(dict(exposure=stem, mode=mode, start=band.start, center=band.center,
                                  coverage_A=band.coverage,response=band.response(),recovered_ratio=ratio,
                                  held_out_ratio=cv.get(band.start)) for band,ratio in zip(b,ratios,strict=True))
            rows[mode] = (b,model,cv)
        b,model,cv = rows['spectral_mask']
        groups[name].append((stem,b,model,cv,{band.start for band in rows['also_exclude_wave_bit2'][0]}))
        models[stem],bands_by_obs[stem] = model,b
    for name,results in groups.items():
        plot_exposures(results,name,args.output,args.degree)
    write_csv(args.output/'reference_metrics.csv',summary)
    write_csv(args.output/'reference_bands.csv',band_rows)
    for entry in summary+cross_check(models,bands_by_obs,args.output):
        print(entry)


if __name__=='__main__':
    main()
