"""Response comparison and calibrated-spectrum review figures."""
import csv
import json
from pathlib import Path

from astropy.io import fits
from matplotlib import pyplot as plt
import numpy as np

from .flux_masks import TELLURIC
from .flux_workflow import DEGREES, FluxDQ
from .products import product_update

COLORS = {5: '#09748a', 6: '#cc5128', 7: '#7253a2'}


def rms_label(value):
    return 'n/a' if value is None else f'{value:.2f}%'


def comparison_figure(trial):
    fig, (response, fit, holdout) = plt.subplots(3, 1, figsize=(11, 9), sharex=True,
                                                 layout='constrained')
    centers = {band.start: band.center for band in trial.bands}
    response.scatter(list(centers.values()), [band.response() for band in trial.bands],
                     color='0.25', facecolor='white', s=23, zorder=4,
                     label=f'Measured ({len(centers)} bands)')
    for degree, candidate in trial.candidates.items():
        color = COLORS[degree]
        model = candidate.model
        summary = candidate.summary()
        sample = np.linspace(*model.domain, 600)
        response.plot(sample, np.exp(model(sample)), color=color, label=f'Degree {degree}')
        for ax, ratios, key in [(fit, candidate.fitted, 'fit_rms_pct'),
                                (holdout, candidate.predicted, 'prediction_rms_pct')]:
            ax.plot([centers[start] for start in ratios], [100*(ratio-1) for ratio in ratios.values()],
                    linestyle='none', marker={5: 'o', 6: 's', 7: 'x'}[degree], markersize=4,
                    color=color, label=f'Degree {degree}  ·  RMS {rms_label(summary[key])} (n={len(ratios)})')
    missing = sorted(set(DEGREES)-trial.candidates.keys())
    if missing:
        response.text(.02, .05, f'Insufficient bands for degree {", ".join(map(str, missing))}',
                      transform=response.transAxes)
    response.set(yscale='log', ylabel=r'Response [counts / (erg cm$^{-2}$)]',
                 title='Measured and fitted response')
    fit.set(title='Recovery on fitted bands', ylabel='Flux residual [%]')
    holdout.set(title='Prediction on held-out 200 Å blocks', ylabel='Flux residual [%]',
                xlabel='Air wavelength [Å]')
    for ax in (response, fit, holdout):
        ax.grid(alpha=.2)
        ax.legend(loc='best', fontsize=9)
    for ax in (fit, holdout):
        ax.axhline(0, color='0.45', lw=0.8)
    standard = trial.standard['path'].name
    if len(trial.standards) > 1:
        standard = f'{trial.standard["obj"]} ({len(trial.standards)} combined exposures)'
    fig.suptitle(f'{trial.day}  |  {standard}  |  Stage 04 response comparison', fontsize=14)
    return fig


def save_comparison(trial):
    """Publish the plot, comparison metrics, and per-band residuals together."""
    fig = comparison_figure(trial)
    try:
        with product_update(trial.root) as transaction:
            png = transaction/trial.figure.relative_to(trial.root)
            png.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(png, dpi=140)
            report = dict(date=trial.day, run_id=trial.run_id, standard=str(trial.standard['path']),
                          standard_sha=trial.standard['sha'], reference=str(trial.reference),
                          reference_format=trial.reference_format, reference_sha=trial.reference_sha,
                          standard_checks=trial.standard_checks,
                          degrees=[candidate.summary() for candidate in trial.candidates.values()],
                          unavailable_degrees=sorted(set(DEGREES)-trial.candidates.keys()),
                          exclude_wave_bit2=trial.exclude_wave_bit2, unavailable_inputs=trial.unavailable,
                          masked_standard_pixels=trial.masked_standard_pixels)
            png.with_suffix('.json').write_text(json.dumps(report, indent=2, ensure_ascii=False)+'\n')
            with png.with_suffix('.csv').open('w', newline='') as stream:
                writer = csv.writer(stream)
                writer.writerow(['degree','band_start_A','band_width_A','center_A','coverage_A','response',
                                 'fit_residual_pct','prediction_residual_pct'])
                for degree, candidate in trial.candidates.items():
                    for band in trial.bands:
                        prediction = candidate.predicted.get(band.start)
                        writer.writerow([degree, band.start, band.width, band.center, band.coverage, band.response(),
                                         100*(candidate.fitted[band.start]-1),
                                         None if prediction is None else 100*(prediction-1)])
    finally:
        plt.close(fig)
    return trial.figure


def save_spectrum_overview(trial, results, degree):
    """Plot each saved spectrum at native sampling, in pages of at most six."""
    saved = [row for row in results if row['status'] in ('saved', 'coadded')]
    if not saved:
        return []
    directory = trial.figure.parent/'overview'/trial.run_id
    pages = []
    page_size = 6
    with product_update(trial.root) as transaction:
        for start in range(0, len(saved), page_size):
            page = saved[start:start+page_size]
            cols = min(2, len(page))
            rows = (len(page)+cols-1)//cols
            fig, axes = plt.subplots(rows, cols, squeeze=False, sharex=True,
                                     figsize=(6.2*cols, 2.6*rows+.9), layout='constrained')
            try:
                for i, (ax, row) in enumerate(zip(axes.flat, page)):
                    path = Path(row['product'])
                    with fits.open(path) as hdus:
                        table = hdus['SPECTRUM'].data
                        wave, flux = table['WAVE'], table['FLUX']
                        spikes = ((table['FLUX_DQ'] & FluxDQ.SPIKE) != 0) & np.isfinite(flux)
                        ax.plot(wave, flux, color='#286d9b', lw=.85)
                        for j, (lo, hi) in enumerate(TELLURIC):
                            ax.axvspan(lo, hi, color='#e8aa55', alpha=.18,
                                       label='Telluric band' if j == 0 else None)
                        ax.scatter(wave[spikes], flux[spikes], color='#b84037', s=11,
                                   label='Suspect pixel', zorder=3)
                        exposure = float(hdus[0].header['EXPTIME'])
                        combined = hdus[0].header.get('NCOMBINE')
                    duration = f'{exposure:g} s' if combined is None else f'{combined} exp, {exposure:g} s'
                    ax.set_title(f'{path.name}  |  {duration}', fontsize=10, loc='left')
                    ax.axhline(0, color='0.55', lw=.65, zorder=0)
                    ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))
                    ax.tick_params(labelbottom=True)
                    if i == 0:
                        ax.legend(loc='best', fontsize=8)
                for ax in list(axes.flat)[len(page):]:
                    ax.remove()
                axes[0, 0].set_xlim(trial.candidates[degree].model.domain)
                fig.suptitle(f'{trial.day}  |  Calibrated spectra  |  Degree {degree}'
                             f'  |  {start+1}–{start+len(page)} / {len(saved)}')
                fig.supxlabel('Air wavelength (Å)')
                fig.supylabel(r'Flux density (erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)')
                path = directory/f'spectra_degree{degree}_{len(pages)+1:02}.png'
                staged = transaction/path.relative_to(trial.root)
                staged.parent.mkdir(parents=True, exist_ok=True)
                fig.savefig(staged, dpi=140)
                pages.append(path)
            finally:
                plt.close(fig)
    return pages
