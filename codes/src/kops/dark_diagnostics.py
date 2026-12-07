"""Static stage 01 figures for both notebooks and CLI (DS9 bb colour map)."""
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.visualization import AsinhStretch, ImageNormalize

from .diagnostics import ds9_bb_colormap
from .dark_quality import edge_masks


def _show(ax, data, cfg, title, limits=None):
    from matplotlib.patches import Rectangle
    finite = data[np.isfinite(data)]
    low, high = np.percentile(finite, [3, 99.5]) if finite.size else (0., 1.)
    if limits is not None:
        low, high = limits
    if high <= low:
        high = low+1
    artist = ax.imshow(data, origin='lower', aspect='equal', cmap=ds9_bb_colormap(),
              norm=ImageNormalize(vmin=low, vmax=high, stretch=AsinhStretch()))
    colorbar = ax.figure.colorbar(artist, ax=ax, fraction=.046, pad=.02)
    colorbar.set_label('Native counts')
    for mask in edge_masks(data.shape, cfg):
        y, x = np.where(mask)
        ax.add_patch(Rectangle((x.min()-.5, y.min()-.5), x.max()-x.min()+1, y.max()-y.min()+1,
                              fill=False, edgecolor='cyan', linewidth=1.1))
    ax.set(title=title, xlabel='Native x pixel (zero-based)', ylabel='Native y pixel (zero-based)')


def overview_figure(run):
    import matplotlib.pyplot as plt
    figure, axes = plt.subplots(2, 2, figsize=(14, 9), constrained_layout=True)
    darks = [x for x in run.exposures if x.path in run.dark_records]
    for accepted, color, label in [(True, 'tab:blue', 'Accepted dark'), (False, 'tab:red', 'Rejected dark')]:
        selected = [x for x in darks if run.dark_records[x.path]['accepted'] == accepted]
        axes[0, 0].scatter([float(x.seconds) for x in selected],
            [run.dark_records[x.path]['median'] for x in selected], c=color, label=label, s=28)
    q = run.cfg.quality
    if q.max_dark_median is not None:
        axes[0, 0].axhline(q.max_dark_median, color='tab:red', ls='--', lw=.9, label='Empirical median limit')
    exposure_times = [float(x.seconds) for x in darks]
    longest = max(exposure_times, default=0.)
    if q.reference_enabled and longest > q.reference_min_exptime:
        first = max(np.nextafter(q.reference_min_exptime, np.inf), min(exposure_times))
        times = np.linspace(first, longest, 200)
        level = q.reference_slope*times+q.reference_intercept
        axes[0, 0].plot(times, level, c='gray', ls='--', label='Configured empirical reference')
        axes[0, 0].fill_between(times, level*(1-q.reference_tolerance), level*(1+q.reference_tolerance),
                               color='gray', alpha=.15)
    axes[0, 0].set(xlabel='Exposure time (s)', ylabel='Slit-free median (native counts)', title='Dark frames and reference')
    axes[0, 0].legend(fontsize=8)
    rows = [x for x in run.exposures if x.path in run.raw_stats]
    axes[0, 1].plot(np.arange(len(rows)), [run.raw_stats[x.path]['lower_median'] for x in rows], '.-', label='Lower edge')
    axes[0, 1].plot(np.arange(len(rows)), [run.raw_stats[x.path]['upper_median'] for x in rows], '.-', label='Upper edge')
    axes[0, 1].set(xlabel='Exposure index (time order; obslog.tsv)', ylabel='Native counts', title='All raw frames: slit-free edges')
    axes[0, 1].legend(fontsize=8)
    science = [row for row in run.results if row.get('residual_stats')]
    for key, label in [('lower_median', 'Lower edge'), ('upper_median', 'Upper edge')]:
        axes[1, 0].plot(np.arange(len(science)), [row['residual_stats'][key] for row in science], 'o-', label=label)
    if run.cfg.residual_limit is not None:
        for sign in (-1, 1):
            axes[1, 0].axhline(sign*run.cfg.residual_limit, color='red', ls='--', lw=.8)
    axes[1, 0].set(xlabel='Non-dark exposure index', ylabel='Residual counts', title='After dark subtraction: both edge bands')
    axes[1, 0].legend(fontsize=8)
    axes[1, 1].axis('off')
    lines = ['Independent high-dark reference by exposure time:', 'time [s]   high / n     exact 95% interval']
    for row in run.rates():
        n, high, interval = row['reference_tested'], row['reference_high'], row['high_fraction_ci95']
        label = f'{high}/{n}       [{interval[0]:.3f}, {interval[1]:.3f}]' if high is not None else f"not tested / {row['frames']}"
        lines.append(f"{row['exptime_s']:7g}     {label}")
    lines += ['', 'Rates describe these data only; exposure time is',
              'confounded with date, temperature and acquisition order.',
              'A raised science-frame edge level is a background anomaly;',
              'it does not alone establish its physical cause.']
    axes[1, 1].text(0, 1, '\n'.join(lines), va='top', fontsize=9, family='monospace')
    for ax in [axes[0, 0], axes[0, 1], axes[1, 0]]:
        ax.grid(alpha=.25)
    figure.suptitle(f'Stage 01 quality review — {run.date}')
    return figure


def image_figure(run, image):
    import matplotlib.pyplot as plt
    item = next((x for x in run.exposures if x.path.name == str(image) or str(x.path) == str(image)), None)
    if item is None:
        raise ValueError(f'Image not found: {image}')
    raw = fits.getdata(item.path).astype(float)
    row = next((r for r in run.results if r['input'] == str(item.path)), None)
    figure, axes = plt.subplots(1, 3, figsize=(17, 6), constrained_layout=True)
    quality = run.cfg.quality if item.role == 'dark' else run.cfg.image_quality_config
    _show(axes[0], raw, quality, item.path.name+'\nRaw; cyan = slit-free statistics')
    if row and 'data' in row:
        master = next(m for m in run.masters if m.name == row['master'])
        _show(axes[1], master.data, quality, master.name+'\nMatched master; independent display cuts')
        _show(axes[2], row['data'], quality, 'Raw - master\n'+row['status'])
    else:
        for ax in axes[1:]:
            ax.axis('off')
        axes[1].text(.1, .5, 'Run master selection / subtraction to inspect residuals.')
    return figure
