"""Diagnostics shared by the CLI and Jupyter notebooks."""
from __future__ import annotations

import os
from pathlib import Path
import tempfile

import numpy as np


def ds9_bb_colormap():
    """DS9's default bb RGB control points (contrast=1, bias=0.5, no invert).

    Source: SAOImageDS9/tksao/colorbar/default.C, BBColorMap constructor.
    https://github.com/SAOImageDS9/SAOImageDS9/blob/master/tksao/colorbar/default.C
    This specifies colour only; image scaling/cuts are separate display choices.
    """
    from matplotlib.colors import LinearSegmentedColormap
    channels = {
        'red': [(0., 0., 0.), (.5, 1., 1.), (1., 1., 1.)],
        'green': [(0., 0., 0.), (.25, 0., 0.), (.75, 1., 1.), (1., 1., 1.)],
        'blue': [(0., 0., 0.), (.5, 0., 0.), (1., 1., 1.)],
    }
    return LinearSegmentedColormap('ds9_bb', channels, N=1024)


def _display_limits(image, high_percentile):
    finite = image[np.isfinite(image)]
    low, high = np.percentile(finite, [5, high_percentile]) if len(finite) else (0., 1.)
    if high <= low:
        high = low + max(1., abs(low)*1e-6)
    return low, high


def _mark_regions(ax, x, trace, cfg):
    ax.plot(x, trace.centers, color='tomato', lw=1., label='Trace centre', zorder=5)
    lower, upper = trace.centers-cfg.aperture_width/2, trace.centers+cfg.aperture_width/2
    ax.fill_between(x, lower, upper, color='orange', alpha=.18, label='Aperture', zorder=3)
    ax.plot(x, lower, color='orange', lw=.8, zorder=4)
    ax.plot(x, upper, color='orange', lw=.8, zorder=4)
    if cfg.background_subtract:
        for index, (a, b) in enumerate(cfg.background_intervals):
            ax.fill_between(x, trace.centers+a, trace.centers+b, color='cyan', alpha=.18,
                            label='Sky regions' if index == 0 else None, zorder=3)
            ax.plot(x, trace.centers+a, color='cyan', alpha=.8, lw=.6, zorder=4)
            ax.plot(x, trace.centers+b, color='cyan', alpha=.8, lw=.6, zorder=4)


def _report_layout(metadata, *, trace_ok):
    os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'kops-matplotlib'))
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(23, 10), constrained_layout=True)
    source = Path(metadata.get('source') or '').stem
    name = str(metadata.get('object') or '').strip() or source or 'Unknown object'
    try:
        seconds = float(metadata.get('exptime'))
    except (TypeError, ValueError):
        seconds = np.nan
    exposure = f'{seconds:g} s' if np.isfinite(seconds) and seconds >= 0 else 'unknown'
    fig.suptitle(f'{name}   |   Exposure {exposure}', x=.02, ha='left',
                 fontsize=24, fontweight='bold', parse_math=False)
    fig.text(.98, .99, 'TRACE SUCCESS' if trace_ok else 'TRACE FAILED',
             ha='right', va='top', fontsize=16, fontweight='bold', color='white',
             bbox=dict(boxstyle='round,pad=.25', linewidth=0,
                       facecolor='#176348' if trace_ok else '#9d302d'))
    context, report = fig.subfigures(1, 2, width_ratios=[9, 14], wspace=.03)
    return fig, context.subplots(), report.subplots(3, 2)


def _full_image(ax, image):
    from astropy.visualization import AsinhStretch, ImageNormalize
    vmin, vmax = _display_limits(image, 99.5)
    ax.imshow(image, origin='lower', aspect='equal', cmap=ds9_bb_colormap(),
              norm=ImageNormalize(vmin=vmin, vmax=vmax, stretch=AsinhStretch()))


def extraction_figure(spectrum, frame=None):
    """Return the original six-panel report with a full frame at left.

    The full frame shows all spatial and dispersion pixels in the oriented
    input image, with trace/aperture/sky regions in zero-based coordinates.
    Only display contrast is stretched; extraction values remain untouched.
    With no frame, the original input is reloaded only for visualization.
    """
    from matplotlib.patches import Rectangle

    if frame is None and spectrum.metadata.get('source'):
        from .io import load_dark_subtracted
        frame = load_dark_subtracted(spectrum.metadata['source'],
            dispersion_axis=spectrum.metadata.get('dispersion_axis_fits'), require_darksub=False)

    # Keep the original 14x10 six-panel report on the right and place an
    # independent full-frame view at left. Equal x/y pixel scales prevent distortion.
    fig, overview, axes = _report_layout(spectrum.metadata, trace_ok=True)
    x, trace, cfg = spectrum.pixel, spectrum.trace, spectrum.config
    center = float(np.median(trace.centers))
    image_colormap = ds9_bb_colormap()

    if frame is not None:
        ny, nx = frame.data.shape
        # Retain the former +/-40 pixel zoom while including wider user-defined
        # apertures/sky regions and the complete excursion of a curved trace.
        offsets = [-40., 40., -cfg.aperture_width/2-5, cfg.aperture_width/2+5]
        if cfg.background_subtract:
            offsets.extend(value for pair in cfg.background_intervals for value in pair)
        low = max(0, int(np.floor(trace.centers.min()+min(offsets)-1)))
        high = min(ny, int(np.ceil(trace.centers.max()+max(offsets)+2)))
        image = np.where(frame.mask, np.nan, frame.data)
        _full_image(overview, image)
        _mark_regions(overview, x, trace, cfg)
        overview.add_patch(Rectangle((-.5, low-.5), nx, high-low, fill=False,
            edgecolor='magenta', linestyle='--', linewidth=.9, label='Zoom extent', zorder=6))
        overview.set(xlim=(-.5, nx-.5), ylim=(-.5, ny-.5))
        overview.legend(loc='upper right', fontsize=8, framealpha=.85)

        cut = image[low:high]
        vmin, vmax = _display_limits(cut, 98)
        axes[0, 0].imshow(cut, origin='lower', aspect='auto', cmap=image_colormap,
            extent=(-.5, nx-.5, low-.5, high-.5), vmin=vmin, vmax=vmax)
        _mark_regions(axes[0, 0], x, trace, cfg)
        axes[0, 0].set(xlim=(-.5, nx-.5), ylim=(low-.5, high-.5))

        from .extraction import _median
        prof = _median(image, axis=1)
        axes[0, 1].plot(np.arange(ny), prof, lw=.8)
        axes[0, 1].axvline(center, c='tomato')
        axes[0, 1].set(xlim=(low, high), xlabel='Spatial pixel (zero-based)', ylabel='Median counts')
    else:
        overview.text(.5, .5, 'Full input image unavailable: pass frame to extraction_figure',
                      ha='center', va='center', transform=overview.transAxes)

    overview.set(title='Full frame: original pixel aspect ratio\nDS9 bb; trace, aperture and sky (asinh display)',
                 xlabel='Native dispersion pixel (zero-based)', ylabel='Spatial pixel (zero-based)')
    axes[0, 0].set(title='Trace zoom: aperture and sky (DS9 bb)',
                    xlabel='Native dispersion pixel', ylabel='Spatial pixel (zero-based)')
    axes[0, 1].set_title('Spatial profile over dispersion columns')
    axes[1, 0].plot(x, trace.centers-center, label='Trace model')
    if trace.sample_x:
        xx, yy, used = np.array(trace.sample_x), np.array(trace.sample_y), np.array(trace.sample_used)
        axes[1, 0].scatter(xx[used], yy[used]-center, s=9, label='Used bins')
        axes[1, 0].scatter(xx[~used], yy[~used]-center, s=12, marker='x', label='Rejected bins')
    axes[1, 0].set(xlabel='Native dispersion pixel', ylabel='Trace - median (pixel)', title='Trace fit')
    for label, values in [('Aperture sum', spectrum.raw_counts), ('Integrated sky', spectrum.sky_counts),
                          ('Net counts', spectrum.net_counts)]:
        axes[1, 1].plot(x, values, label=label, lw=.8)
    finite = np.concatenate([a[np.isfinite(a)] for a in [spectrum.raw_counts, spectrum.sky_counts, spectrum.net_counts]])
    if len(finite):
        lo, hi = np.percentile(finite, [1, 99])
        margin = max((hi-lo)*.1, 1)
        axes[1, 1].set_ylim(lo-margin, hi+margin)
    axes[1, 1].set(xlabel='Native dispersion pixel', ylabel='Integrated detector counts', title='No wavelength resampling')
    axes[2, 0].plot(x, spectrum.coverage, label='Valid aperture fraction')
    axes[2, 0].axhline(cfg.min_coverage, c='r', ls='--', label='Minimum coverage')
    axes[2, 0].set(ylim=(-.05, 1.05), xlabel='Native dispersion pixel', ylabel='Coverage')
    axes[2, 1].axis('off')
    rms_label = f'{trace.rms:.4f}' if trace.rms is not None else 'not fitted'
    text = [f"State: {spectrum.qa['state']}", f"Trace: {trace.method}; RMS={rms_label}",
            f"Usable columns: {spectrum.qa['usable_columns']}/{len(x)}",
            f"Variance: {spectrum.qa['variance_source']}",
            'Missing aperture light is not reconstructed.']
    text.extend(spectrum.qa['warnings'][:5])
    import textwrap
    axes[2, 1].text(0, 1, '\n'.join(textwrap.fill(t, 65) for t in text), va='top', fontsize=9)
    for ax in [axes[1, 0], axes[1, 1], axes[2, 0]]:
        ax.grid(alpha=.25)
        ax.legend(fontsize=8)
    return fig

def trace_failure_figure(frame, attempt, cfg, error):
    """Show the actual trace attempt at the stage where it stopped."""
    import textwrap
    from matplotlib.patches import Rectangle
    from .extraction import _median

    fig, full, axes = _report_layout(frame.metadata, trace_ok=False)
    (zoom, profile_ax), (fit_ax, snr_ax), (valid_ax, reason_ax) = axes
    image = np.where(frame.mask, np.nan, frame.data)
    ny, nx = image.shape
    first, stop = attempt.x_range or (0, nx)
    y0, y1 = attempt.window or (0, ny)
    seed = attempt.seed
    low, high = 0, ny
    if seed is not None:
        half_width = max(40, cfg.search_radius+5)
        low = max(0, int(np.floor(seed-half_width)))
        high = min(ny, int(np.ceil(seed+half_width))+1)

    _full_image(full, image)
    full.set(title='Full frame (DS9 bb)', xlabel='Dispersion pixel', ylabel='Spatial pixel')
    cut = image[low:high, first:stop]
    vmin, vmax = _display_limits(cut, 98)
    zoom.imshow(cut, origin='lower', aspect='auto', cmap=ds9_bb_colormap(),
                extent=(first-.5, stop-.5, low-.5, high-.5), vmin=vmin, vmax=vmax)
    zoom.set(title='Initial centre and search window' if seed is not None else 'Input view (no initial centre)',
             xlabel='Dispersion pixel', ylabel='Spatial pixel')
    if seed is not None:
        full.add_patch(Rectangle((first-.5, low-.5), stop-first, high-low, fill=False,
                                 edgecolor='magenta', ls='--', label='Zoom extent'))
        for ax in (full, zoom):
            ax.hlines(seed, first-.5, stop-.5, colors='lime', lw=1., label='Initial centre')
            ax.add_patch(Rectangle((first-.5, y0-.5), stop-first, y1-y0, fill=False,
                                   edgecolor='cyan', ls=':', label='Search window'))
        full.legend(loc='upper right', fontsize=8)
        profile_ax.axvspan(y0-.5, y1-.5, color='cyan', alpha=.15)
        profile_ax.axvline(seed, color='forestgreen', ls='--')
    profile = attempt.profile if attempt.profile is not None else _median(image[:, first:stop], axis=1)
    profile_ax.plot(np.arange(low, high), profile[low:high], lw=1.)
    profile_ax.set(xlim=(low-.5, high-.5), xlabel='Spatial pixel', ylabel='Median counts',
                   title='Spatial profile in the displayed range')
    # Show measured peaks/model only when FitTrace actually returned them.
    if attempt.peak_y is not None:
        fit_ax.scatter(attempt.peak_x, attempt.peak_y, s=12, label='Measured bin centres')
        if attempt.model_y is not None:
            fit_ax.plot(np.arange(first, stop), attempt.model_y, color='tomato', label='Rejected model')
        fit_ax.set(xlabel='Dispersion pixel', ylabel='Spatial pixel', title='Rejected trace fit')
        fit_ax.legend(fontsize=8)
    else:
        fit_ax.plot(np.arange(ny), profile, lw=.8)
        if seed is not None:
            fit_ax.axvline(seed, color='forestgreen', ls='--')
        fit_ax.set(xlabel='Spatial pixel', ylabel='Median counts', title='Spatial profile across the full frame')
    if attempt.bin_snr:
        values = np.asarray(attempt.bin_snr)
        passed = values >= cfg.min_snr
        xx = attempt.bin_x[:len(values)]
        snr_ax.scatter(xx[passed], values[passed], s=12, label='Passed')
        snr_ax.scatter(xx[~passed], values[~passed], marker='x', color='tomato', label='Below threshold')
        snr_ax.axhline(cfg.min_snr, ls='--', lw=1, color='gray')
        snr_ax.legend(fontsize=8)
        snr_ax.set(xlabel='Dispersion pixel', ylabel='Detection S/N')
    else:
        snr_ax.text(.5, .5, 'Bin measurements unavailable', ha='center', transform=snr_ax.transAxes)
        snr_ax.set_xticks([])
        snr_ax.set_yticks([])
    snr_ax.set_title('Trace detection by dispersion bin')
    valid = ~frame.mask[y0:y1, first:stop]
    valid_ax.plot(np.arange(first, stop), valid.mean(axis=0), lw=.9)
    valid_ax.set(ylim=(-.05, 1.05), xlabel='Dispersion pixel', ylabel='Valid pixel fraction',
                 title='Input coverage in '+('search window' if attempt.window else 'full frame'))
    for ax in (profile_ax, fit_ax, valid_ax):
        ax.grid(alpha=.2)
    source = Path(frame.metadata.get('source') or '').name
    lines = [source, str(error)] if source else [str(error)]
    if seed is not None:
        kind = 'configured' if cfg.initial_center is not None else 'automatic'
        lines.append(f'Initial centre ({kind}): y = {seed:.2f} px; search rows {y0} to {y1-1}')
    if attempt.profile_snr is not None:
        lines.append(f'Spatial profile S/N: {attempt.profile_snr:.2f} (minimum {cfg.min_snr:g})')
    if attempt.bin_snr:
        lines.append(f'Significant bins: {passed.sum()} / {len(values)} (minimum {cfg.min_bins})')
    if attempt.rms is not None:
        lines.append(f'Fit RMS: {attempt.rms:.3f} px (maximum {cfg.max_rms:g})')
    reason_ax.axis('off')
    reason_ax.text(0, 1, '\n\n'.join(textwrap.fill(line, 67) for line in lines),
                   transform=reason_ax.transAxes, va='top', fontsize=10)
    return fig
