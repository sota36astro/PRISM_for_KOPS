"""Previews and paged views of a single wavelength-calibration run."""
from pathlib import Path

import numpy as np
from astropy.io import fits

from .products import product_update


def save_review_figure(night, figure, name):
    """Publish a notebook figure under the same root as the batch diagnostics."""
    name = Path(name)
    if name.is_absolute() or '..' in name.parts:
        raise ValueError('Expected a relative figure name within the review directory')
    path = night.figure_dir/name
    with product_update(night.publish_root) as stage:
        target = stage/path.relative_to(night.publish_root)
        target.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(target, dpi=130)
    return path


def draw_spectrum(ax, wave, counts, wave_dq):
    ax.plot(wave, counts, color='0.44', lw=.8)
    ax.plot(wave, np.where(wave_dq == 0, counts, np.nan), color='tab:blue', lw=.8)


def spectrum_pages(night, results):
    """Yield contact sheets from successful FITS in this run, preserving native pixels."""
    import matplotlib.pyplot as plt

    saved = [row for row in results if row['status'] == 'saved']
    page_size = 6
    for start in range(0, len(saved), page_size):
        page = saved[start:start+page_size]
        cols = min(2, len(page))
        rows = (len(page)+cols-1)//cols
        fig, axes = plt.subplots(rows, cols, squeeze=False, sharex=True,
                                 figsize=(6.2*cols, 2.55*rows+0.6), layout='constrained')
        try:
            for ax, row in zip(axes.flat, page):
                path = night.output/row['products']['spectrum']
                with fits.open(path) as hdus:
                    table = hdus['SPECTRUM'].data
                    draw_spectrum(ax, table['WAVE'], table['NET_COUNTS'], table['WAVE_DQ'])
                    exposure = hdus[0].header.get('EXPTIME')
                label = path.name if exposure is None else f'{path.name}   |   {exposure:g} s'
                ax.set_title(label, fontsize=10, loc='left')
                ax.tick_params(labelbottom=True)
            for ax in list(axes.flat)[len(page):]:
                ax.remove()
            fig.suptitle(f'{night.day}   |   Calibrated spectra   {start+1}–{start+len(page)} / {len(saved)}')
            fig.supxlabel('Air wavelength (Å)')
            fig.supylabel('Net counts / native pixel')
        except Exception:
            plt.close(fig)
            raise
        yield fig

def save_spectrum_overview(night, results):
    import matplotlib.pyplot as plt

    paths = []
    for page, figure in enumerate(spectrum_pages(night, results), 1):
        try:
            name = Path('overview')/night.run_id/f'spectra_{page:02d}.png'
            paths.append(save_review_figure(night, figure, name))
        finally:
            plt.close(figure)
    return paths
