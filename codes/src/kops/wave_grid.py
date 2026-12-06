"""Optional integrated-count spectrum on full equidistant air-wavelength bins."""
import numpy as np
from astropy.io import fits


def wavelength_grid(table, step):
    native = table.data
    use = np.flatnonzero(np.isfinite(native['WAVE_LO']) & np.isfinite(native['WAVE_HI']))
    if not use.size or not np.isfinite(step) or step <= 0:
        raise ValueError('A finite calibrated interval and positive grid spacing are required')
    order = use[np.argsort(native['WAVE_LO'][use])]
    left, right = native['WAVE_LO'][order], native['WAVE_HI'][order]
    first = int(np.ceil(left[0]/step))
    end = int(np.floor(right[-1]/step))
    if end <= first or end-first > 1000000:
        raise ValueError('Choose a grid spacing producing 1 to 1000000 complete wavelength bins')
    lo = np.arange(first, end)*step
    hi = np.arange(first+1, end+1)*step
    values = {k: np.empty(len(lo)) for k in ('RAW_COUNTS','SKY_COUNTS','NET_COUNTS','VAR','SKY_VAR','COVERAGE')}
    flags = {k: np.empty(len(lo), dtype=np.int64) for k in ('DQ','DARK_DQ','WAVE_DQ')}
    for i, (a, b) in enumerate(zip(lo, hi)):
        sl = slice(right.searchsorted(a, 'right'), left.searchsorted(b, 'left'))
        indices = order[sl]
        overlap = np.minimum(right[sl], b)-np.maximum(left[sl], a)
        if not indices.size or not np.isclose(overlap.sum(), b-a):
            raise ValueError('Wavelength grid intersects a gap or overlap in the native bins')
        fractions = overlap/(right[sl]-left[sl])
        for k, dst in values.items():
            weights = fractions
            if k in ('VAR','SKY_VAR'):
                weights = fractions**2
            elif k == 'COVERAGE':
                weights = overlap/(b-a)
            dst[i] = weights @ native[k][indices]
        for k, dst in flags.items():
            dst[i] = np.bitwise_or.reduce(native[k][indices])
    cols = [fits.Column(name=k, array=v, format='D', unit='Angstrom') for k,v in
            [('WAVE',(lo+hi)/2), ('WAVE_LO',lo), ('WAVE_HI',hi)]]
    for name, value in values.items():
        cols.append(fits.Column(name=name, array=value, format='D', unit=table.columns[name].unit))
    for name, value in flags.items():
        cols.append(fits.Column(name=name, array=value, format='K'))
    hdu = fits.BinTableHDU.from_columns(cols, name='WAVE_GRID')
    hdu.header['WAVESTEP'] = (step, 'Air wavelength bin width [Angstrom]')
    hdu.header['COUNTTYP'] = 'INTEGRATED'
    hdu.header['SIGNAL'] = 'NET_COUNTS'
    hdu.header['COVNOTE'] = 'Marginal variance only; neighboring output bins may be correlated'
    return hdu


def rebin_density(table, lo, hi, usable):
    """Average a density over full output bins and propagate marginal variance."""
    left = table['WAVE_LO']
    right = table['WAVE_HI']
    order = np.flatnonzero(usable & np.isfinite(left) & np.isfinite(right) & (right > left))
    order = order[np.argsort(left[order])]
    left, right = left[order], right[order]
    if np.any(left[1:] < right[:-1]-1e-7):
        raise ValueError('Native wavelength bins overlap')
    flux = np.full(len(lo), np.nan)
    variance = np.full(len(lo), np.nan)
    flags = np.zeros((2, len(lo)), dtype=np.int16)
    starts = right.searchsorted(lo, 'right')
    stops = left.searchsorted(hi, 'left')
    for i, (a, b, start, stop) in enumerate(zip(lo, hi, starts, stops)):
        sl = slice(start, stop)
        overlap = np.minimum(right[sl], b)-np.maximum(left[sl], a)
        if not np.isclose(overlap.sum(), b-a, rtol=0, atol=1e-7):
            continue
        weights = overlap/(b-a)
        native = table[order[sl]]
        flux[i] = weights @ native['FLUX']
        variance[i] = weights**2 @ native['FLUX_VAR']
        flags[:, i] = [np.bitwise_or.reduce(native[k]) for k in ('FLUX_DQ', 'WAVE_DQ')]
    return flux, variance, flags
