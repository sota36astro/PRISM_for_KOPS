"""Quality selection of repeat standards and combination of calibrated spectra."""
from itertools import combinations

from astropy.io import fits
import numpy as np

from .wave_grid import rebin_density


def select_standard_members(band_sets, ratio_limit):
    """Find a unique, mutually consistent majority of the repeated exposures."""
    compatible = [{i} for i in range(len(band_sets))]
    pair_checks = []
    responses = [{band.start: band.response() for band in bands} for bands in band_sets]
    for i, j in combinations(range(len(responses)), 2):
        common = sorted(responses[i].keys() & responses[j].keys())
        ratio = None
        if len(common) >= 8:
            ratio = float(np.exp(np.median([np.log(responses[i][k]/responses[j][k]) for k in common])))
        passed = ratio is not None and 1/ratio_limit <= ratio <= ratio_limit
        if passed:
            compatible[i].add(j)
            compatible[j].add(i)
        pair_checks.append(dict(first=i, second=j, n_common=len(common), ratio=ratio, passed=passed))
    groups = {tuple(sorted(group)) for group in compatible
              if len(group) > len(compatible)/2 and all(group <= compatible[i] for i in group)}
    if len(groups) != 1:
        error = ValueError('Repeat standards lack a unique consistent majority; select a specific exposure')
        for row in pair_checks:
            error.add_note(str(row))
        raise error
    return next(iter(groups)), pair_checks


def coadd_data(tables, times, domain, *, reject_flags=0):
    """Use a native grid of one exposure and one flux-conserving resampling."""
    widths = [np.nanmedian(t['WAVE_HI']-t['WAVE_LO']) for t in tables]
    grid_index = int(np.nanargmax(widths))
    grid = tables[grid_index]
    lo, hi = grid['WAVE_LO'], grid['WAVE_HI']
    bins = np.flatnonzero(np.isfinite(lo) & (hi > lo) & (lo >= domain[0]) & (hi <= domain[1]))
    bins = bins[np.argsort(lo[bins])]
    lo, hi = lo[bins], hi[bins]
    rebinned = [rebin_density(table, lo, hi, np.isfinite(table['FLUX'])
                              & ((table['FLUX_DQ'] & reject_flags) == 0)) for table in tables]
    flux, var, flags = [np.stack(values) for values in zip(*rebinned)]
    valid = np.isfinite(flux)
    count = valid.sum(axis=0)
    times = np.asarray(times)
    effective = times @ valid
    denom = np.where(effective > 0, effective, np.nan)
    average = (times @ np.where(valid, flux, 0.))/denom
    variance = (times**2 @ np.where(valid, var, 0.))/denom**2
    dq, wave_dq = np.bitwise_or.reduce(np.where(valid[:, None, :], flags, 0), axis=0)
    diagnostics = []
    for table, mask in zip(tables, valid):
        _, idx, ref_idx = np.intersect1d(table['PIXEL'], grid['PIXEL'], return_indices=True)
        delta = table['WAVE'][idx]-grid['WAVE'][ref_idx]
        finite_delta = np.abs(delta[np.isfinite(delta)])
        diagnostics.append(dict(n_bins=int(mask.sum()), scale=1.0,
                                max_native_wave_delta_A=float(finite_delta.max()) if finite_delta.size else None))
    if np.count_nonzero(count >= 2) == 0:
        raise ValueError('No wavelength bin has two usable exposures')
    return dict(WAVE=(lo+hi)/2, WAVE_LO=lo, WAVE_HI=hi, FLUX=average, FLUX_VAR=variance,
                FLUX_DQ=dq, WAVE_DQ=wave_dq, NEXP=count, EXPTIME=effective), grid_index, diagnostics


def write_coadd(path, paths, run_id, domain):
    from .flux_workflow import FLUX_UNIT, FluxDQ

    headers = [fits.getheader(p) for p in paths]
    tables = [fits.getdata(p, 'SPECTRUM') for p in paths]
    times = [float(h['EXPTIME']) for h in headers]
    values, grid_index, diagnostics = coadd_data(tables, times, domain, reject_flags=int(FluxDQ.SPIKE))
    values['FLUX_DQ'][values['NEXP'] == 0] |= int(FluxDQ.INPUT_BAD)
    values['FLUX_DQ'][~np.isfinite(values['FLUX_VAR'])] |= int(FluxDQ.VAR_UNKNOWN)
    units = dict(WAVE='Angstrom', WAVE_LO='Angstrom', WAVE_HI='Angstrom',
                 FLUX=FLUX_UNIT, FLUX_VAR='erg2 s-2 cm-4 Angstrom-2', EXPTIME='s')
    spectrum = fits.BinTableHDU.from_columns([
        fits.Column(name=key, array=value, format='D' if key in units else 'J', unit=units.get(key))
        for key, value in values.items()
    ], name='SPECTRUM')
    spectrum.header['FLUXCOL'] = 'FLUX'
    spectrum.header['COVNOTE'] = 'Marginal variance only; resampling correlates neighboring bins'
    grid = headers[grid_index]
    primary = fits.PrimaryHDU()
    header = primary.header
    for key in ('OBJECT', 'WAVEMED', 'FLUXQA', 'FLUXDEG', 'FLUXSTD', 'NSTDFIT', 'EXTCORR', 'TELCORR'):
        header[key] = grid[key]
    header['SPREDUCE'] = 'FLUXCOAD'
    header['FLUXRUN'] = run_id
    header['NCOMBINE'] = len(paths)
    header['EXPTIME'] = (sum(times), 'Sum of exposure times [s]; see per-bin EXPTIME')
    header['COADDGRD'] = paths[grid_index].name
    header.add_history('Flux densities averaged with exposure time weights, no relative scaling.')
    header.add_history('FLUX_VAR does not include shared calibration and detector systematics.')
    diag = fits.BinTableHDU.from_columns([
        fits.Column(name='FILENAME', array=[p.name for p in paths], format=f'{max(len(p.name) for p in paths)}A'),
        fits.Column(name='EXPTIME', array=times, format='D', unit='s'),
        fits.Column(name='N_BINS', array=[d['n_bins'] for d in diagnostics], format='J'),
    ], name='INPUTS')
    with fits.open(paths[grid_index]) as hdus:
        dq_def = hdus['FLUXDQDEF'].copy()
    fits.HDUList([primary, spectrum, diag, dq_def]).writeto(path, checksum=True)
    return paths[grid_index].name, diagnostics
