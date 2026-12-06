"""Measure arc lines on native pixels and evaluate a reviewable dispersion solution."""
import csv
from dataclasses import dataclass

import numpy as np
from numpy.polynomial import Legendre
from scipy.interpolate import PchipInterpolator
from scipy.signal import find_peaks


@dataclass
class WaveConfig:
    lamp_object: str = 'He+Ar'
    lamp_file: str | None = None
    line_list: str = 'configs/hear_lines.csv'
    grid_step_A: float | None = None
    degree: int = 6
    search_radius: float = 4.0
    min_snr: float = 5.0
    max_fit_rms_px: float = 0.5

    def validate(self):
        if not isinstance(self.degree, int) or not 1 <= self.degree <= 7:
            raise ValueError('degree must be an integer from 1 to 7')
        if self.grid_step_A is not None and (not np.isfinite(self.grid_step_A) or self.grid_step_A <= 0):
            raise ValueError('grid_step_A must be positive or null')
        limits = [self.search_radius, self.min_snr, self.max_fit_rms_px]
        if not np.all(np.isfinite(limits)) or min(limits) <= 0:
            raise ValueError('search_radius, min_snr and max_fit_rms_px must be positive')


def read_lines(path):
    with open(path, newline='', encoding='utf-8') as stream:
        rows = [dict(species=r['species'], pixel=float(r['pixel']),
                     wave_air=float(r['wave_air']), use=r['use'].strip()) for r in csv.DictReader(stream)]
    rows.sort(key=lambda r: r['pixel'])
    active = [r for r in rows if r['use'] != 'ignore']
    if any(r['use'] not in ('fit', 'check', 'ignore') for r in rows) or len(active) < 3:
        raise ValueError('Line list needs fit/check/ignore labels and at least three active lines')
    x, w = np.array([(r['pixel'], r['wave_air']) for r in active]).T
    dw = np.diff(w)
    if (not np.all(np.isfinite([x, w])) or min(w) <= 0 or min(x) < 0 or min(np.diff(x)) <= 0
            or not (np.all(dw > 0) or np.all(dw < 0))):
        raise ValueError('Line list must have unique, finite, monotonic coordinates')
    return rows


def measure_lines(arc, references, cfg):
    """Unique significant local maximum, with a three-sample parabolic centre."""
    cfg.validate()
    arc = np.asarray(arc, dtype=float)
    # Robust detector noise from adjacent differences. Emission lines occupy few pixels.
    diff = np.diff(arc)
    finite = diff[np.isfinite(diff)]
    if finite.size < 5:
        raise ValueError('Insufficient finite lamp samples')
    noise = max(np.finfo(float).eps, 1.4826*np.median(abs(finite-np.median(finite)))/np.sqrt(2))
    peaks, _ = find_peaks(arc, prominence=cfg.min_snr*noise, wlen=17, plateau_size=(1, 1))
    rows = []
    assigned = {}
    for ref in references:
        row = dict(ref, center=None, center_error_px=None, loo_residual_px=None, residual_A=None, residual_px=None, status='ignored')
        rows.append(row)
        if ref['use'] == 'ignore':
            continue
        nearby = peaks[abs(peaks-ref['pixel']) <= cfg.search_radius]
        if not nearby.size:
            row['status'] = 'no_peak'
            continue
        if nearby.size > 1:
            row['status'] = 'ambiguous_peaks'
            continue
        p = int(nearby[0])
        if p in assigned:
            assigned[p].update(status='shared_peak', center=None, center_error_px=None)
            row['status'] = 'shared_peak'
            continue
        left, top, right = arc[p-1:p+2]
        curvature = left-2*top+right
        offset = 0.5*(left-right)/curvature
        # Random error propagated through the vertex, for equal independent sample noise.
        gradient = np.array([0.5-offset, 2*offset, -0.5-offset])/curvature
        row.update(center=float(p+offset), center_error_px=float(noise*np.linalg.norm(gradient)),
                   status=ref['use'])
        assigned[p] = row
    return rows


def solve_lines(rows, nx, cfg):
    """Fit inverse air wavelength with a Legendre polynomial. All results are provisional."""
    fit = [r for r in rows if r['status'] == 'fit']
    if len(fit) < cfg.degree+3:
        raise ValueError(f'Only {len(fit)} fit lines for degree {cfg.degree} (need degree + 3)')
    x, w = np.array([(r['center'], r['wave_air']) for r in fit]).T
    if np.any(np.diff(x) <= 0):
        raise ValueError('Measured line ordering differs from the reference')
    poly = Legendre.fit(x, 1/w, cfg.degree)
    # Reject a pole or turning point anywhere within the measured interval.
    for roots in (poly.roots(), poly.deriv().roots()):
        if any(abs(z.imag) < 1e-8 and x[0] <= z.real <= x[-1] for z in roots):
            raise ValueError('Wavelength solution is singular or nonmonotonic')
    direction = np.sign(w[-1]-w[0])
    def wave(p):
        return 1/poly(p)
    def dispersion(p):
        return -poly.deriv()(p)/poly(p)**2
    if direction*dispersion(np.mean(x)) <= 0:
        raise ValueError('Incorrect dispersion direction')
    for r in rows:
        p = r['center']
        if p is not None and x[0] <= p <= x[-1]:
            r['residual_A'] = float(wave(p)-r['wave_air'])
            r['residual_px'] = float(r['residual_A']/abs(dispersion(p)))
    # An internal predictive check for fitted anchors. Endpoints would require extrapolation.
    for i in range(1, len(fit)-1):
        keep = np.arange(len(fit)) != i
        trial = Legendre.fit(x[keep], 1/w[keep], cfg.degree)
        inverse_wave = trial(x[i])
        if inverse_wave > 0:
            fit[i]['loo_residual_px'] = float((1/inverse_wave-w[i])/abs(dispersion(x[i])))
    rms = float(np.sqrt(np.mean([r['residual_px']**2 for r in fit])))
    if rms > cfg.max_fit_rms_px:
        raise ValueError(f'Fit RMS {rms:.3f} px exceeds {cfg.max_fit_rms_px} px')
    p = np.arange(nx, dtype=float)
    inside = (p-0.5 >= x[0]) & (p+0.5 <= x[-1])
    if not inside.any():
        raise ValueError('No complete native bins within the fitted interval')
    centers, lo, hi, slope, difference = [np.full(nx, np.nan) for _ in range(5)]
    q = p[inside]
    centers[inside] = wave(q)
    edges = np.sort([wave(q-0.5), wave(q+0.5)], axis=0)
    lo[inside], hi[inside] = edges
    slope[inside] = dispersion(q)
    alt = PchipInterpolator(x, w)
    difference[inside] = (alt(q)-wave(q))/abs(slope[inside])
    # Per-bin flags: outside support, model disagreement, no passing check in interval.
    flags = np.ones(nx, dtype=np.int16)
    flags[inside] = 0
    flags[inside & (abs(difference) > 0.5)] |= 2
    checks = [r for r in rows if r['status'] == 'check' and r['residual_px'] is not None]
    for a, b in zip(x[:-1], x[1:]):
        local = [abs(r['residual_px']) for r in checks if a < r['center'] < b]
        if not local or max(local) > 1 or np.median(local) > 0.5:
            flags[inside & (p >= a) & (p <= b)] |= 4
    report = dict(model='1 / Legendre(pixel)', domain=poly.domain.tolist(), coefficients=poly.coef.tolist(),
                  fit_rms_px=rms, fit_lines=len(fit), check_lines=len(checks),
                  max_check_residual_px=max((abs(r['residual_px']) for r in checks), default=None),
                  support_pixel=[float(x[0]), float(x[-1])], state='REVIEW_REQUIRED')
    return dict(WAVE=centers, WAVE_LO=lo, WAVE_HI=hi, DISPERSION=slope,
                MODEL_DIFF=difference, WAVE_DQ=flags), report


def wave_figure(arc, rows, arrays, title, *, report=None):
    """Plot the adopted solution and measured residuals beside the lamp diagnostics."""
    import matplotlib.pyplot as plt

    report = report or {}
    fit = [r for r in rows if r['status'] == 'fit']
    check = [r for r in rows if r['status'] == 'check']
    groups = [(fit, 'Fit lines', 'o', '#167590'), (check, 'Check lines', 's', '#b86110')]
    fig = plt.figure(figsize=(13, 9), constrained_layout=True)
    grid = fig.add_gridspec(1, 2, width_ratios=[1, 1])
    left = grid[0].subgridspec(3, 1, height_ratios=[1.3, 1, 1])
    right = grid[1].subgridspec(4, 1)
    solution = fig.add_subplot(left[0])
    angstrom = fig.add_subplot(left[1], sharex=solution)
    residual = fig.add_subplot(left[2], sharex=solution)
    lamp, zoom, slope, difference = [fig.add_subplot(cell) for cell in right]
    px = np.arange(len(arc))

    for panel, start in [(lamp, 0), (zoom, int(len(arc)*.65))]:
        panel.plot(px[start:], arc[start:], color='0.3', lw=.85)
        panel.set_yscale('symlog', linthresh=max(1., float(np.nanmedian(abs(arc)))))
        for r in rows:
            if start <= r['pixel'] < len(arc):
                panel.axvline(r['pixel'], lw=.6, color='0.78', zorder=0)
        for group, _, marker, color in groups:
            centers = [r['center'] for r in group if r['center'] >= start]
            if centers:
                panel.scatter(centers, arc[np.rint(centers).astype(int)], s=17, marker=marker, color=color)
        panel.set_xlim(start, len(arc)-1)
        panel.set_ylabel('Lamp counts')
    lamp.set_title('Comparison lamp')
    zoom.set_title('High-pixel end of the lamp')

    degree = report.get('config', {}).get('degree')
    model_label = 'Legendre fit to 1/λ' if degree is None else f'Degree {degree} Legendre fit to 1/λ'
    if arrays is not None:
        solution.plot(px, arrays['WAVE'], color='#252b35', lw=1.6, label=model_label)
        slope.plot(px, arrays['DISPERSION'], color='#167590')
        difference.plot(px, arrays['MODEL_DIFF'], color='#62498a')
        difference.axhspan(-.5, .5, color='#46a084', alpha=.13)
    else:
        solution.text(.03, .05, report.get('error', 'Wavelength solution unavailable'),
                      transform=solution.transAxes, fontsize=9, wrap=True, color='#933c2c')

    for group, label, marker, color in groups:
        if not group:
            continue
        solution.scatter([r['center'] for r in group], [r['wave_air'] for r in group],
                         marker=marker, s=27, facecolors='white', edgecolors=color, zorder=3, label=label)
        for panel, key in [(angstrom, 'residual_A'), (residual, 'residual_px')]:
            measured = [r for r in group if r.get(key) is not None]
            if measured:
                panel.scatter([r['center'] for r in measured], [r[key] for r in measured],
                              marker=marker, s=24, color=color, zorder=3, label=label)
    interior = [r for r in fit if r.get('loo_residual_px') is not None]
    if interior:
        residual.scatter([r['center'] for r in interior], [r['loo_residual_px'] for r in interior],
                         marker='x', s=27, color='#6b558e', label='Leave one fit line out')

    solution.set_title('Air wavelength solution')
    solution.set_ylabel('Air wavelength (Å)')
    if solution.get_legend_handles_labels()[0]:
        solution.legend(fontsize=9, frameon=False)
    stats = ''
    if arrays is not None:
        rms_a = np.sqrt(np.mean([r['residual_A']**2 for r in fit]))
        rms_px = np.sqrt(np.mean([r['residual_px']**2 for r in fit]))
        stats = f'   |   {len(fit)} fit lines   ·   RMS {rms_a:.2f} Å / {rms_px:.3f} px'
    angstrom.set_title('Line residuals'+stats)
    angstrom.set_ylabel('Fit − reference (Å)')
    residual.set_title('Line residuals and leave-one-out predictions')
    residual.set_ylabel('Residual (native px)')
    if residual.get_legend_handles_labels()[0]:
        residual.legend(fontsize=8, frameon=False)
    for panel in (angstrom, residual):
        panel.axhline(0, color='.4', lw=.9)
        panel.grid(axis='y', color='.9', lw=.7)
    solution.set_xlim(0, len(arc)-1)
    slope.set_title('Local dispersion')
    slope.set_ylabel('Å / pixel')
    difference.set_title('PCHIP minus adopted model')
    difference.set_ylabel('Native px')
    for panel in (residual, difference):
        panel.set_xlabel('Native dispersion pixel (0-based)')
    fig.suptitle(title, fontsize=14)
    return fig
