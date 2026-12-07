"""Reference spectra, native-band measurements, and Chebyshev response fits."""
from dataclasses import dataclass

import numpy as np
from astropy import constants as const, units as u
from astropy.io import fits
from numpy.polynomial import Chebyshev


DEFAULT_DEGREE = 6


@dataclass
class Reference:
    edges: np.ndarray
    density: np.ndarray
    good: np.ndarray

    def primitive(self, wave, density):
        """Integrate a piecewise-constant reference on its published sample bins."""
        cumulative = np.r_[0., np.cumsum(density*np.diff(self.edges))]
        idx = np.clip(np.searchsorted(self.edges, wave, side='right')-1, 0, len(density)-1)
        x = np.clip(wave, self.edges[0], self.edges[-1])
        return cumulative[idx]+density[idx]*(x-self.edges[idx])

    def integrate(self, lo, hi):
        density = np.where(self.good, self.density, 0.)
        total = self.primitive(hi, density)-self.primitive(lo, density)
        width = self.primitive(hi, self.good)-self.primitive(lo, self.good)
        return total, np.isclose(width, hi-lo, atol=1e-6, rtol=0)


def read_calspec(path):
    from specutils.utils.wcs_utils import vac_to_air

    with fits.open(path) as hdus:
        tables = [hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)
                  and {'WAVELENGTH', 'FLUX'} <= set(hdu.columns.names)]
        if 'SCI' in hdus:
            table = hdus['SCI'].data.copy()
        elif len(tables) == 1:
            # Older CALSPEC composites distribute a single unnamed binary table.
            table = tables[0].data.copy()
        else:
            raise ValueError('CALSPEC reference needs one identifiable WAVELENGTH/FLUX table')
    wave = np.asarray(table['WAVELENGTH'], dtype=float)
    mid = (wave[:-1]+wave[1:])/2
    vacuum_edges = np.r_[2*wave[0]-mid[0], mid, 2*wave[-1]-mid[-1]]
    # Conversion is needed only for samples whose lower edge is at least 4000 Å.
    start = np.searchsorted(vacuum_edges, 4000.)
    vacuum_edges = vacuum_edges[start:]
    edges = vac_to_air(vacuum_edges*u.AA).to_value(u.AA)
    density = table['FLUX'][start:]*np.diff(vacuum_edges)/np.diff(edges)
    good = np.isfinite(density) & (density > 0)
    if 'DATAQUAL' in table.names:
        good &= table['DATAQUAL'][start:] == 1
    return Reference(edges, density, good)


def read_eso(path):
    wave, flux, _, width = np.loadtxt(path, unpack=True)
    lower, upper = wave-width/2, wave+width/2
    if not np.allclose(upper[:-1], lower[1:], atol=1e-5, rtol=0):
        raise ValueError('Expected adjoining ESO reference bands')
    return Reference(np.r_[lower[0], upper], flux*1e-16, np.isfinite(flux)&(flux>0))


@dataclass
class BandReference:
    lower: np.ndarray
    widths: np.ndarray
    density: np.ndarray


def read_iraf_ab(path):
    wave, magnitude, width = np.loadtxt(path, unpack=True, ndmin=2)
    if (len(wave) < 2 or not np.isfinite([wave, magnitude, width]).all()
            or np.any(width <= 0) or np.any(wave <= width/2)
            or np.any(np.diff(wave) <= 0)):
        raise ValueError('Expected ordered IRAF bands with wavelength, AB magnitude, and width')
    # Use the IRAF standard task's default zero point and the published air bands.
    fnu = 3.68e-20*10**(-0.4*magnitude)
    density = fnu*const.c.to_value(u.AA/u.s)/wave**2
    return BandReference(wave-width/2, width, density)


@dataclass
class Band:
    start: int
    center: float
    coverage: float
    reference: np.ndarray
    observed: np.ndarray
    sample_wave: np.ndarray
    width: float = 100.

    def response(self):
        return self.observed.sum()/self.reference.sum()

    def recovery(self, model):
        return np.sum(self.observed/np.exp(model(self.sample_wave)))/self.reference.sum()


def measure_bands(exp, keep, reference):
    table = exp['table'][keep]
    lo, hi = table['WAVE_LO'], table['WAVE_HI']
    counts_per_s = table['NET_COUNTS']/exp['header']['EXPTIME']
    sample_wave = table['WAVE']
    bands = []
    if isinstance(reference, BandReference):
        windows = zip(reference.lower, reference.widths, reference.density)
    else:
        windows = ((start, 100., None) for start in range(4400, 9700, 100))
    for start, band_width, density in windows:
        if start < 4400 or start+band_width > 9700:
            continue
        overlap_lo, overlap_hi = np.maximum(lo,start), np.minimum(hi,start+band_width)
        selected = overlap_hi>overlap_lo
        idx = np.flatnonzero(selected)
        a, b = overlap_lo[idx], overlap_hi[idx]
        if density is None:
            flux, valid = reference.integrate(a, b)
        else:
            flux, valid = (b-a)*density, np.ones(len(a), dtype=bool)
        idx = idx[valid]
        width = (b-a)[valid]
        coverage = width.sum()
        if coverage < 0.8*band_width:
            continue
        counts = counts_per_s[idx]*width/(hi[idx]-lo[idx])
        flux = flux[valid]
        if flux.sum() <= 0 or counts.sum() <= 0:
            continue
        center = np.average(((a+b)/2)[valid], weights=width)
        bands.append(Band(start, center, coverage, flux, counts, sample_wave[idx], band_width))
    return bands


def fit_response(bands, degree=DEFAULT_DEGREE):
    return Chebyshev.fit([band.center for band in bands],
                         np.log([band.response() for band in bands]), deg=degree)


def validate_bands(bands, degree=DEFAULT_DEGREE):
    """Hold out fixed 200 Å wavelength blocks, evaluating interpolation only."""
    minimum_bands = degree+3
    if len(bands)<minimum_bands:
        raise ValueError(f'Need at least {minimum_bands} valid continuum bands for degree {degree}')
    fit = fit_response(bands, degree)
    held_out = {}
    for block in sorted({band.start//200 for band in bands}):
        test = [band for band in bands if band.start//200 == block]
        first, last = min(band.start for band in test), max(band.start+band.width for band in test)
        training = [band for band in bands if band.start+band.width <= first or band.start >= last]
        if len(training)<minimum_bands:
            continue
        trial = fit_response(training, degree)
        for band in test:
            if trial.domain[0]<=band.center<=trial.domain[1]:
                held_out[band.start] = band.recovery(trial)
    return fit, held_out


def metrics(ratios):
    delta = 100*(np.asarray(ratios)-1)
    return dict(n=len(delta), rms_pct=float(np.sqrt(np.mean(delta**2))),
                median_pct=float(np.median(delta)), max_abs_pct=float(np.max(abs(delta))))




def combine_bands(band_sets, exposure_times):
    """Average reference-normalized integrals on each common calibration band."""
    if len(band_sets) == 1:
        return band_sets[0]
    by_start = [{band.start: band for band in bands} for bands in band_sets]
    weights = np.asarray(exposure_times)/np.sum(exposure_times)
    common = set.intersection(*(set(bands) for bands in by_start))
    combined = []
    for start in sorted(common):
        bands = [group[start] for group in by_start]
        normalizations = [weight/band.reference.sum() for weight, band in zip(weights, bands)]
        combined.append(Band(
            start, np.average([band.center for band in bands], weights=weights),
            min(band.coverage for band in bands),
            np.concatenate([band.reference*factor for band, factor in zip(bands, normalizations)]),
            np.concatenate([band.observed*factor for band, factor in zip(bands, normalizations)]),
            np.concatenate([band.sample_wave for band in bands]), bands[0].width,
        ))
    return combined
