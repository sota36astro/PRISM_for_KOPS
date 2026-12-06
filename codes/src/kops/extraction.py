"""Trace and fractional boxcar extraction on the original detector grid.

Coordinates are zero-based pixel centres. Counts are integrated over the valid
part of the aperture, without scaling missing pixels to a full aperture.
No wavelength resampling, dark subtraction or exposure-time scaling occurs here.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import IntFlag
import warnings

import numpy as np


class DQ(IntFlag):
    APERTURE_INCOMPLETE = 1
    LOW_COVERAGE = 2
    BACKGROUND_FAILED = 4
    VAR_UNKNOWN = 8
    QUALITY_UNKNOWN = 16
    TRACE_EXTRAPOLATED = 32
    BACKGROUND_CLIPPED = 64
    DARK_ADVISORY = 128


@dataclass
class Frame:
    """An image oriented as [spatial, dispersion], with separate quality bits."""
    data: np.ndarray
    mask: np.ndarray | None = None
    variance: np.ndarray | None = None
    dark_dq: np.ndarray | None = None
    nvalid: np.ndarray | None = None
    metadata: dict = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    quality_known: bool = True

    def __post_init__(self):
        self.data = np.array(self.data, dtype=float, copy=True)
        if self.data.ndim != 2 or min(self.data.shape) < 1:
            raise ValueError("A non-empty 2D image is required")
        base = ~np.isfinite(self.data)
        if self.mask is not None:
            if np.shape(self.mask) != self.data.shape:
                raise ValueError("Mask shape differs from the image")
            base |= np.asarray(self.mask, dtype=bool)
        self.mask = base
        if self.variance is not None:
            self.variance = np.array(self.variance, dtype=float, copy=True)
            if self.variance.shape != self.data.shape:
                raise ValueError("Variance shape differs from the image")
            self.mask |= ~np.isfinite(self.variance) | (self.variance <= 0)
        if self.dark_dq is None:
            self.dark_dq = np.zeros(self.data.shape, dtype=np.uint32)
        else:
            if np.shape(self.dark_dq) != self.data.shape:
                raise ValueError("Dark quality shape differs from the image")
            self.dark_dq = np.array(self.dark_dq, dtype=np.uint32, copy=True)
            self.mask |= (self.dark_dq & (2 | 4 | 8)) != 0
        if self.nvalid is not None:
            if np.shape(self.nvalid) != self.data.shape:
                raise ValueError("NVALID shape differs from the image")
            self.nvalid = np.array(self.nvalid, copy=True)
            self.mask |= self.nvalid <= 0


@dataclass
class TraceConfig:
    mode: str = "auto"
    initial_center: float | None = None
    search_radius: int = 12
    bin_width: int = 32
    degree: int = 2
    x_range: tuple[int, int] | None = None  # half-open [first, stop)
    min_snr: float = 5.0
    min_bins: int = 5
    max_rms: float = 0.5
    clip_sigma: float | None = 5.0  # Trace-only outlier mask along each bin.

    def validate(self, shape):
        ny, nx = shape
        if self.mode not in ("auto", "fixed"):
            raise ValueError("Trace mode must be auto or fixed; use trace_from for a saved trace")
        if self.initial_center is not None and not 0 <= self.initial_center < ny:
            raise ValueError("initial_center is outside the image (zero-based y)")
        if self.mode == "fixed" and self.initial_center is None:
            raise ValueError("A fixed trace requires initial_center")
        if self.search_radius < 5 or self.bin_width < 4 or not 0 <= self.degree <= 5:
            raise ValueError("Require search_radius>=5, bin_width>=4 and 0<=degree<=5")
        if self.min_snr <= 0 or self.min_bins < self.degree + 2 or self.max_rms <= 0:
            raise ValueError("Invalid trace S/N, minimum-bin count or RMS limit")
        if self.clip_sigma is not None and (not np.isfinite(self.clip_sigma) or self.clip_sigma <= 0):
            raise ValueError('trace.clip_sigma must be positive or null')
        if self.x_range is not None:
            a, b = self.x_range
            if not (isinstance(a, int) and isinstance(b, int) and 0 <= a < b <= nx):
                raise ValueError("trace.x_range must be integer [start, stop) within the image")


@dataclass
class ExtractionConfig:
    aperture_width: float = 10.0
    background_subtract: bool = True
    background_intervals: tuple[tuple[float, float], ...] = ((-25., -10.), (10., 25.))
    background_degree: int = 1
    background_sigma: float | None = 4.0
    background_iterations: int = 4
    min_background_pixels: int = 8
    min_coverage: float = 0.8

    def validate(self):
        if not np.isfinite(self.aperture_width) or self.aperture_width <= 0:
            raise ValueError("aperture_width must be positive and finite")
        if not 0 < self.min_coverage <= 1 or self.background_degree not in (0, 1):
            raise ValueError("Require 0<min_coverage<=1 and background_degree=0 or 1")
        if self.min_background_pixels < self.background_degree + 2:
            raise ValueError("Too few minimum background pixels")
        if self.background_sigma is not None and self.background_sigma <= 0:
            raise ValueError("background_sigma must be positive or null")
        if self.background_iterations < 0:
            raise ValueError("background_iterations must be nonnegative")
        if self.background_subtract:
            if not self.background_intervals:
                raise ValueError("Background subtraction requires intervals")
            previous = -np.inf
            for a, b in sorted(self.background_intervals):
                if not np.isfinite([a, b]).all() or a >= b or a < previous:
                    raise ValueError("Background intervals must be finite, ordered, non-overlapping")
                if max(a, -self.aperture_width/2) < min(b, self.aperture_width/2):
                    raise ValueError("Background intervals overlap the extraction aperture")
                previous = b


@dataclass
class Trace:
    centers: np.ndarray
    shape: tuple[int, int]
    method: str
    valid_range: tuple[int, int]
    coefficients: list[float] = field(default_factory=list)
    sample_x: list[float] = field(default_factory=list)
    sample_y: list[float] = field(default_factory=list)
    sample_used: list[bool] = field(default_factory=list)
    rms: float | None = None
    source: str | None = None
    metadata: dict = field(default_factory=dict)

    def to_dict(self):
        value = asdict(self)
        value['centers'] = self.centers.tolist()
        value['coordinate_convention'] = 'zero_based_pixel_centers'
        value['schema_version'] = 1
        return value

    @classmethod
    def from_dict(cls, value, expected_shape):
        value = dict(value)
        if value.pop('schema_version', None) != 1 or value.pop('coordinate_convention', '') != 'zero_based_pixel_centers':
            raise ValueError("Unsupported saved trace schema or coordinate convention")
        trace = cls(**value)
        trace.shape = tuple(trace.shape)
        trace.valid_range = tuple(trace.valid_range)
        trace.centers = np.asarray(trace.centers, dtype=float)
        trace.validate(expected_shape)
        return trace

    def validate(self, expected_shape):
        if tuple(self.shape) != tuple(expected_shape) or self.centers.shape != (expected_shape[1],):
            raise ValueError("Saved trace shape differs from the input image")
        if not np.isfinite(self.centers).all():
            raise ValueError("Trace contains non-finite centres")
        if np.any((self.centers < 0) | (self.centers >= expected_shape[0])):
            raise ValueError("Trace leaves the image; restrict the range or revise the trace")
        a, b = self.valid_range
        if not 0 <= a < b <= expected_shape[1]:
            raise ValueError("Invalid trace support range")


@dataclass
class Spectrum:
    pixel: np.ndarray
    raw_counts: np.ndarray
    sky_counts: np.ndarray
    net_counts: np.ndarray
    variance: np.ndarray
    sky_variance: np.ndarray
    dq: np.ndarray
    dark_dq: np.ndarray
    coverage: np.ndarray
    n_background: np.ndarray
    background_level: np.ndarray
    background_slope: np.ndarray
    trace: Trace
    config: ExtractionConfig
    metadata: dict
    qa: dict


def pixel_weights(ny, lower, upper):
    """Intersection lengths between [lower, upper] and native pixel intervals."""
    y = np.arange(ny, dtype=float)
    return np.maximum(0., np.minimum(y+.5, upper) - np.maximum(y-.5, lower))


def _median(array, axis):
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='All-NaN slice encountered', category=RuntimeWarning)
        return np.nanmedian(array, axis=axis)


def _profile_significance(profile, seed, radius):
    """A detection gate only; all trace centres/models are fitted by FitTrace."""
    y = np.arange(len(profile), dtype=float)
    finite = np.isfinite(profile)
    edge = finite & (abs(y-seed) > radius*.6)
    if finite.sum() < 10 or edge.sum() < 4:
        return 0.
    line = np.polyfit(y[edge]-seed, profile[edge], 1)
    residual = profile-np.polyval(line, y-seed)
    noise = 1.4826*np.median(abs(residual[edge]-np.median(residual[edge])))
    noise = max(noise, 1e-8*max(1., np.max(abs(profile[finite]))))
    return max(0., float(np.max(residual[finite])/noise))


@dataclass
class TraceAttempt:
    """Measurements reached during one fit, including rejected fits (native pixels)."""
    x_range: tuple | None = None
    profile: np.ndarray | None = None
    seed: float | None = None
    window: tuple | None = None
    profile_snr: float | None = None
    bin_x: np.ndarray | None = None
    bin_snr: list = field(default_factory=list)
    peak_x: np.ndarray | None = None
    peak_y: np.ndarray | None = None
    model_y: np.ndarray | None = None
    rms: float | None = None


def fit_trace(frame: Frame, config: TraceConfig | None = None, *, attempt: TraceAttempt | None = None) -> Trace:
    """Adapt specreduce.FitTrace to native coordinates and KOPS quality checks.

    Gaussian bin centres and the final Legendre curve are both fitted upstream.
    Clipping affects the trace-finding copy only, never extraction pixels.
    """
    from importlib.metadata import version
    from astropy import units as u
    from astropy.modeling.models import Legendre1D
    from astropy.nddata import NDData
    from astropy.stats import sigma_clip
    from specreduce.tracing import FitTrace

    cfg = config or TraceConfig()
    cfg.validate(frame.data.shape)
    ny, nx = frame.data.shape
    first, stop = cfg.x_range or (0, nx)
    if cfg.mode == 'fixed':
        return Trace(np.full(nx, cfg.initial_center), (ny, nx), 'fixed', (0, nx))
    masked = np.where(frame.mask, np.nan, frame.data)
    profile = _median(masked[:, first:stop], axis=1)
    attempt = attempt if attempt is not None else TraceAttempt()
    attempt.x_range, attempt.profile = (first, stop), profile
    seed = cfg.initial_center
    if seed is None:
        if not np.isfinite(profile).any():
            raise ValueError('No valid pixels for trace detection')
        from scipy.ndimage import median_filter
        filled = np.where(np.isfinite(profile), profile, np.nanmedian(profile))
        feature = filled-median_filter(filled, size=2*cfg.search_radius+1, mode='nearest')
        feature[~np.isfinite(profile)] = -np.inf
        seed = float(np.argmax(feature))

    # Crop the trace-finding view so upstream initialisation sees only the
    # requested object/window and x-range. All output coordinates remain native.
    y0 = max(0, int(np.ceil(seed-cfg.search_radius)))
    y1 = min(ny, int(np.floor(seed+cfg.search_radius))+1)
    attempt.seed, attempt.window = seed, (y0, y1)
    local_seed = seed-y0
    if min(local_seed, y1-1-seed) < 4:
        raise ValueError('Trace is too close to the image edge; inspect the window or use a fixed trace')
    attempt.profile_snr = _profile_significance(profile[y0:y1], local_seed, cfg.search_radius)
    if attempt.profile_snr < cfg.min_snr:
        raise ValueError('No significant trace; provide a centre/search range or a saved trace')
    width = stop-first
    bins = int(np.ceil(width/cfg.bin_width))
    if bins < max(4, cfg.min_bins):
        raise ValueError('Too few trace bins; reduce bin_width or expand x_range')
    edges = np.linspace(0, width, bins+1, dtype=int)
    image = np.array(frame.data[y0:y1, first:stop], copy=True)
    mask = np.array(frame.mask[y0:y1, first:stop], copy=True)
    initial_mask = mask.copy()
    attempt.bin_x = first + (edges[:-1]+edges[1:]-1)/2
    for a, b in zip(edges[:-1], edges[1:]):
        if cfg.clip_sigma is not None:
            clipped = sigma_clip(np.ma.array(image[:, a:b], mask=mask[:, a:b]),
                axis=1, sigma=cfg.clip_sigma, maxiters=3, cenfunc='median', stdfunc='mad_std')
            mask[:, a:b] |= np.ma.getmaskarray(clipped)
        mean = np.ma.array(image[:, a:b], mask=mask[:, a:b]).mean(axis=1).filled(np.nan)
        attempt.bin_snr.append(_profile_significance(mean, local_seed, cfg.search_radius))
    significant = np.asarray(attempt.bin_snr) >= cfg.min_snr
    if significant.sum() < cfg.min_bins:
        raise ValueError(f'Only {significant.sum()} significant trace bins; need {cfg.min_bins}')
    clipped_count = int(np.count_nonzero(mask & ~initial_mask))
    for a, b, keep in zip(edges[:-1], edges[1:], significant):
        if not keep:
            mask[:, a:b] = True
    # NDData needs an explicit unit in specreduce 1.9. A dimensionless view
    # avoids assuming detector gain/ADU; the science frame and VAR are untouched.
    with warnings.catch_warnings(record=True) as upstream_warnings:
        warnings.simplefilter('always')
        try:
            fitted = FitTrace(NDData(image, mask=mask, unit=u.dimensionless_unscaled),
                bins=bins, guess=local_seed, peak_method='gaussian', mask_treatment='apply',
                trace_model=Legendre1D(cfg.degree, domain=(0, width-1)))
        except (ValueError, TypeError, RuntimeError) as exc:
            raise ValueError(f'specreduce.FitTrace failed: {exc}') from exc
    # FitTrace exposes bin peaks through a private diagnostic attribute in 1.9.
    # Keep its compatibility boundary here; never silently rerun an own fitter.
    if not hasattr(fitted, '_bin_peaks') or not hasattr(fitted, 'trace_model_fit'):
        raise ValueError('specreduce.FitTrace returned no diagnostic peaks/model; inspect the trace')
    xs, ys = map(np.asarray, fitted._bin_peaks)
    attempt.peak_x, attempt.peak_y = xs+first, ys+y0
    good = np.isfinite(ys)
    if good.sum() < cfg.min_bins or np.any((ys[good] < 0) | (ys[good] > y1-y0-1)):
        raise ValueError('specreduce.FitTrace returned insufficient or out-of-window centres')
    residual = ys[good]-fitted.trace_model_fit(xs[good])
    rms = float(np.sqrt(np.mean(residual**2)))
    attempt.rms = rms
    attempt.model_y = np.asarray(fitted.trace_model_fit(np.arange(width)), dtype=float)+y0
    if not np.isfinite(rms) or rms > cfg.max_rms:
        raise ValueError(f'Trace RMS {rms:.3f} pixel exceeds {cfg.max_rms}; inspect the image')
    centres = np.asarray(fitted.trace_model_fit(np.arange(nx)-first), dtype=float)+y0
    support = (first+int(edges[np.flatnonzero(good)[0]]),
               first+int(edges[np.flatnonzero(good)[-1]+1]))
    coefficients = fitted.trace_model_fit.parameters.tolist()
    coefficients[0] += y0
    notes = list(dict.fromkeys(str(w.message) for w in upstream_warnings))
    if not significant.all():
        notes.append(f'{int((~significant).sum())} low-significance bins excluded before FitTrace')
    metadata = dict(engine='specreduce.tracing.FitTrace', version=version('specreduce'),
        peak_method='gaussian', model='Legendre1D', degree=cfg.degree,
        polynomial_domain=[first, stop-1], polynomial_window=[-1, 1],
        bins=bins, bin_edges=(edges+first).tolist(),
        spatial_window=[y0, y1], clip_sigma=cfg.clip_sigma,
        trace_only_clipped_pixels=clipped_count, rejected_bins=int((~good).sum()),
        diagnostic_peaks_attribute='_bin_peaks', warnings=notes)
    trace = Trace(centres, (ny, nx), 'specreduce.FitTrace', support,
        coefficients, (xs[good]+first).tolist(), (ys[good]+y0).tolist(),
        [True]*int(good.sum()), rms, metadata=metadata)
    trace.validate(frame.data.shape)
    return trace


def _background(y, counts, fractions, variance, cfg):
    """Fit a background and propagate the covariance of its parameters."""
    design = np.polynomial.polynomial.polyvander(y, cfg.background_degree)
    keep = np.ones(len(y), dtype=bool)
    for iteration in range(cfg.background_iterations+1):
        if keep.sum() < cfg.min_background_pixels:
            return None
        xx, zz = design[keep], counts[keep]
        weight = fractions[keep] if variance is None else fractions[keep]/variance[keep]
        normal = xx.T @ (weight[:, None]*xx)
        if np.linalg.matrix_rank(normal) < len(normal):
            return None
        inverse = np.linalg.inv(normal)
        coef = inverse @ (xx.T @ (weight*zz))
        residual = counts-design@coef
        if iteration == cfg.background_iterations or cfg.background_sigma is None:
            break
        loc = np.median(residual[keep])
        scatter = 1.4826*np.median(abs(residual[keep]-loc))
        numerical_floor = np.finfo(float).eps*max(1., np.max(abs(counts)))*100
        if variance is None:
            threshold = cfg.background_sigma*max(scatter, numerical_floor)
        else:
            threshold = cfg.background_sigma*np.maximum(np.sqrt(variance), max(scatter, numerical_floor))
        new = keep & (abs(residual-loc) <= threshold)
        if np.array_equal(new, keep):
            break
        keep = new
    if variance is None:
        sigma2 = float(np.sum(weight*residual[keep]**2) / (keep.sum()-len(coef)))
        covariance = inverse*sigma2
    else:
        # Fractional background selection is a fit weight, not an extra sample.
        covariance = inverse @ (xx.T @ ((weight**2*variance[keep])[:, None]*xx)) @ inverse
    return coef, covariance, int(keep.sum()), bool((~keep).any())


def extract_spectrum(frame: Frame, trace: Trace, config: ExtractionConfig | None = None) -> Spectrum:
    """Subtract a fitted spatial background and extract native integrated counts.

    An absent input variance produces NaN VAR (never zero). SKY_VAR can still
    contain an empirical background-fit estimate; it is not a total noise model.
    """
    cfg = config or ExtractionConfig()
    cfg.validate()
    trace.validate(frame.data.shape)
    ny, nx = frame.data.shape
    pixel = np.arange(nx)
    raw, sky, net, var, sky_var = [np.full(nx, np.nan) for _ in range(5)]
    level, slope = np.full(nx, np.nan), np.full(nx, np.nan)
    dq = np.zeros(nx, dtype=np.uint32)
    dark_bits = np.zeros(nx, dtype=np.uint32)
    coverage, nbg = np.zeros(nx), np.zeros(nx, dtype=np.int32)
    if frame.variance is None:
        dq[:] |= int(DQ.VAR_UNKNOWN)
    if not frame.quality_known:
        dq[:] |= int(DQ.QUALITY_UNKNOWN)
    a, b = trace.valid_range
    dq[(pixel < a) | (pixel >= b)] |= int(DQ.TRACE_EXTRAPOLATED)
    y = np.arange(ny, dtype=float)
    for x, center in enumerate(trace.centers):
        aperture = pixel_weights(ny, center-cfg.aperture_width/2, center+cfg.aperture_width/2)
        valid = (aperture > 0) & ~frame.mask[:, x]
        aperture_valid = np.where(valid, aperture, 0.)
        width = aperture_valid.sum()
        coverage[x] = min(1., width/cfg.aperture_width)
        if coverage[x] < 1-1e-10:
            dq[x] |= int(DQ.APERTURE_INCOMPLETE)
        dark_bits[x] = np.bitwise_or.reduce(frame.dark_dq[aperture > 0, x], initial=0)
        if dark_bits[x] & (1 | 16 | 32):
            dq[x] |= int(DQ.DARK_ADVISORY)
        if coverage[x] < cfg.min_coverage:
            dq[x] |= int(DQ.LOW_COVERAGE)
        if width == 0:
            continue
        raw[x] = np.sum(aperture[valid]*frame.data[valid, x])
        if cfg.background_subtract:
            bg_weights = np.zeros(ny)
            for lo, hi in cfg.background_intervals:
                bg_weights += pixel_weights(ny, center+lo, center+hi)
            bg_weights = np.minimum(bg_weights, 1.)
            select = (bg_weights > 0) & ~frame.mask[:, x]
            # A native pixel cannot be both an aperture sample and independent sky.
            select &= aperture == 0
            fit = _background(y[select]-center, frame.data[select, x], bg_weights[select],
                None if frame.variance is None else frame.variance[select, x], cfg)
            if fit is None:
                dq[x] |= int(DQ.BACKGROUND_FAILED)
                continue
            coef, covariance, nbg[x], clipped = fit
            if clipped:
                dq[x] |= int(DQ.BACKGROUND_CLIPPED)
            level[x], slope[x] = coef[0], coef[1] if len(coef)>1 else 0.
            ap_design = np.polynomial.polynomial.polyvander(y[valid]-center, cfg.background_degree)
            integrated_design = aperture[valid] @ ap_design
            sky[x] = integrated_design @ coef
            sky_var[x] = max(0., float(integrated_design @ covariance @ integrated_design))
        else:
            sky[x], sky_var[x], level[x], slope[x] = 0., 0., 0., 0.
        if coverage[x] >= cfg.min_coverage:
            net[x] = raw[x]-sky[x]
            if frame.variance is not None:
                var[x] = np.sum(aperture[valid]**2*frame.variance[valid, x])+sky_var[x]
    notes = list(frame.warnings)+list(trace.metadata.get('warnings', []))
    if frame.variance is None:
        notes.append('Input variance absent: VAR is unknown; SKY_VAR alone is not total variance')
    if np.any(dq & int(DQ.APERTURE_INCOMPLETE)):
        notes.append('Incomplete apertures are not scaled to replace missing source light')
    if np.any(dq & int(DQ.TRACE_EXTRAPOLATED)):
        notes.append('Some columns lie outside the measured trace support')
    if np.any(dq & int(DQ.BACKGROUND_FAILED)):
        notes.append('Some columns have insufficient independent background samples')
    if not np.isfinite(net).any():
        notes.append('No usable extracted columns')
    finite = np.isfinite(net)
    qa = dict(state='REVIEW_REQUIRED' if notes else 'DRAFT', warnings=notes,
        coordinate_convention='zero_based_pixel_centers',
        signal_definition='integrated_counts_over_valid_aperture_no_exposure_scaling',
        variance_source='provided_image' if frame.variance is not None else 'unknown',
        sky_variance_source=('provided_image' if frame.variance is not None else 'empirical_fit_residuals')
                            if cfg.background_subtract else 'background_disabled',
        trace_method=trace.method, trace_rms_pixel=trace.rms, trace_metadata=trace.metadata,
        usable_columns=int(finite.sum()), total_columns=nx,
        median_coverage=float(np.median(coverage)),
        median_net_counts=float(np.median(net[finite])) if finite.any() else None,
        median_sky_counts=float(np.nanmedian(sky)) if np.isfinite(sky).any() else None,
        flag_counts={flag.name: int(np.count_nonzero(dq & int(flag))) for flag in DQ})
    return Spectrum(pixel, raw, sky, net, var, sky_var, dq, dark_bits, coverage, nbg,
                    level, slope, trace, cfg, dict(frame.metadata), qa)
