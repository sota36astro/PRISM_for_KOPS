"""Stage 01: inventory, slit-free quality checks, dark combination and subtraction.

The pixel-QC and grouping rules are ported from spectra_dark.py / its quality
module. NumPy replaces IRAF's sum/count and arithmetic; raw files stay unchanged.
"""
from __future__ import annotations

from collections import Counter
from copy import deepcopy
from dataclasses import asdict, dataclass, field, replace
from decimal import Decimal, InvalidOperation
from datetime import datetime, timezone
import csv
import json
import os
from pathlib import Path
import re
from types import SimpleNamespace
import uuid

import numpy as np
from astropy.io import fits
from astropy.time import Time

from . import __version__
from .products import preprocess_index, product_update
from .dark_quality import QualityConfig, assess_images, pixel_quality, region_masks, edge_masks, median
from .io import sha256
from .observations import DEFAULT_SETTINGS, load_settings, normalize_date, _merge, _resolve, _date_directories, _merge_objects, object_role
from .night_inventory import sync_obslog_roles


@dataclass
class Exposure:
    path: Path
    object: str
    seconds: Decimal
    timestamp: str
    mjd: float
    shape: tuple
    settings: tuple = ()
    temperature: float | None = None
    role: str = "science"


def seconds_label(seconds):
    return format(seconds.normalize(), 'f')


def exposure_date(item):
    return Time(item.mjd, format='mjd', scale='utc').isot[:10].replace('-', '')


def safe_name(name):
    value = re.sub(r'[^A-Za-z0-9_.+-]', '_', name).strip('.')
    if not value:
        raise ValueError(f'OBJECT cannot be used as an output name: {name!r}')
    return value


def observation_time(header, cfg):
    date = str(header.get(cfg.date_key, '')).strip().replace('/', '-')
    if date and 'T' not in date and ' ' not in date and header.get(cfg.time_key):
        date += 'T'+str(header[cfg.time_key]).strip()
    mjd = header.get(cfg.mjd_key)
    if mjd is not None and str(mjd).strip():
        instant = Time(float(mjd), format='mjd', scale='utc')
        if not np.isfinite(float(instant.mjd)):
            raise ValueError('Non-finite observation time')
        return date or instant.isot, float(instant.mjd)
    if not date or ('T' not in date and ' ' not in date):
        raise ValueError(f'{cfg.mjd_key} or a UTC date/time is required')
    instant = Time(date, scale='utc')
    return instant.isot, float(instant.mjd)


def _archive_epoch(header, cfg):
    mjd = header.get('MJD', header.get(cfg.mjd_key))
    if mjd is None:
        stamp = str(header.get(cfg.date_key) or header.get('DATE-OBS') or '').strip().replace('/', '-')
        if not stamp:
            if not header.get('OBSNIGHT'):
                raise ValueError('Archive master has no observation date')
            stamp = datetime.strptime('20'+normalize_date(header['OBSNIGHT']), '%Y%m%d').date().isoformat()
        if 'T' not in stamp and ' ' not in stamp and header.get(cfg.time_key):
            stamp += 'T'+str(header[cfg.time_key]).strip()
        mjd = Time(stamp, scale='utc').mjd
    mjd = float(mjd)
    if not np.isfinite(mjd):
        raise ValueError('Invalid master MJD')
    night = normalize_date(header.get('OBSNIGHT') or Time(mjd, format='mjd').isot[:10])
    return night, mjd


def consecutive_files(previous, current):
    first = re.fullmatch(r'(.*?)(\d+)', previous.stem)
    second = re.fullmatch(r'(.*?)(\d+)', current.stem)
    return bool(first and second and first[1] == second[1]
                and previous.suffix.lower() == current.suffix.lower()
                and int(second[2]) == int(first[2])+1)


@dataclass
class PreprocessConfig:
    raw_pattern: str = '*.fits'
    dark_name: str = 'dark'
    object_key: str = 'OBJECT'
    exptime_key: str = 'EXPTIME'
    date_key: str = 'DATE_UT'
    time_key: str = 'UT'
    mjd_key: str = 'MJD'
    detector_keys: tuple = ('DETECTOR', 'INSTRMEN', 'CCDSUM', 'XBINNING', 'YBINNING',
                            'GAIN', 'READMODE', 'RDOUTSPD', 'AMPMODE', 'BUNIT')
    quality: QualityConfig = field(default_factory=QualityConfig)
    image_quality: dict = field(default_factory=dict)
    allow_single: bool = True
    master_source: str = 'auto'
    master_archive: str | None = 'master_dark'  # relative to work_root
    master_archive_update: bool = False
    master_archive_combine: bool = False
    master_archive_use_combined: bool = True
    master_library: list = field(default_factory=list)
    temperature_keys: tuple = ('CCD-TEMP', 'CCDTEMP', 'CCD_TEMP', 'DETTEMP', 'TEMPERAT')
    temperature_tolerance: float = 2.0
    residual_limit: float | None = None
    residual_action: str = 'hold'
    dark_decisions: dict = field(default_factory=dict)
    image_decisions: dict = field(default_factory=dict)

    @property
    def image_quality_config(self):
        if 'sample_regions' not in self.image_quality:
            return self.quality
        return replace(self.quality, stat_mode='edges', section='',
                       sample_regions=self.image_quality['sample_regions'])

    def validate(self):
        self.quality.validate()
        if not isinstance(self.image_quality, dict) or set(self.image_quality) - {'sample_regions'}:
            raise ValueError('image_quality only supports sample_regions')
        if self.master_source not in ('auto', 'local', 'library'):
            raise ValueError('master_source must be auto/local/library')
        if self.residual_action not in ('hold', 'review'):
            raise ValueError('residual_action must be hold/review')
        if self.residual_limit is not None and (not np.isfinite(self.residual_limit) or self.residual_limit <= 0):
            raise ValueError('residual_limit must be positive or null')
        if not np.isfinite(self.temperature_tolerance) or self.temperature_tolerance < 0:
            raise ValueError('temperature_tolerance must be nonnegative')
        for decisions in (self.dark_decisions, self.image_decisions):
            if any(value not in ('include', 'exclude') for value in decisions.values()):
                raise ValueError('Manual decisions must be include/exclude')


def detector_settings(header, cfg):
    values = []
    for key in cfg.detector_keys:
        value = header.get(key)
        if value is None or not str(value).strip():
            value = None
        else:
            value = str(value).strip()
            try:
                value = seconds_label(Decimal(value))
            except InvalidOperation:
                pass
        if key == 'DETECTOR' and value is None:
            raise ValueError('DETECTOR is required to match calibration data')
        values.append((key, value))
    return tuple(values)


def _clean_header(header):
    header = header.copy()
    for key in ('BSCALE', 'BZERO', 'BLANK', 'DATAMIN', 'DATAMAX', 'CHECKSUM', 'DATASUM'):
        header.pop(key, None)
    return header


def _temperature(header, cfg):
    for key in cfg.temperature_keys:
        try:
            value = float(header[key])
        except (KeyError, ValueError, TypeError):
            continue
        if np.isfinite(value):
            return value
    return None


def _json(value):
    if isinstance(value, dict):
        return {str(k): _json(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [_json(v) for v in value]
    if isinstance(value, (Path, Decimal)):
        return str(value)
    if isinstance(value, np.generic):
        return _json(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def _stats(data, cfg):
    valid, region = region_masks(data.shape, cfg)
    lower, upper = edge_masks(data.shape, cfg)
    def level(mask):
        usable = mask & valid & np.isfinite(data)
        return float(median(data[usable])) if usable.any() else float('nan')
    return dict(median=level(region), lower_median=level(lower), upper_median=level(upper),
                valid_fraction=float(np.count_nonzero(region & np.isfinite(data))/np.count_nonzero(region)))


def _validate_master_level(data, seconds, quality):
    check_reference = quality.reference_enabled and seconds > quality.reference_min_exptime
    limit = quality.max_dark_median
    if limit is None and not check_reference:
        return
    level = _stats(data, quality)['median']
    if limit is not None and (not np.isfinite(level) or level > limit):
        raise ValueError(f'Library master fails max_dark_median: measured {level:g}, limit {limit:g} counts')
    if check_reference:
        expected = quality.reference_slope*float(seconds)+quality.reference_intercept
        tolerance = quality.reference_tolerance
        if not (1-tolerance)*expected <= level <= (1+tolerance)*expected:
            raise ValueError('Library master fails the configured empirical reference range')


@dataclass
class MasterDark:
    name: str
    path: Path
    data: np.ndarray
    header: fits.Header
    seconds: Decimal
    settings: tuple
    mjd: float | None
    source_kind: str
    sources: list
    count: np.ndarray | None = None
    dq: np.ndarray | None = None
    variance: np.ndarray | None = None
    noise: float | None = None
    notes: list = field(default_factory=list)
    variance_header: fits.Header | None = None

    @property
    def usable(self):
        good = np.isfinite(self.data)
        if self.dq is not None:
            good &= (self.dq & (2 | 4 | 8)) == 0
        if self.count is not None:
            good &= self.count > 0
        return bool(good.any())

    def to_dict(self):
        return _json(dict(name=self.name, path=self.path, seconds=self.seconds, settings=self.settings,
            mjd=self.mjd, source_kind=self.source_kind, sources=self.sources,
            shape=self.data.shape, ncombine=int(self.header.get('NCOMBINE', 0)), usable=self.usable,
            quality_known=self.count is not None and self.dq is not None,
            noise=self.noise, notes=self.notes))


class PreprocessingRun:
    def __init__(self, date, *, settings_path=DEFAULT_SETTINGS, output_dir=None, options=None,
                 use_night_file=True, require_input=True):
        self.date = normalize_date(date)
        settings, parent, sources = load_settings(settings_path, date=self.date if use_night_file else None)
        night = {normalize_date(k): v for k, v in settings.get('observations', {}).items()}.get(self.date, {})
        self.profiles = _merge_objects(settings.get('objects', {}), night.get('objects', {}))
        opts = _merge(settings.get('preprocessing', {}), night.get('preprocessing', {}))
        opts = _merge(opts, options or {})
        override = (options or {}).get('quality', {})
        if 'sample_regions' not in override and {'edge_trim', 'edge_rows', 'dispersion_trim'} & override.keys():
            opts['quality'].pop('sample_regions', None)
        opts['quality'] = QualityConfig(**opts.get('quality', {}))
        self.cfg = PreprocessConfig(**opts)
        self.cfg.validate()
        self.data_root = _resolve(settings['data_root'], parent)
        raw_relative, work_relative = _date_directories(settings, self.date)
        self.input_dir = self.data_root/raw_relative
        self.obslog = (_resolve(settings['work_root'], parent)/work_relative/'obslog.tsv').resolve()
        work_root = _resolve(settings['work_root'], parent)
        self.work_root = work_root
        self.archive_summary = None
        self.archive_dir = _resolve(self.cfg.master_archive, work_root) if self.cfg.master_archive else None
        if self.archive_dir is not None and self.archive_dir.is_relative_to(self.data_root):
            raise ValueError('Master dark archive must be outside the raw data root')
        self.output_dir = _resolve(output_dir, Path.cwd()) if output_dir else work_root/work_relative
        if self.output_dir == self.data_root or self.data_root in self.output_dir.parents:
            raise ValueError('Stage 01 output must be outside the raw data root')
        if require_input and not self.input_dir.is_dir():
            raise ValueError(f'Input directory not found: {self.input_dir}')
        if self.cfg.quality.input_mask:
            self.cfg.quality.input_mask = str(_resolve(self.cfg.quality.input_mask, parent))
        for entry in self.cfg.master_library:
            entry['path'] = str(_resolve(entry['path'], parent))
        self.settings_sources = sources
        self.run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'_'+uuid.uuid4().hex[:8]
        self.product_dir = self.output_dir/'01_preprocess'
        self.run_dir = self.output_dir/'records'/'01_preprocess'/self.run_id
        self.exposures, self.ignored, self.scan_errors = [], [], []
        self.groups, self.dark_records, self.raw_stats = {}, {}, {}
        self.masters, self.results = [], []
        self.library_errors = []
        self.manifest = None
        self.source_hashes = {}
        self._masters_built = False

    def scan(self, *, update_obslog=False):
        self._masters_built = False
        self.exposures, self.ignored, self.scan_errors = [], [], []
        self.groups, self.dark_records, self.raw_stats = {}, {}, {}
        self.masters, self.results = [], []
        for path in sorted(self.input_dir.glob(self.cfg.raw_pattern)):
            if not path.is_file() or path.suffix.lower() not in ('.fits', '.fit', '.fts'):
                continue
            try:
                with fits.open(path) as hd:
                    h = hd[0].header
                    if h.get('SPREDUCE') or h.get('NAXIS') != 2:
                        self.ignored.append(dict(input=str(path), reason='not_raw_2d'))
                        continue
                    obj = str(h[self.cfg.object_key]).strip()
                    seconds = Decimal(str(h[self.cfg.exptime_key]))
                    if not obj or not seconds.is_finite() or seconds < 0:
                        raise ValueError('Invalid OBJECT or EXPTIME')
                    stamp, mjd = observation_time(h, self.cfg)
                    if h.get('DISPAXIS', self.cfg.quality.spatial_axis+1) != self.cfg.quality.spatial_axis+1:
                        raise ValueError('DISPAXIS and configured slit-free spatial_axis disagree')
                    item = Exposure(path.resolve(), obj, seconds, stamp, mjd,
                                    tuple(hd[0].data.shape), detector_settings(h, self.cfg), _temperature(h, self.cfg),
                                    object_role(self.profiles.get(obj.casefold(), {}), h, obj, self.cfg.dark_name))
                self.exposures.append(item)
            except (OSError, ValueError, KeyError, TypeError, InvalidOperation) as exc:
                self.scan_errors.append(dict(input=str(path), error=str(exc)))
        self.exposures.sort(key=lambda x: (x.mjd, x.path.name))
        if not self.exposures:
            raise ValueError('No usable raw 2D exposures found')
        previous = None
        for item in self.exposures:
            if item.role == 'dark':
                same = (previous is not None and previous.role == 'dark'
                        and previous.seconds == item.seconds and previous.settings == item.settings
                        and previous.shape == item.shape and exposure_date(previous) == exposure_date(item)
                        and consecutive_files(previous.path, item.path))
                if same and item.temperature is not None:
                    temperatures = [x.temperature for x in self.groups[len(self.groups)] if x.temperature is not None]
                    temperatures.append(item.temperature)
                    same = max(temperatures)-min(temperatures) <= self.cfg.temperature_tolerance
                if not same:
                    self.groups[len(self.groups)+1] = []
                self.groups[len(self.groups)].append(item)
            previous = item
        totals = Counter(x.object for x in self.exposures if x.role != 'dark')
        counts = Counter()
        self.outputs = {}
        for item in self.exposures:
            if item.role == 'dark':
                continue
            counts[item.object] += 1
            number = str(counts[item.object]) if totals[item.object] > 1 else ''
            self.outputs[item.path] = self.product_dir/f'{safe_name(item.object)}_d{number}.fits'
        if len(set(self.outputs.values())) != len(self.outputs):
            raise ValueError('OBJECT names produce colliding output filenames')
        self.source_hashes = {x.path: sha256(x.path) for x in self.exposures}
        if update_obslog and self.obslog.is_file():
            if self.obslog.is_relative_to(self.data_root):
                raise ValueError('Observation log lies inside the raw data root')
            roles = {item.path.name: item.role for item in self.exposures}
            sync_obslog_roles(self.obslog, lambda row: roles.get(row['filename'], ''))
        return self.exposures

    def assess_darks(self, decisions=None, *, progress=iter):
        if not self.exposures:
            self.scan()
        self.masters, self.results = [], []
        self._masters_built = False
        if decisions is not None:
            self.cfg.dark_decisions = dict(decisions)
            self.cfg.validate()
        dark_names = {x.path.name for group in self.groups.values() for x in group}
        unknown = set(self.cfg.dark_decisions)-dark_names
        if unknown:
            raise ValueError('Unknown dark decision filenames: '+', '.join(sorted(unknown)))
        self.dark_records = assess_images(self.groups, self.cfg.quality)
        image_quality = self.cfg.image_quality_config
        for item in progress(self.exposures):
            is_dark = item.path in self.dark_records
            quality = self.cfg.quality if is_dark else image_quality
            self.raw_stats[item.path] = _stats(fits.getdata(item.path), quality)
            if not is_dark:
                continue
            row = self.dark_records[item.path]
            row.update(self.raw_stats[item.path], automatic_accepted=row['accepted'], automatic_reason=row['reason'])
            decision = self.cfg.dark_decisions.get(item.path.name)
            if decision == 'exclude':
                row.update(accepted=False, reason='operator_exclude')
            elif decision == 'include':
                if row['valid_fraction'] < self.cfg.quality.min_valid_fraction:
                    raise ValueError(f'{item.path.name}: cannot include a frame without enough finite samples')
                row.update(accepted=True, reason='operator_include')
        return self.dark_records

    def build_masters(self, *, progress=iter):
        if not self.exposures:
            self.scan()
        self._masters_built = False
        if not self.raw_stats or (not self.dark_records and self.groups):
            self.assess_darks()
        self.masters, self.results, self.library_errors = [], [], []
        self._archive_index = None
        self._archive_cache = {}
        for key, items in progress(self.groups.items()):
            kept = [x for x in items if self.dark_records[x.path]['accepted']]
            if not kept:
                continue
            fallback = len(kept) < self.cfg.quality.min_frames
            if fallback and not self.cfg.allow_single:
                continue
            effective = self.cfg.quality
            if fallback:
                chosen = min(kept, key=lambda x: (abs(self.dark_records[x.path]['median']-
                    self.dark_records[x.path]['representative']), x.mjd, x.path.name))
                active = [chosen]
                effective = replace(effective, min_frames=1, min_pixel_samples=1)
            else:
                active = items
            used, stack, accept, count, dq, noise = pixel_quality(active, self.dark_records, effective)
            if fallback:
                dq |= 32
            valid = (dq & (2 | 4 | 8)) == 0
            total = np.sum(np.where(accept, stack, 0.), axis=0)
            mean = np.full(items[0].shape, np.nan, dtype=float)
            np.divide(total, count, out=mean, where=valid & (count > 0))
            # Variance of the accepted-sample mean, not total science variance.
            squared = np.sum(np.where(accept, (stack-mean)**2, 0.), axis=0)
            variance = np.full_like(mean, np.nan)
            np.divide(squared, count*np.maximum(count-1, 0), out=variance, where=valid & (count > 1))
            name = f'dark{seconds_label(items[0].seconds)}_{exposure_date(items[0])}_g{key:02d}'
            if fallback:
                name += '_single'
            h = _clean_header(fits.getheader(items[0].path))
            h['SPREDUCE'] = 'DARKAVG'
            h['OBSNIGHT'] = self.date
            h['NINPUT'], h['NCOMBINE'], h['NREJECT'] = len(items), len(used), len(items)-len(used)
            h['NQALEFT'] = len(kept)
            h['FALLBACK'] = fallback
            h['NOISE1'] = noise
            h['HOTTEST'] = len(used) >= self.cfg.quality.min_hot_frames
            h['CLIPTEST'] = len(used) >= self.cfg.quality.min_clip_frames
            h['EFFMIN'] = effective.min_pixel_samples
            h['MJD'] = float(np.mean([x.mjd for x in used]))
            temps = [x.temperature for x in used if x.temperature is not None]
            if len(temps) == len(used):
                for key in self.cfg.temperature_keys:
                    if key in h:
                        h[key] = float(np.mean(temps))
                        break
            overridden = any(self.dark_records[x.path]['reason']=='operator_include' and not self.dark_records[x.path]['automatic_accepted'] for x in used)
            h['QCSTATE'] = 'REVIEW_REQUIRED' if fallback or overridden else 'DRAFT'
            h['STATMODE'] = self.cfg.quality.stat_mode
            h['REFMODEL'] = self.cfg.quality.reference_enabled
            if self.cfg.quality.max_dark_median is not None:
                h['DARKLIM'] = (self.cfg.quality.max_dark_median, 'Empirical dark median upper limit')
            h['KOPSVER'] = __version__
            if fallback:
                h['ONESRC'] = used[0].path.name
            h.add_history('Port of spectra_dark.py: clipped sum / NVALID; no level matching or exposure scaling.')
            self.masters.append(MasterDark(name, self.product_dir/(name+'.fits'), mean.astype(np.float32),
                h, items[0].seconds, items[0].settings, h['MJD'],
                'local_single' if fallback else 'local_group',
                [dict(path=str(x.path), sha256=sha256(x.path)) for x in used], count, dq,
                variance.astype(np.float32), noise,
                ['single_frame_fallback'] if fallback else []))
        entries = [] if self.cfg.master_source == 'local' else self.cfg.master_library
        for entry in entries:
            path = Path(entry['path'])
            try:
                master = self._load_library(entry)
                if master is not None:
                    self.masters.append(master)
            except (OSError, ValueError, KeyError, TypeError, InvalidOperation) as exc:
                self.library_errors.append(dict(path=str(path), error=str(exc)))
        self._masters_built = True
        return self.masters

    def _load_library(self, entry):
        path = Path(entry['path'])
        if not entry.get('approved', False):
            self.library_errors.append(dict(path=str(path), error='not_approved_in_configuration'))
            return None
        with fits.open(path) as hd:
            h = _clean_header(hd[0].header)
            if h.get('SPREDUCE') == 'DARKSUB' or h.get('QCSTATE') in ('REJECTED', 'HOLD'):
                raise ValueError('A rejected or already-subtracted image is not a master dark')
            if hd[0].data is None or hd[0].data.ndim != 2:
                raise ValueError('A 2D primary master dark is required')
            data = np.array(hd[0].data, dtype=np.float32, copy=True)
            count = np.array(hd['NVALID'].data, copy=True) if 'NVALID' in hd else None
            dq = np.array(hd['BPM'].data, copy=True) if 'BPM' in hd else None
            variance = np.array(hd['VAR'].data, dtype=np.float32, copy=True) if 'VAR' in hd else None
            variance_header = _clean_header(hd['VAR'].header) if 'VAR' in hd else None
        seconds = Decimal(str(h[self.cfg.exptime_key]))
        if not seconds.is_finite() or seconds < 0:
            raise ValueError('Invalid master EXPTIME')
        for array in [count, dq, variance]:
            if array is not None and array.shape != data.shape:
                raise ValueError('Master quality/variance shape differs from primary image')
        if variance is not None and (np.isinf(variance).any() or np.any(variance[np.isfinite(variance)] < 0)):
            raise ValueError('Invalid master variance')
        if count is not None and (not np.isfinite(count).all() or np.any(count < 0) or np.any(count != np.floor(count))):
            raise ValueError('Invalid master NVALID')
        if dq is not None:
            if not np.isfinite(dq).all() or np.any(dq < 0) or np.any(dq != np.floor(dq)) or np.any(dq > 63):
                raise ValueError('Invalid or unrecognized master BPM bits')
            dq = dq.astype(np.uint16)
        if (count is None or dq is None) and not entry.get('allow_unknown_quality', False):
            raise ValueError('BPM/NVALID missing; explicit allow_unknown_quality is required')
        _validate_master_level(data, seconds, self.cfg.quality)
        source_hash = sha256(path)
        name = 'library_'+safe_name(path.stem)+'_'+source_hash[:8]
        mjd = h.get('MJD')
        mjd = float(mjd) if mjd is not None and np.isfinite(float(mjd)) else None
        h['SPREDUCE'], h['KOPSVER'], h['DARKSRC'] = 'DARKAVG', __version__, 'LIBRARY'
        h['SRCSHA'] = source_hash
        notes = [] if count is not None and dq is not None else ['master_quality_unknown']
        result = MasterDark(name, self.product_dir/(name+'.fits'), data, h, seconds,
            detector_settings(h, self.cfg), mjd, 'library',
            [dict(path=str(path), sha256=source_hash)], count, dq, variance, h.get('NOISE1'), notes, variance_header)
        if not result.usable:
            raise ValueError('No usable pixels in master dark')
        return result

    def _index_archive(self):
        """Index FITS headers once per run. File placement records the operator's approval."""
        index = {}
        if self.archive_dir is None or not self.archive_dir.is_dir():
            return index
        explicit = {Path(entry['path']) for entry in self.cfg.master_library}
        from .dark_archive import archive_paths
        for path in sorted(archive_paths(self.archive_dir, include_combined=self.cfg.master_archive_use_combined)):
            if path.resolve() in explicit:
                continue
            try:
                h = fits.getheader(path)
                if h.get('SPREDUCE') != 'DARKAVG' or h.get('NAXIS') != 2:
                    raise ValueError('Expected a 2D DARKAVG master')
                if h.get('QCSTATE') in ('REJECTED', 'HOLD'):
                    raise ValueError('Master has been rejected or held')
                combined = h.get('DARKSRC') == 'ARCHIVE_COADD'
                if combined and (not self.cfg.master_archive_use_combined or _temperature(h, self.cfg) is None):
                    continue
                seconds = Decimal(str(h[self.cfg.exptime_key]))
                if not seconds.is_finite() or seconds < 0:
                    raise ValueError('Invalid master EXPTIME')
                night, mjd = _archive_epoch(h, self.cfg)
                shape = (h['NAXIS2'], h['NAXIS1'])
                key = (seconds, shape, detector_settings(h, self.cfg))
                temp = _temperature(h, self.cfg)
                bounds = (h.get('MINTEMP', temp), h.get('MAXTEMP', temp))
                index.setdefault(key, []).append((night, mjd, path, bounds, combined))
            except (OSError, ValueError, KeyError, TypeError, InvalidOperation) as exc:
                self.library_errors.append(dict(path=str(path), error=str(exc)))
        return index

    def _archive_for(self, item):
        if self._archive_index is None:
            self._archive_index = self._index_archive()
        candidates = self._archive_index.get((item.seconds, item.shape, item.settings), [])
        for night, mjd, path, bounds, _ in sorted(candidates, key=lambda c: (
                not c[4], -int(c[0]), abs(c[1]-item.mjd), c[2])):
            if night > self.date:
                continue
            if not all(self._temperature_matches(temp, item.temperature) for temp in bounds):
                continue
            if path not in self._archive_cache:
                try:
                    master = self._load_library(dict(path=path, approved=True))
                    master.source_kind = 'archive'
                    master.mjd = mjd
                    master.header['OBSNIGHT'] = night
                    master.header['DARKSRC'] = 'ARCHIVE'
                    self.masters.append(master)
                except (OSError, ValueError, KeyError, TypeError, InvalidOperation) as exc:
                    self.library_errors.append(dict(path=str(path), error=str(exc)))
                    master = None
                self._archive_cache[path] = master
            if self._archive_cache[path] is not None:
                return self._archive_cache[path]
        return None

    def _temperature_matches(self, first, second):
        return first is None or second is None or abs(first-second) <= self.cfg.temperature_tolerance

    def _choose_master(self, item):
        candidates, rejected = [], []
        for master in self.masters:
            if master.source_kind == 'archive':
                continue  # Archive choices are ranked per exposure below.
            if self.cfg.master_source == 'library' and master.source_kind != 'library':
                continue
            reason = None
            if master.seconds != item.seconds:
                reason = 'exposure_time_mismatch'
            elif master.data.shape != item.shape or master.settings != item.settings:
                reason = 'detector_settings_or_shape_mismatch'
            elif not self._temperature_matches(_temperature(master.header, self.cfg), item.temperature):
                reason = 'temperature_mismatch'
            elif not master.usable:
                reason = 'no_valid_pixels'
            if reason:
                rejected.append(dict(master=master.name, reason=reason))
            else:
                candidates.append(master)
        priority = {'local_group': 0, 'local_single': 1, 'library': 2}
        selected = min(candidates, key=lambda m: (priority[m.source_kind],
                       abs(m.mjd-item.mjd) if m.mjd is not None else float('inf'), m.name), default=None)
        if selected is None and self.cfg.master_source != 'local':
            selected = self._archive_for(item)
        if selected is None:
            detail = '; '.join(x['master']+': '+x['reason'] for x in rejected)
            archive = ''
            if self.archive_dir and self.cfg.master_source != 'local':
                archive = f'; searched {self.archive_dir}'
                matching = self._archive_index.get((item.seconds, item.shape, item.settings), [])
                later = sorted({night for night, _, _, bounds, _ in matching if night > self.date
                                and all(self._temperature_matches(temp, item.temperature) for temp in bounds)})
                if later:
                    archive += f'; later master nights excluded from automatic search: {", ".join(later)}'
            raise ValueError(f'No compatible usable master dark for {seconds_label(item.seconds)} s'
                             +archive+('; '+detail if detail else ''))
        notes = list(selected.notes)
        if item.temperature is None or _temperature(selected.header, self.cfg) is None:
            notes.append('temperature_unverified')
        missing = [key for key, value in item.settings if value is None]
        if missing:
            notes.append('unrecorded_detector_keys: '+', '.join(missing))
        return selected, notes

    def reduce_images(self, decisions=None, *, progress=iter):
        if not self._masters_built:
            raise ValueError('Build/select master darks before subtracting images')
        if decisions is not None:
            self.cfg.image_decisions = dict(decisions)
            self.cfg.validate()
        self.results = []
        unknown = set(self.cfg.image_decisions)-{x.name for x in self.outputs}
        if unknown:
            raise ValueError('Unknown image decision filenames: '+', '.join(sorted(unknown)))
        quality = self.cfg.image_quality_config
        for item in progress([item for item in self.exposures if item.path in self.outputs]):
            row = dict(input=str(item.path), source_sha256=sha256(item.path), object=item.object, role=item.role,
                       output=str(self.outputs[item.path]), status='pending', reason=None,
                       raw_stats=self.raw_stats.get(item.path, {}))
            self.results.append(row)
            try:
                selected, notes = self._choose_master(item)
                data = fits.getdata(item.path).astype(np.float32)
                reduced = data-selected.data
                static_valid, _ = region_masks(data.shape, quality)
                reduced[~static_valid] = np.nan
                if selected.dq is not None:
                    reduced[(selected.dq & (2 | 4 | 8)) != 0] = np.nan
                if selected.count is not None:
                    reduced[selected.count <= 0] = np.nan
                stats = _stats(reduced, quality)
                delta = [stats['lower_median'], stats['upper_median']]
                low_coverage = stats['valid_fraction'] < quality.min_valid_fraction
                anomaly = low_coverage or not all(np.isfinite(x) for x in delta)
                if self.cfg.residual_limit is not None:
                    anomaly |= any(abs(x) > self.cfg.residual_limit for x in delta if np.isfinite(x))
                decision = self.cfg.image_decisions.get(item.path.name)
                held = decision == 'exclude' or (anomaly and self.cfg.residual_action == 'hold' and decision != 'include')
                if low_coverage and decision == 'include':
                    raise ValueError('Cannot include a frame without enough finite slit-free samples')
                row.update(master=selected.name, master_source=selected.source_kind,
                           master_path=str(selected.path), master_night=selected.header.get('OBSNIGHT'),
                           notes=notes, residual_stats=stats,
                           master_age_days=abs(selected.mjd-item.mjd) if selected.mjd is not None else None,
                           automatic_background_anomaly=bool(anomaly), operator_decision=decision,
                           status='held' if held else 'reduced',
                           reason='operator_exclude' if decision == 'exclude' else ('slit_free_residual_outlier' if anomaly else 'accepted'))
                h = _clean_header(fits.getheader(item.path))
                h['SPREDUCE'] = 'DARKHOLD' if held else 'DARKSUB'
                h['QCSTATE'] = 'HOLD' if held else 'REVIEW_REQUIRED'
                h['KOPSVER'], h['DARKFILE'] = __version__, selected.path.name
                h['DARKSRC'] = selected.source_kind
                if row['master_night']:
                    h['DARKNITE'] = row['master_night']
                h['RAWFILE'], h['RAWSHA'] = item.path.name, row['source_sha256']
                h['DISPAXIS'] = self.cfg.quality.spatial_axis+1
                h['BKGHIGH'] = bool(anomaly)
                for key, value in [('BKGLOW', stats['lower_median']), ('BKGUP', stats['upper_median'])]:
                    if np.isfinite(value):
                        h[key] = value
                for key in ('DQFILE', 'NVFILE', 'VARFILE'):
                    h.pop(key, None)
                target = self.outputs[item.path] if not held else self.run_dir/'quarantine'/self.outputs[item.path].name
                quality_path = os.path.relpath(selected.path, target.parent)
                if selected.dq is not None:
                    h['DQFILE'] = quality_path+'[BPM]'
                if selected.count is not None:
                    h['NVFILE'] = quality_path+'[NVALID]'
                if selected.variance is not None:
                    h['DARKVAR'] = quality_path+'[VAR]'
                h.add_history('NumPy raw - matched master; no exposure scaling or level matching.')
                h.add_history('Total science variance is unknown; master VAR alone is not total variance.')
                h.pop('EXTEND', None); h.pop('NEXTEND', None)
                row.update(data=reduced, header=h, write_path=target)
            except (OSError, ValueError, KeyError, TypeError) as exc:
                row.update(status='failed', reason=str(exc))
        return self.result_table()

    def result_table(self):
        return _json([{key: value for key, value in row.items() if key not in ('data', 'header')}
                      for row in self.results])

    def rates(self):
        groups = {}
        for items in self.groups.values():
            for item in items:
                key = (seconds_label(item.seconds), repr(item.settings), item.shape)
                groups.setdefault(key, []).append(item)
        rows = []
        from scipy.stats import binomtest
        for (seconds, settings, shape), items in groups.items():
            records = [self.dark_records[x.path] for x in items]
            reference_tested = self.cfg.quality.reference_enabled and float(seconds) > self.cfg.quality.reference_min_exptime
            high = sum(reference_tested
                and float(x.seconds) > self.cfg.quality.reference_min_exptime
                and self.dark_records[x.path]['valid_fraction'] >= self.cfg.quality.min_valid_fraction
                and np.isfinite(self.dark_records[x.path]['median'])
                and self.dark_records[x.path]['median'] > self.dark_records[x.path]['theoretical_upper'] for x in items)
            n = len(items)
            tested = sum(np.isfinite(record['median']) and record['valid_fraction'] >= self.cfg.quality.min_valid_fraction
                         for record in records) if reference_tested else 0
            interval = binomtest(high, tested).proportion_ci() if tested else None
            rows.append(dict(exptime_s=float(seconds), detector_settings=settings, shape=shape,
                frames=n, rejected=sum(not r['accepted'] for r in records),
                reference_tested=int(tested),
                reference_high=int(high) if tested else None,
                reference_high_fraction=high/tested if tested else None,
                high_fraction_ci95=[float(interval.low), float(interval.high)] if interval is not None else None))
        return sorted(rows, key=lambda r: (r['exptime_s'], r['detector_settings']))

    def save(self, *, diagnostics=True):
        if not self._masters_built:
            raise ValueError('Build/select master darks before saving')
        for path, expected in self.source_hashes.items():
            if sha256(path) != expected:
                raise ValueError(f'Raw input changed since inventory: {path}')
        for master in self.masters:
            for source in master.sources:
                if sha256(source['path']) != source['sha256']:
                    raise ValueError(f'Master input changed since calibration: {source["path"]}')
        if not self.results and self.outputs:
            raise ValueError('Run dark subtraction and image checks before saving')
        targets = [m.path for m in self.masters]+[row['write_path'] for row in self.results if 'write_path' in row]
        if len(set(targets)) != len(targets):
            raise ValueError('Stage 01 output filenames collide')
        inputs = set(self.source_hashes)
        inputs.update(Path(src['path']).resolve() for master in self.masters for src in master.sources)
        if any(path.resolve() in inputs for path in targets):
            raise ValueError('A stage 01 output would overwrite a calibration or raw input')
        with product_update(self.output_dir, marker='.stage01_in_progress.json') as stage:
            manifest = self._stage_products(stage, diagnostics)
        if (self.cfg.master_archive_update and self.archive_dir
                and any(master.source_kind.startswith('local_') for master in self.masters)):
            from .dark_archive import refresh_archive
            self.archive_summary = refresh_archive(self, [manifest])
        return manifest

    def _stage_products(self, stage, diagnostics):
        if self.run_dir.exists():
            self.run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'_'+uuid.uuid4().hex[:8]
            self.run_dir = self.output_dir/'records'/'01_preprocess'/self.run_id
            for row in self.results:
                if row['status'] == 'held':
                    row['write_path'] = self.run_dir/'quarantine'/Path(row['output']).name
        run_stage = stage/self.run_dir.relative_to(self.output_dir)
        run_stage.mkdir(parents=True)
        product_stage = stage/self.product_dir.relative_to(self.output_dir)
        product_stage.mkdir()
        self.save_conflicts = []
        index_path = preprocess_index(self.output_dir)
        active = bool(self.outputs) or index_path.exists()
        if index_path.is_file():
            previous = json.loads(index_path.read_text())
            if previous.get('date') != self.date:
                raise ValueError(f'Observation date mismatch in {index_path}')
        for master in self.masters:
            extensions = [fits.PrimaryHDU(master.data, master.header)]
            if master.count is not None:
                extensions.append(fits.ImageHDU(master.count.astype(np.int32), name='NVALID'))
            if master.dq is not None:
                bpm = fits.ImageHDU(master.dq.astype(np.uint16), name='BPM')
                for bit, text in {1:'persistent high; retained', 2:'too few samples', 4:'input mask',
                                  8:'too few frames', 16:'hot test unavailable', 32:'single-frame fallback'}.items():
                    bpm.header[f'BIT{bit}'] = text
                extensions.append(bpm)
            if master.variance is not None:
                variance = fits.ImageHDU(master.variance, header=master.variance_header, name='VAR')
                if master.source_kind in ('local_group', 'local_single'):
                    variance.header['VARTYPE'] = 'MASTER_MEAN'
                elif not variance.header.get('VARTYPE'):
                    variance.header['VARTYPE'] = 'UNSPECIFIED'
                extensions.append(variance)
            fits.HDUList(extensions).writeto(product_stage/master.path.name, checksum=True)
        for row in self.results:
            if 'write_path' not in row:
                continue
            path = stage/row['write_path'].relative_to(self.output_dir)
            path.parent.mkdir(parents=True, exist_ok=True)
            fits.PrimaryHDU(row['data'], row['header']).writeto(path, checksum=True)
            row['status'] = 'saved' if row['status'] == 'reduced' else row['status']
        self._write_tables(run_stage)
        if diagnostics:
            from .dark_diagnostics import overview_figure
            import matplotlib.pyplot as plt
            figure = overview_figure(self)
            figure_path = stage/'figures'/'01_preprocess'/self.run_id/'quality_overview.png'
            figure_path.parent.mkdir(parents=True)
            try:
                figure.savefig(figure_path, dpi=130)
            finally:
                plt.close(figure)
        self.manifest = self.run_dir/'manifest.json'
        record = dict(schema_version=1, stage=1, date=self.date, software_version=__version__,
            input_dir=str(self.input_dir), output_dir=str(self.output_dir),
            run_id=self.run_id, configuration=asdict(self.cfg), settings_sources=self.settings_sources,
            sources=[dict(path=str(x.path), object=x.object, role=x.role, seconds=str(x.seconds),
                          mjd=x.mjd, sha256=sha256(x.path)) for x in self.exposures],
            dark_quality=[dict(input=str(path), **row) for path, row in self.dark_records.items()],
            masters=[dict(master.to_dict(), sha256=sha256(product_stage/master.path.name)) for master in self.masters],
            results=self.result_table(), rates=self.rates(), ignored=self.ignored,
            scan_errors=self.scan_errors, library_errors=self.library_errors,
            save_conflicts=[], active_for_extraction=active)
        from importlib.metadata import version
        record['package_versions'] = {name: version(name) for name in ['numpy', 'scipy', 'astropy']}
        record['implementation_sha256'] = {name: sha256(Path(__file__).with_name(name)) for name in ['dark.py', 'dark_quality.py']}
        with (run_stage/'manifest.json').open('x') as stream:
            json.dump(_json(record), stream, indent=2, allow_nan=False)
            stream.write('\n')
        if active:
            # An authoritative list prevents rejected frames resurfacing from data/legacy products.
            index = dict(schema_version=1, stage=1, date=self.date, manifest=str(self.manifest),
                accepted=[dict(path=row['output'], sha256=sha256(product_stage/Path(row['output']).name))
                          for row in self.results if row['status'] == 'saved'],
                excluded=[dict(input=row['input'], object=row['object'], output=row['output'],
                               status=row['status'], reason=row['reason'])
                          for row in self.results if row['status'] != 'saved'])
            (run_stage.parent/'stage01_index.json').write_text(json.dumps(index, indent=2, allow_nan=False)+'\n')
        return self.manifest

    def _write_tables(self, directory):
        with (directory/'obslog.tsv').open('x', newline='') as stream:
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(['input', 'object', 'role', 'exptime_s', 'utc', 'mjd'])
            for x in self.exposures:
                writer.writerow([x.path, x.object, x.role, x.seconds, x.timestamp, x.mjd])
        rows = [_json(dict(input=str(path), **record)) for path, record in self.dark_records.items()]
        if rows:
            with (directory/'dark_quality.tsv').open('x', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t')
                writer.writeheader(); writer.writerows(rows)
        rows = _json(self.rates())
        if rows:
            with (directory/'anomaly_rates.tsv').open('x', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t')
                writer.writeheader(); writer.writerows(rows)
        with (directory/'image_quality.tsv').open('x', newline='') as stream:
            columns = ['input', 'object', 'status', 'master', 'raw_lower', 'raw_upper', 'residual_lower', 'residual_upper', 'reason']
            writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t')
            writer.writeheader()
            for row in self.result_table():
                raw, residual = row.get('raw_stats', {}), row.get('residual_stats', {})
                writer.writerow(dict(input=row['input'], object=row['object'], status=row['status'], master=row.get('master'),
                    raw_lower=raw.get('lower_median'), raw_upper=raw.get('upper_median'),
                    residual_lower=residual.get('lower_median'), residual_upper=residual.get('upper_median'), reason=row['reason']))

    def compare_saved(self):
        index_path = preprocess_index(self.output_dir)
        if not index_path.exists():
            return dict(same_as_saved_cli=None, reason='no_stage01_index', compared=0)
        index = json.loads(index_path.read_text())
        manifest = Path(index['manifest']).resolve()
        if self.output_dir.resolve() not in manifest.parents:
            raise ValueError('Stage 01 manifest is outside the selected workdir')
        previous = json.loads(manifest.read_text())
        # A raw night can be moved under spec/ after reduction. Hashes below
        # still verify that the current exposure is the original input.
        previous_dir = Path(previous['input_dir'])
        previous_rows = {Path(row['input']): row for row in previous['results']}
        comparisons = []
        for row in self.results:
            current = Path(row['input'])
            old = previous_rows.get(current)
            if old is None and current.is_relative_to(self.input_dir):
                old = previous_rows.get(previous_dir/current.relative_to(self.input_dir))
            if old is None:
                comparisons.append(False)
                continue
            state = 'saved' if row['status'] == 'reduced' else row['status']
            same = old['status'] == state and old['source_sha256'] == row['source_sha256']
            if 'data' in row:
                path = Path(old.get('write_path', old['output'])).resolve()
                if self.output_dir.resolve() not in path.parents:
                    raise ValueError('Saved stage 01 product is outside workdir')
                same = same and path.is_file()
                if path.is_file():
                    same = same and np.array_equal(fits.getdata(path), row['data'], equal_nan=True)
                    same = same and fits.getheader(path).get('DARKFILE') == row['header']['DARKFILE']
            comparisons.append(bool(same))
        for master in self.masters:
            path = master.path if master.path.is_file() else self.output_dir/master.path.name
            same = path.is_file()
            if same:
                with fits.open(path) as hd:
                    same = np.array_equal(hd[0].data, master.data, equal_nan=True)
                    for name, array in [('NVALID', master.count), ('BPM', master.dq), ('VAR', master.variance)]:
                        if array is not None:
                            same = same and name in hd and np.array_equal(hd[name].data, array, equal_nan=True)
            comparisons.append(bool(same))
        return dict(same_as_saved_cli=bool(comparisons and all(comparisons)), compared=len(comparisons))
