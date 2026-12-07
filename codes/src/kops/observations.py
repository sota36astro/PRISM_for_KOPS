"""Select a night by directory date and run shared extraction stages."""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, field
from datetime import date as Date, datetime, timezone
from fnmatch import fnmatchcase
import json
from pathlib import Path
import uuid

import numpy as np
from astropy.io import fits
import yaml

from . import __version__
from .products import extraction_path, preprocess_index, product_update
from .workflow import ExtractionSession
from .night_inventory import role_from_name, sync_obslog_roles

DEFAULT_SETTINGS = Path(__file__).resolve().parents[2]/'main_param.yaml'
_ERRORS = (OSError, ValueError, KeyError, TypeError, RuntimeError)


def normalize_date(value):
    text = str(value).strip()
    if len(text) == 6 and text.isdecimal():
        text = '20'+text
    try:
        if len(text) == 8 and text.isdecimal():
            day = Date(int(text[:4]), int(text[4:6]), int(text[6:]))
        else:
            day = Date.fromisoformat(text)
    except ValueError as exc:
        raise ValueError('Date must be YYMMDD, YYYYMMDD or YYYY-MM-DD and a valid calendar date') from exc
    if not 2000 <= day.year <= 2099:
        raise ValueError('Supported observation years are 2000 through 2099')
    return day.strftime('%y%m%d')


def _merge(base, update):
    result = deepcopy(base)
    for key, value in update.items():
        if key == 'objects':
            result[key] = _merge_objects(result.get(key, {}), value)
        elif isinstance(value, dict) and isinstance(result.get(key), dict):
            result[key] = _merge(result[key], value)
        else:
            result[key] = deepcopy(value)
    return result


def _mapping(path):
    value = yaml.safe_load(path.read_text())
    if not isinstance(value, dict):
        raise ValueError(f'Settings must be a mapping: {path}')
    return value


def _date_directories(settings, day):
    raw_template = settings.get('date_directory', '{date}')
    # Earlier standalone settings used one template for both roots.
    work_template = settings.get('work_date_directory', raw_template)
    raw = Path(raw_template.format(date=day))
    work = Path(work_template.format(date=day))
    for key, path in [('date_directory', raw), ('work_date_directory', work)]:
        if path.is_absolute() or '..' in path.parts:
            raise ValueError(f'{key} must be relative and stay within its configured root')
    return raw, work


def load_settings(path=DEFAULT_SETTINGS, *, date=None):
    path = Path(path).expanduser().resolve()
    if path.name == 'main_param.yaml':
        base = path.with_name('default_param.yaml')
        settings = _merge(_mapping(base), _mapping(path))
        sources = [str(base), str(path)]
        if date is not None:
            day = normalize_date(date)
            _, work_relative = _date_directories(settings, day)
            night_path = _resolve(settings['work_root'], path.parent)/work_relative/'night_param.yaml'
            if night_path.is_file():
                night = _mapping(night_path)
                if normalize_date(night.pop('date', day)) != day:
                    raise ValueError(f'Date mismatch in {night_path}')
                night.pop('notes', None)  # Free text for the observer.
                allowed_night = {'input_dirs', 'read_only_root', 'defaults', 'exclude_files', 'objects', 'preprocessing', 'wavelength', 'flux'}
                if unknown := set(night) - allowed_night:
                    raise ValueError(f'Unknown keys in {night_path}: {sorted(unknown)}')
                observations = {normalize_date(k): v for k, v in settings.get('observations', {}).items()}
                observations[day] = _merge(observations.get(day, {}), night)
                settings['observations'] = observations
                sources.append(str(night_path))
    else:
        # Explicit standalone settings from earlier releases.
        settings = _mapping(path)
        local = path.with_name(path.stem+'.local'+path.suffix)
        sources = [str(path)]
        if local.exists():
            settings = _merge(settings, _mapping(local))
            sources.append(str(local))
    allowed = {'data_root', 'work_root', 'date_directory', 'work_date_directory', 'defaults', 'objects', 'observations', 'preprocessing', 'wavelength', 'flux'}
    if set(settings)-allowed:
        raise ValueError(f'Unknown pipeline settings: {sorted(set(settings)-allowed)}')
    return settings, path.parent, sources


def _resolve(value, parent):
    path = Path(value).expanduser()
    return (path if path.is_absolute() else parent/path).resolve()


def _merge_objects(base, override):
    profiles = {}
    for layer in (base, override):
        if not isinstance(layer, dict):
            raise ValueError('objects must map OBJECT names to settings')
        seen = set()
        for key, profile in layer.items():
            name = str(key).strip().casefold()
            if name in seen:
                raise ValueError(f'Duplicate case-insensitive object settings: {key}')
            seen.add(name)
            options = {} if profile is None else deepcopy(profile)
            if not isinstance(options, dict):
                raise ValueError(f'Expected a mapping with role: for OBJECT {key}')
            if options.get('role') in (None, ''):
                options.pop('role', None)
            elif options['role'] not in ('science','standard','lamp','arc','dark','bias','flat','domeflat','skyflat'):
                raise ValueError(f"Unknown role {options['role']!r} for object {key}")
            profiles[name] = _merge(profiles.get(name, {}), options)
    return profiles


def object_role(profile, header, name, dark_name='dark'):
    role = profile.get('role')
    if role:
        return 'lamp' if role == 'arc' else role
    if name.strip().casefold() == dark_name.casefold():
        return 'dark'
    kind = str(header.get('OBSTYPE', header.get('IMAGETYP', ''))).strip().upper()
    if kind in ('ARC', 'LAMP', 'COMPARISON', 'WAVE', 'WAVECAL'):
        return 'lamp'
    if kind in ('STANDARD', 'STD', 'FLUXSTD'):
        return 'standard'
    if kind in ('DARK', 'BIAS', 'FLAT', 'DOMEFLAT', 'SKYFLAT'):
        return kind.lower()
    if name.casefold() in {'he', 'he+ar', 'hear', 'ar', 'ne', 'ne+ar', 'hg', 'hg+ar', 'thar', 'th+ar'}:
        return 'lamp'
    return role_from_name(name)


@dataclass
class NightPlan:
    date: str
    input_dirs: list[Path]
    output_dir: Path
    requested_objects: list[str]
    jobs: list[dict]
    ignored: list[dict]
    settings_sources: list[str]
    run_id: str = field(default_factory=lambda: datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'_'+uuid.uuid4().hex[:8])

    @property
    def spectrum_dir(self):
        return self.output_dir/'02_extract'

    @property
    def records_dir(self):
        return self.output_dir/'records'/'02_extract'

    def to_dict(self):
        return dict(date=self.date, input_dirs=list(map(str, self.input_dirs)), output_dir=str(self.output_dir),
            requested_objects=self.requested_objects, selected_objects=sorted({j['object'] for j in self.jobs}),
            jobs=self.jobs, ignored=self.ignored, settings_sources=self.settings_sources, run_id=self.run_id)


def plan_night(date, objects=None, *, settings_path=DEFAULT_SETTINGS, output_dir=None,
               trace_options=None, extraction_options=None, update_obslog=False):
    """Read headers only. Unprocessed images and calibration lamps are not auto-traced."""
    day = normalize_date(date)
    settings, parent, sources = load_settings(settings_path, date=day)
    observations = {normalize_date(key): value for key, value in settings.get('observations', {}).items()}
    night = observations.get(day, {})
    allowed = {'input_dirs', 'read_only_root', 'exclude_files', 'defaults', 'objects', 'preprocessing', 'wavelength', 'flux'}
    if set(night)-allowed:
        raise ValueError(f'Unknown observation settings: {sorted(set(night)-allowed)}')
    raw_root = _resolve(settings['data_root'], parent)
    work_root = _resolve(settings['work_root'], parent)
    raw_relative, work_relative = _date_directories(settings, day)
    work_day = work_root/work_relative
    dirs = [_resolve(value, parent) for value in night['input_dirs']] if 'input_dirs' in night else [work_day, raw_root/raw_relative]
    dirs = list(dict.fromkeys(dirs))
    if not any(p.is_dir() for p in dirs):
        raise ValueError('No observation directories found: '+', '.join(map(str, dirs)))
    out = _resolve(output_dir, Path.cwd()) if output_dir is not None else work_day.resolve()
    protected = _resolve(night.get('read_only_root', raw_root), parent)
    for root in {raw_root, protected}:
        if out == root or root in out.parents:
            raise ValueError('Output directory lies inside the read-only data root')
    active_inputs = None
    if work_day in dirs:
        processed = work_day/'01_preprocess'
        dirs.insert(dirs.index(work_day), processed)
        dirs = list(dict.fromkeys(dirs))
        if any((work_day/name).exists() for name in ('.stage01_in_progress.json', '.stage0_in_progress.json')):
            raise ValueError('An incomplete stage 01 save exists; review its run before extraction')
        index_path = preprocess_index(work_day)
        if index_path.exists():
            index = json.loads(index_path.read_text())
            expected_stage = 0 if index_path.name == 'stage0_index.json' else 1
            if index.get('schema_version') != 1 or index.get('stage') != expected_stage or index.get('date') != day:
                raise ValueError('Invalid stage 01 input index')
            active_inputs = set()
            expected_parent = work_day if index_path.parent == work_day else processed
            from .io import sha256
            for entry in index['accepted']:
                path = Path(entry['path']).resolve()
                if path.parent != expected_parent or not path.is_file() or sha256(path) != entry['sha256']:
                    raise ValueError(f'Stage 01 product is missing, changed or outside workdir: {path}')
                active_inputs.add(path)
    defaults = _merge(settings.get('defaults', {}), night.get('defaults', {}))
    profiles = _merge_objects(settings.get('objects', {}), night.get('objects', {}))
    dark_name = _merge(settings.get('preprocessing', {}), night.get('preprocessing', {})).get('dark_name', 'dark')
    if update_obslog and (work_day/'obslog.tsv').is_file():
        if any(work_day.resolve().is_relative_to(root) for root in (protected, raw_root)):
            raise ValueError('Observation log lies inside the read-only data root')
        def raw_role(row):
            name = row['object'].strip()
            profile = profiles.get(name.casefold(), {})
            raw = raw_root/raw_relative/Path(row['filename']).name
            if profile.get('role') or raw.is_file():
                header = {} if profile.get('role') else fits.getheader(raw)
                return object_role(profile, header, name, dark_name)
            return row.get('role', '')
        sync_obslog_roles(work_day/'obslog.tsv', raw_role)
    requested = [objects] if isinstance(objects, str) else list(objects or [])
    requested = list(dict.fromkeys(str(name).strip() for name in requested))
    if any(not name for name in requested):
        raise ValueError('Object names must not be empty')
    excluded = night.get('exclude_files', [])
    discovered, ignored, names = [], [], {}
    seen = {}
    for directory in dirs:
        if not directory.is_dir():
            continue
        for source in sorted(directory.iterdir()):
            if not source.is_file() or not source.name.lower().endswith(('.fits', '.fit', '.fts', '.fits.gz')):
                continue
            try:
                header = fits.getheader(source)
            except (OSError, ValueError) as exc:
                ignored.append(dict(input=str(source), reason='unreadable_fits', error=str(exc)))
                continue
            if str(header.get('SPREDUCE', '')).strip().upper() != 'DARKSUB' or header.get('NAXIS') != 2:
                ignored.append(dict(input=str(source), reason='not_dark_subtracted_2d'))
                continue
            if active_inputs is not None and source.resolve() not in active_inputs:
                ignored.append(dict(input=str(source), object=header.get('OBJECT'), reason='excluded_by_stage01_index'))
                continue
            name = str(header.get('OBJECT', '')).strip()
            if not name:
                ignored.append(dict(input=str(source), reason='missing_OBJECT'))
                continue
            profile = profiles.get(name.casefold(), {}).copy()
            role = object_role(profile, header, name, dark_name)
            profile.pop('role', None)
            if role not in ('science', 'standard'):
                ignored.append(dict(input=str(source), object=name, role=role, reason='calibration_requires_explicit_configuration'))
                continue
            names[name.casefold()] = name
            if any(fnmatchcase(source.name, pattern) for pattern in excluded) or profile.pop('exclude', False):
                ignored.append(dict(input=str(source), object=name, reason='excluded_by_settings'))
                continue
            # Prefer dark products in workdir over a legacy copy in data.
            if source.name in seen:
                if seen[source.name].casefold() != name.casefold():
                    raise ValueError(f'Ambiguous duplicate input name with different OBJECT: {source.name}')
                ignored.append(dict(input=str(source), object=name, reason='shadowed_by_earlier_input_directory'))
                continue
            seen[source.name] = name
            config = _merge(defaults, profile)
            if config.get('trace_from'):
                if profile.get('trace') or trace_options:
                    raise ValueError(f'Choose trace options or trace_from for {name}')
                config.pop('trace', None)  # A saved trace replaces inherited trace defaults.
            if trace_options:
                config['trace'] = _merge(config.get('trace', {}), trace_options)
            if extraction_options:
                config['extraction'] = _merge(config.get('extraction', {}), extraction_options)
            config.update(input=str(source.resolve()), output_dir=str(out), role=role,
                          require_darksub=True, read_only_root=str(protected))
            # References in settings share the settings file's base directory.
            for key in ('trace_from', 'variance_reference'):
                if config.get(key):
                    config[key] = str(_resolve(config[key], parent))
            discovered.append(dict(object=name, input=str(source.resolve()), role=role, configuration=config))
    missing = [name for name in requested if name.casefold() not in names]
    if missing:
        raise ValueError(f'Objects not found: {", ".join(missing)}; available objects: {", ".join(sorted(names.values())) or "none"}')
    wanted = {name.casefold() for name in requested}
    jobs = [j for j in discovered if not wanted or j['object'].casefold() in wanted]
    jobs.sort(key=lambda job: (job['object'].casefold(), job['input']))
    if not jobs:
        raise ValueError('No eligible dark-subtracted object images for this date/selection')
    return NightPlan(day, dirs, out, requested, jobs, ignored, sources)


@dataclass
class BatchRecord:
    object: str
    session: ExtractionSession
    status: str = 'planned'
    error: str | None = None

    def to_dict(self):
        return dict(object=self.object, input=self.session.configuration['input'], status=self.status,
            error=self.error, qa=self.session.spectrum.qa if self.session.spectrum is not None else None,
            products={key: str(path) for key, path in self.session.paths.items()})


class ExtractionBatch:
    def __init__(self, plan):
        self.plan = plan
        self.records = [BatchRecord(job['object'], ExtractionSession(job['configuration'], nightly=True)) for job in plan.jobs]
        self.manifest = None

    def _stage(self, method, eligible, success, progress):
        for record in progress([r for r in self.records if eligible(r)]):
            record.error = None
            try:
                getattr(record.session, method)()
                record.status = success
            except _ERRORS as exc:
                record.status, record.error = method+'_failed', f'{type(exc).__name__}: {exc}'
        return self.summary()

    def load_inputs(self, *, progress=iter):
        return self._stage('load_input', lambda r: True, 'loaded', progress)

    def fit_traces(self, *, progress=iter):
        return self._stage('fit_trace', lambda r: r.session.frame is not None, 'traced', progress)

    def extract_spectra(self, *, progress=iter):
        return self._stage('extract_spectrum', lambda r: r.session.trace is not None and r.error is None, 'extracted', progress)

    def summary(self):
        return [record.to_dict() for record in self.records]

    def save(self, *, make_plot=True, progress=iter):
        for record in progress(self.records):
            if record.status == 'fit_trace_failed' and make_plot:
                try:
                    record.session.save_trace_failure(record.error)
                except _ERRORS as exc:
                    record.error += f' (確認図の保存失敗: {exc})'
                continue
            if record.session.spectrum is None or (record.error is not None and record.status != 'save_failed'):
                continue
            try:
                record.session.save(make_plot=make_plot)
                record.status, record.error = 'saved', None
            except _ERRORS as exc:
                record.status, record.error = 'save_failed', f'{type(exc).__name__}: {exc}'
        if self.manifest is not None:
            self.plan.run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'_'+uuid.uuid4().hex[:8]
        path = self.plan.records_dir/f'extraction_run_{self.plan.run_id}.json'
        report = dict(schema_version=1, software_version=__version__, plan=self.plan.to_dict(), results=self.summary())
        with product_update(self.plan.output_dir) as stage:
            relative = path.relative_to(self.plan.output_dir)
            (stage/relative.parent).mkdir(parents=True)
            with (stage/relative).open('x') as stream:
                json.dump(report, stream, indent=2, allow_nan=False)
                stream.write('\n')
        self.manifest = path
        return path

    def compare_saved(self):
        compared, missing = [], []
        for record in self.records:
            spectrum = record.session.spectrum
            if spectrum is None or record.error is not None:
                continue
            source = Path(record.session.configuration['input'])
            product = extraction_path(self.plan.spectrum_dir, source.stem)
            if not product.is_file():
                product = extraction_path(self.plan.output_dir, source.stem, allow_legacy=True)
            if not product.is_file():
                missing.append(str(product))
                continue
            header = fits.getheader(product)
            if header.get('SRCSHA') != spectrum.metadata['source_sha256']:
                compared.append(dict(input=str(source), same=False, reason='different_source_hash'))
                continue
            saved = fits.getdata(product, 'SPECTRUM')
            same = (np.allclose(spectrum.net_counts, saved['NET_COUNTS'], equal_nan=True)
                    and np.array_equal(spectrum.dq, saved['DQ'])
                    and np.allclose(spectrum.trace.centers, saved['TRACE_Y'], rtol=0, atol=1e-10))
            compared.append(dict(input=str(source), same=bool(same)))
        same = bool(all(row['same'] for row in compared) and not missing) if compared else None
        return dict(same_as_saved_cli=same, compared=compared, missing_products=missing,
                    failed_inputs=sum(r.error is not None for r in self.records))


def run_night(plan, *, make_plot=True, stage=None):
    batch = ExtractionBatch(plan)
    if stage is None:
        stage = lambda label: iter
    batch.load_inputs(progress=stage('Reading input images'))
    batch.fit_traces(progress=stage('Fitting spectral traces'))
    batch.extract_spectra(progress=stage('Extracting 1D spectra'))
    batch.save(make_plot=make_plot, progress=stage('Saving spectra and diagnostics'))
    return batch
