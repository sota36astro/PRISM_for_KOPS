"""Apply a reviewed standard-star response to native stage-03 spectra."""
from dataclasses import dataclass
from decimal import Decimal
from enum import IntFlag
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from .dark import PreprocessConfig, detector_settings, observation_time, safe_name, seconds_label
from .extraction import DQ
from .flux_bands import DEFAULT_DEGREE, combine_bands, measure_bands, metrics, read_calspec, read_eso, read_iraf_ab, validate_bands
from .flux_coadd import select_standard_members, write_coadd
from .flux_masks import classify, inspect_spikes, spectral_masks
from .io import sha256
from .observations import DEFAULT_SETTINGS, _merge, load_settings, normalize_date, plan_night
from .products import product_update
from .reduction_log import nightly_output

DEGREES = (5, 6, 7)
FLUX_UNIT = 'erg s-1 cm-2 Angstrom-1'
_MISSING = (OSError, ValueError, KeyError, TypeError)


class FluxDQ(IntFlag):
    NO_RESPONSE = 1
    INPUT_BAD = 2
    TELLURIC = 4
    BETWEEN_BANDS = 8
    SPIKE = 16
    SKY = 32
    SHARED_FEATURE = 64
    VAR_UNKNOWN = 128


@dataclass
class Candidate:
    degree: int
    model: object
    fitted: dict
    predicted: dict

    def summary(self):
        return dict(degree=self.degree,
                    fit_rms_pct=metrics(list(self.fitted.values()))['rms_pct'],
                    prediction_rms_pct=metrics(list(self.predicted.values()))['rms_pct'] if self.predicted else None,
                    n_fit=len(self.fitted), n_prediction=len(self.predicted))


@dataclass
class FluxTrial:
    day: str
    run_id: str
    root: Path
    standard: dict
    inputs: list
    reference: Path
    reference_format: str
    reference_sha: str
    bands: list
    candidates: dict
    degree: int
    exclude_wave_bit2: bool
    unavailable: list
    masked_standard_pixels: dict
    standards: list
    standard_checks: dict
    coadd: bool
    coadd_exclude: set

    @property
    def output(self):
        return self.root/'result'

    @property
    def records_dir(self):
        return self.root/'04_flux'

    @property
    def figure(self):
        return self.root/'figures'/'04_flux'/f'flux_{self.run_id}_comparison.png'


def latest_wavelength(directory):
    latest = {}
    for path in sorted(directory.glob('wave_run_*.json'), key=lambda p: (p.stat().st_mtime_ns, p.name)):
        for row in json.loads(path.read_text()):
            stem = Path(row['input']).stem
            for suffix in ('_1d', '_a'):
                if stem.endswith(suffix):
                    latest[stem.removesuffix(suffix)] = row
                    break
    return latest


def instrument_key(header):
    keys = ('NAXIS1', 'NAXIS2', 'DISPAXIS', 'GRATING', 'GRISM', 'FILTER', 'SLIT', 'CENWAVE')
    return detector_settings(header, PreprocessConfig()), tuple(header.get(key) for key in keys)


def read_exposure(job, directory, latest, day):
    source = Path(job['input'])
    row = latest.get(source.stem)
    if row is None or row['status'] != 'saved':
        raise ValueError('No successful stage 03 run for this exposure')
    name = row.get('products', {}).get('spectrum')
    if name not in (source.stem+'_a_w.fits', source.stem+'_wave.fits'):
        raise ValueError(f'Unexpected stage 03 product name: {name}')
    path = directory/name
    wave_sha = sha256(path)
    with fits.open(path) as hdus:
        header = hdus[0].header.copy()
        table = hdus['SPECTRUM'].data.copy()
    if (header.get('SPREDUCE') != 'WAVECAL' or header.get('WAVEMED') != 'AIR'
            or Path(header.get('SRCFILE', '')).resolve() != source
            or header.get('SRCSHA') != sha256(source) or header.get('OBJECT') != job['object']):
        raise ValueError('Stage 03 product and current stage 01 input do not match')
    qa = json.loads((directory/row['products']['qa']).read_text())
    parent = Path(qa['spectrum'])
    if header.get('PARFILE') != parent.name or sha256(parent) != qa['spectrum_sha']:
        raise ValueError('Stage 02 spectrum changed after wavelength calibration. Rerun stage 03.')
    if sha256(qa['lamp']) != qa['lamp_sha']:
        raise ValueError('Comparison lamp changed after wavelength calibration. Rerun stage 03.')
    exptime = float(header['EXPTIME'])
    if not np.isfinite(exptime) or exptime <= 0:
        raise ValueError('Exposure time must be positive')
    original = fits.getheader(source)
    try:
        date_obs, mjd = observation_time(original, PreprocessConfig())
    except (ValueError, TypeError):
        date_obs, mjd = original.get('DATE-OBS'), None
    airmass = original.get('AIRMASS')
    try:
        airmass = float(airmass)
        if not np.isfinite(airmass) or airmass < 1:
            airmass = None
    except (ValueError, TypeError):
        airmass = None
    good = (np.isfinite(table['WAVE']) & np.isfinite(table['NET_COUNTS'])
            & (table['WAVE_HI'] > table['WAVE_LO']) & (table['COVERAGE'] >= .95)
            & ((table['DQ'] & int(DQ.LOW_COVERAGE | DQ.BACKGROUND_FAILED)) == 0))
    if sha256(path) != wave_sha:
        raise ValueError('Stage 03 input changed while reading')
    return dict(date=day, date_obs=date_obs, mjd=mjd, obj=job['object'], role=job['role'],
                path=path, source=source, stem=source.stem, header=header, table=table,
                good=good, airmass=airmass, setup=instrument_key(original), sha=wave_sha)


def standard_groups(exposures, selector, registered, coadd, excluded):
    standards = [exp for exp in exposures if exp['role'] == 'standard']
    if not standards:
        raise ValueError('No standard exposure has a usable stage 03 product. Check the standard role and stage 03 results.')
    available = ', '.join(sorted({exp['obj'] for exp in standards}))
    if selector:
        token = selector.strip().casefold()
        standards = [exp for exp in standards if token in
                     (exp['obj'].casefold(), exp['stem'].casefold(), exp['path'].name.casefold())]
    elif registered is not None:
        standards = [exp for exp in standards if exp['obj'].casefold() in registered]
    if not standards:
        if selector:
            raise ValueError(f'Standard {selector!r} did not match a usable stage 03 standard. Available: {available}')
        raise ValueError(f'No reference registered for stage 03 standards: {available}. Set flux.standards or supply a reference.')

    automatic = not selector and registered is not None
    groups = {}
    for exp in standards:
        key = (exp['obj'].casefold(), exp['setup'])
        if automatic and not coadd:
            key += (exp['path'],)
        groups.setdefault(key, []).append(exp)
    if not automatic and (len(groups) != 1 or (not coadd and len(standards) != 1)):
        names = ', '.join(exp['path'].name for exp in standards)
        raise ValueError(f'Select a compatible standard OBJECT or exposure with --standard. Matches: {names}')
    members = [[exp for exp in group if not coadd or exp['path'].name.casefold() not in excluded]
               for group in groups.values()]
    if not any(members):
        raise ValueError('All selected standard exposures were excluded from coaddition')
    return [group for group in members if group]


def standard_match(standards, targets):
    """Compare the accepted standard exposures with the same-setup targets."""
    matches = [exp for exp in targets if exp['setup'] == standards[0]['setup']]
    differences = {}
    for field, name, scale in [('mjd', 'time_minutes', 1440.0), ('airmass', 'airmass', 1.0)]:
        samples = [(exp[field], exp['header']['EXPTIME']) for exp in standards
                   if exp[field] is not None and np.isfinite(exp[field])]
        target_values = [exp[field] for exp in matches if exp[field] is not None and np.isfinite(exp[field])]
        if samples and target_values:
            values, weights = zip(*samples)
            center = np.average(values, weights=weights)
            differences[name] = float(np.median(abs(np.asarray(target_values)-center))*scale)
        else:
            differences[name] = None
    parts = [differences[name]/scale for name, scale in [('time_minutes', 60.0), ('airmass', 0.1)]
             if differences[name] is not None]
    return dict(object=standards[0]['obj'], exposures=[exp['path'].name for exp in standards],
                compatible_targets=len(matches), available_metrics=len(parts),
                score=sum(parts) if parts else None, **differences)


def standard_calibration(standards, reference, exclude_wave_bit2, ratio_limit, *, mask_object=None):
    band_sets = []
    rejected_pixels = {}
    for exp in standards:
        table = exp['table']
        masks = spectral_masks(table, mask_object or exp['obj'])
        keep = exp['good'] & ~np.logical_or.reduce(list(masks.values()))
        keep[exp['spikes']] = False
        if exclude_wave_bit2:
            keep &= (table['WAVE_DQ'] & 2) == 0
        band_sets.append(measure_bands(exp, keep, reference))
        rejected_pixels[exp['path'].name] = table['PIXEL'][~keep].tolist()
    names = [exp['path'].name for exp in standards]
    try:
        members, checks = select_standard_members(band_sets, ratio_limit)
    except ValueError as exc:
        exc.add_note(f'Candidate exposure order: {names}')
        raise
    accepted = [standards[i] for i in members]
    diagnostics = dict(
        ratio_limit=ratio_limit,
        exposures=[dict(file=name, used=i in members, n_bands=len(band_sets[i]))
                   for i, name in enumerate(names)],
        comparisons=[dict(row, first=names[row['first']], second=names[row['second']]) for row in checks],
    )
    bands = combine_bands([band_sets[i] for i in members], [exp['header']['EXPTIME'] for exp in accepted])
    return accepted, bands, rejected_pixels, diagnostics


def effective_airmass(exposures):
    if any(exp['airmass'] is None for exp in exposures):
        return None
    return float(np.average([exp['airmass'] for exp in exposures],
                            weights=[exp['header']['EXPTIME'] for exp in exposures]))


def _standard_response(standards, cfg, registered, parent, exclude_wave_bit2, ratio_limit):
    standard = standards[0]
    ref_cfg = registered.get(standard['obj'].casefold(), {})
    ref_name = cfg.get('reference') or ref_cfg.get('path')
    if not ref_name:
        raise ValueError(f'Specify the reference file for {standard["obj"]}')
    reference = (parent/Path(ref_name).expanduser()).resolve()
    fmt = cfg.get('reference_format') or (ref_cfg.get('format') if not cfg.get('reference') else None)
    fmt = fmt or ('calspec' if reference.suffix.lower() in ('.fits','.fit') else 'eso')
    readers = {'calspec': read_calspec, 'eso': read_eso, 'iraf_ab': read_iraf_ab}
    if fmt not in readers:
        raise ValueError(f'Reference format must be one of {list(readers)}')
    if not reference.is_file():
        raise ValueError(f'Reference file not found: {reference}')
    if fmt == 'calspec':
        identity = str(fits.getheader(reference).get('TARGETID','')).replace(' ','').casefold()
        expected = str(ref_cfg.get('target_id',standard['obj'])).replace(' ','').casefold()
        if identity and identity != expected:
            raise ValueError(f'CALSPEC TARGETID {identity!r} differs from configured {expected!r}')
    reference_sha = sha256(reference)
    reference_data = readers[fmt](reference)
    standards, bands, rejected_pixels, checks = standard_calibration(
        standards, reference_data, exclude_wave_bit2, ratio_limit, mask_object=ref_cfg.get('mask_object'))
    fits_by_degree = {}
    for trial_degree in DEGREES:
        if len(bands) < trial_degree+3:
            continue
        model, predicted = validate_bands(bands, trial_degree)
        fitted = {b.start: b.recovery(model) for b in bands}
        fits_by_degree[trial_degree] = Candidate(trial_degree,model,fitted,predicted)
    if not fits_by_degree:
        raise ValueError(f'Only {len(bands)} bands survive the masks. Need at least 8 for degree 5.')
    common = set.intersection(*(set(c.predicted) for c in fits_by_degree.values()))
    for candidate in fits_by_degree.values():
        candidate.predicted = {k:v for k,v in candidate.predicted.items() if k in common}
    if sha256(reference) != reference_sha:
        raise ValueError('Reference changed while building the response')
    return standards, bands, rejected_pixels, checks, reference, fmt, reference_sha, fits_by_degree


def _flag_spikes(exposures, setup):
    # Use all exposures of this setup to find recurring detector pixels even
    # when the caller selects a subset of objects for calibration.
    candidates = []
    for exp in exposures:
        if exp['setup'] != setup:
            continue
        candidates.extend(inspect_spikes(exp))
        exp.pop('frame', None)
        exp.pop('baseline', None)
    classify(candidates)
    for exp in exposures:
        if exp['setup'] != setup:
            continue
        exp['spikes'] = [r['pixel'] for r in candidates if r['exposure'] == exp['stem']
                         and r['kind'] in ('fixed pixel', 'transient candidate')]


def prepare_flux(date, objects=None, *, settings_path=DEFAULT_SETTINGS, output_dir=None, wave_dir=None, options=None):
    plan = plan_night(date, settings_path=settings_path)
    settings, parent, _ = load_settings(settings_path, date=plan.date)
    night = {normalize_date(d): v for d,v in settings.get('observations', {}).items()}.get(plan.date, {})
    cfg = _merge(_merge(settings.get('flux', {}), night.get('flux', {})), options or {})
    allowed = {'degree', 'standard', 'reference', 'reference_format', 'standards', 'exclude_wave_bit2',
               'coadd', 'coadd_exclude', 'standard_ratio_limit'}
    if set(cfg)-allowed:
        raise ValueError(f'Unknown flux settings: {sorted(set(cfg)-allowed)}')
    degree = cfg.get('degree', DEFAULT_DEGREE)
    if degree not in DEGREES:
        raise ValueError('Choose a response degree of 5, 6, or 7')
    exclude_wave_bit2 = cfg.get('exclude_wave_bit2', False)
    coadd = cfg.get('coadd', True)
    excluded = cfg.get('coadd_exclude', [])
    if not isinstance(excluded, list) or not all(isinstance(name, str) for name in excluded):
        raise ValueError('coadd_exclude must list stage 03 FITS filenames')
    coadd_exclude = {name.casefold() for name in excluded}
    ratio_limit = float(cfg.get('standard_ratio_limit', 1.5))
    if not np.isfinite(ratio_limit) or ratio_limit <= 1:
        raise ValueError('standard_ratio_limit must be finite and greater than one')
    registered = {key.casefold(): spec for key,spec in cfg.get('standards', {}).items()}
    requested = {name.strip().casefold() for name in ([objects] if isinstance(objects,str) else objects or [])}
    known = {job['object'].casefold() for job in plan.jobs}
    if requested-known:
        raise ValueError(f'Objects not found: {sorted(requested-known)}')
    if wave_dir:
        wave_dir = Path(wave_dir).expanduser().resolve()
        if wave_dir.name == '03_wavelength':
            wave_root = wave_dir.parent
        else:
            wave_root = wave_dir
        legacy_dir = wave_dir
    else:
        wave_root = plan.output_dir
        legacy_dir = wave_root/'wavelength'
    current_dir = wave_root/'03_wavelength'
    current = latest_wavelength(wave_root/'records'/'03_wavelength')
    legacy = latest_wavelength(legacy_dir)
    exposures, unavailable = [], []
    for job in plan.jobs:
        directory, latest = (current_dir, current) if Path(job['input']).stem in current else (legacy_dir, legacy)
        try:
            exposures.append(read_exposure(job, directory, latest, plan.date))
        except _MISSING as exc:
            if not requested or job['object'].casefold() in requested:
                unavailable.append(dict(object=job['object'], source=job['input'], status='skipped', reason=str(exc)))
    selector = cfg.get('standard')
    automatic = not selector and not cfg.get('reference')
    groups = standard_groups(exposures, selector, None if cfg.get('reference') else registered,
                             coadd, coadd_exclude)
    selected = [exp for exp in exposures if not requested or exp['obj'].casefold() in requested]
    if automatic and requested and not selected and len(groups) > 1:
        error = ValueError('No usable stage 03 spectra for the requested targets. Check stage 03 and the night log.')
        for row in unavailable:
            error.add_note(f"{Path(row['source']).name}: {row['reason']}")
        raise error
    targets = [exp for exp in selected if exp['role'] == 'science'] or (selected if requested else [])
    if automatic and targets:
        groups = [group for group in groups if any(exp['setup'] == group[0]['setup'] for exp in targets)]
        if not groups:
            raise ValueError('No usable standard has the same instrument setup as the selected targets.')

    evaluated, diagnostics, flagged_setups = [], [], set()
    for members in groups:
        setup = members[0]['setup']
        if setup not in flagged_setups:
            _flag_spikes(exposures, setup)
            flagged_setups.add(setup)
        try:
            solution = _standard_response(members, cfg, registered, parent, exclude_wave_bit2, ratio_limit)
        except _MISSING as exc:
            if not automatic:
                raise
            diagnostics.append(dict(object=members[0]['obj'], exposures=[exp['path'].name for exp in members],
                                    status='rejected', reason=str(exc)))
            continue
        match = standard_match(solution[0], targets)
        match.update(status='candidate', degrees=list(solution[-1]))
        diagnostics.append(match)
        rank = (degree not in match['degrees'], -match['compatible_targets'], -match['available_metrics'],
                match['score'] if match['score'] is not None else float('inf'))
        evaluated.append((rank, match, solution))
    if not evaluated:
        error = ValueError('No registered standard could produce a response. See the candidate details in the log.')
        for item in diagnostics:
            error.add_note(f"{', '.join(item['exposures'])}: {item['reason']}")
        raise error

    evaluated.sort(key=lambda item: item[0])
    rank, match, solution = evaluated[0]
    if len(evaluated) > 1 and match['score'] is None and evaluated[1][0] == rank:
        names = ', '.join(sorted({item[1]['object'] for item in evaluated}))
        raise ValueError(f'No observation time or airmass available to compare standards: {names}. Use --standard.')
    match['status'] = 'selected'
    standards, bands, rejected_pixels, checks, reference, fmt, reference_sha, fits_by_degree = solution
    checks['selection'] = dict(mode='automatic' if automatic else 'manual',
                               selected=match, candidates=diagnostics, requested_degree=degree)
    standard = standards[0]
    inputs = []
    for exp in selected:
        if exp['setup'] != standard['setup']:
            unavailable.append(dict(object=exp['obj'], source=str(exp['source']), status='skipped',
                                    reason='instrument configuration differs from selected standard'))
            continue
        inputs.append(exp)

    root, _ = nightly_output(plan.date, settings_path, output_dir)
    return FluxTrial(plan.date,plan.run_id,root,standard,inputs,reference,fmt,reference_sha,
                     bands, fits_by_degree, degree, exclude_wave_bit2, unavailable, rejected_pixels,
                     standards, checks, coadd, coadd_exclude)


def flux_arrays(exp, model, bands):
    table = exp['table']
    wave = table['WAVE']
    width = table['WAVE_HI']-table['WAVE_LO']
    support = ((wave >= model.domain[0]) & (wave <= model.domain[1]))
    valid = support & exp['good']
    response = np.full(len(wave), np.nan)
    response[support] = np.exp(model(wave[support]))
    factor = np.full(len(wave), np.nan)
    factor[valid] = 1/(exp['header']['EXPTIME']*width[valid]*response[valid])
    flags = np.zeros(len(wave), dtype=np.int16)
    flags[~support] |= FluxDQ.NO_RESPONSE
    flags[~exp['good']] |= FluxDQ.INPUT_BAD
    unknown_variance = ~np.isfinite(table['VAR']) | (table['VAR'] < 0)
    flags[unknown_variance] |= FluxDQ.VAR_UNKNOWN
    local = np.zeros(len(wave), dtype=bool)
    for band in bands:
        local |= (wave >= band.start) & (wave < band.start+band.width)
    flags[support & ~local] |= FluxDQ.BETWEEN_BANDS
    masks = spectral_masks(table, exp['obj'])
    for tag, bit in [('telluric', FluxDQ.TELLURIC), ('sky', FluxDQ.SKY), ('unidentified', FluxDQ.SHARED_FEATURE)]:
        flags[masks[tag]] |= bit
    flags[exp['spikes']] |= FluxDQ.SPIKE
    variance = np.where(unknown_variance, np.nan, table['VAR'])
    return table['NET_COUNTS']*factor, variance*factor**2, response, flags


def fluxed_name(exp):
    if exp['path'].name.endswith('_a_w.fits'):
        return exp['path'].stem+'_f.fits'
    return exp['stem']+'_a_w_f.fits'


def write_flux(path, exp, trial, candidate):
    flux, variance, response, dq = flux_arrays(exp, candidate.model, trial.bands)
    if not np.isfinite(flux).any():
        raise ValueError('No usable flux bins within the standard response')
    with fits.open(exp['path']) as hdus:
        columns = fits.ColDefs([
            fits.Column(name='FLUX', array=flux, format='D', unit=FLUX_UNIT),
            fits.Column(name='FLUX_VAR', array=variance, format='D', unit='erg2 s-2 cm-4 Angstrom-2'),
            fits.Column(name='RESPONSE', array=response, format='D', unit='count cm2 erg-1'),
            fits.Column(name='FLUX_DQ', array=dq, format='I'),
        ])
        native = hdus['SPECTRUM']
        hdus['SPECTRUM'] = fits.BinTableHDU.from_columns(native.columns+columns, header=native.header)
        hdus['SPECTRUM'].header['FLUXCOL'] = 'FLUX'
        hdr = hdus[0].header
        hdr['SPREDUCE'] = 'FLUXCAL'
        hdr['FLUXQA'] = 'PROVISIONAL'
        hdr['FLUXDEG'] = candidate.degree
        hdr['FLUXRUN'] = trial.run_id
        hdr['FLUXSTD'] = trial.standard['path'].name
        hdr['NSTDFIT'] = (len(trial.standards), 'Number of standard exposures in response')
        hdr['FLUXPAR'] = exp['path'].name
        hdr['EXTCORR'] = False
        hdr['TELCORR'] = False
        if exp['airmass'] is not None:
            hdr['AIRMASS'] = exp['airmass']
        hdr.add_history('Response includes the atmosphere of the selected standard observations.')
        hdr.add_history('FLUX_VAR propagates input variance only. WAVE_GRID retains stage 03 counts.')
        hdus.append(fits.BinTableHDU.from_columns([
            fits.Column(name='VALUE', format='I', array=[int(bit) for bit in FluxDQ]),
            fits.Column(name='NAME', format='32A', array=[bit.name for bit in FluxDQ]),
        ], name='FLUXDQDEF'))
        hdus.writeto(path, checksum=True)


def write_flux_text(path, day):
    """Export wavelength and flux density for consumers of two-column spectra."""
    with fits.open(path) as hdus:
        header = hdus[0].header
        obj = safe_name(header['OBJECT'])
        stem = path.stem.removesuffix('_a_w_f')
        if stem == obj+'_d':
            stem = obj
        elif stem != obj and not stem.startswith(obj+'_'):
            stem = f'{obj}_{stem}'
        # Suppress binary round-off tails in summed fractional exposure times.
        seconds = seconds_label(Decimal(f"{float(header['EXPTIME']):.15g}"))
        output = path.with_name(f'{day}_{stem}_{seconds}s.txt')
        table = hdus['SPECTRUM'].data
        wave, flux = table['WAVE'], table['FLUX']
        valid = np.isfinite(wave) & np.isfinite(flux)
        samples = np.column_stack((wave[valid], flux[valid]))
        ordered = samples[np.argsort(samples[:, 0], kind='stable')]
        with output.open('x', encoding='ascii') as stream:
            np.savetxt(stream, ordered, fmt='%.16e', delimiter='\t')
    return output


def apply_flux(trial, degree=None):
    degree = trial.degree if degree is None else degree
    if degree not in trial.candidates:
        raise ValueError(f'Degree {degree} unavailable. Valid choices: {sorted(trial.candidates)}')
    if (any(sha256(exp['path']) != exp['sha'] for exp in trial.standards)
            or sha256(trial.reference) != trial.reference_sha):
        raise ValueError('Standard spectrum or reference changed. Rebuild the response before saving.')
    candidate = trial.candidates[degree]
    results = list(trial.unavailable)
    summary = candidate.summary()
    airmass = effective_airmass(trial.standards)
    standard_paths = {str(exp['path']) for exp in trial.standards}
    with product_update(trial.root) as transaction:
        stage = transaction/trial.output.relative_to(trial.root)
        stage.mkdir(parents=True,exist_ok=True)
        groups = {}
        for exp in trial.inputs:
            row = dict(object=exp['obj'], source=str(exp['path']), sha256=exp['sha'],
                       date_obs=exp['date_obs'], mjd=exp['mjd'], exptime=exp['header']['EXPTIME'], airmass=exp['airmass'])
            if exp['airmass'] is not None and airmass is not None:
                row['delta_airmass'] = exp['airmass']-airmass
            try:
                if sha256(exp['path']) != exp['sha']:
                    raise ValueError('Stage 03 input changed')
                name = fluxed_name(exp)
                write_flux(stage/name, exp, trial, candidate)
                row.update(status='saved', product=str(trial.output/name))
                if (trial.coadd and exp['path'].name.casefold() not in trial.coadd_exclude
                        and (exp['role'] == 'science' or row['source'] in standard_paths)):
                    groups.setdefault((exp['obj'].casefold(), exp['role']), []).append(row)
            except _MISSING as exc:
                # Abort the save as a unit if a product is only partly written.
                if (stage/fluxed_name(exp)).exists():
                    raise
                row.update(status='failed', reason=str(exc))
            results.append(row)
        for group in groups.values():
            if len(group) < 2:
                continue
            obj = group[0]['object']
            name = safe_name(obj)+'_coadd_a_w_f.fits'
            output = stage/name
            parents = [row['product'] for row in group]
            row = dict(object=obj, source=parents[0], inputs=parents,
                       input_stage03_sha256=[w['sha256'] for w in group])
            try:
                if output.exists():
                    raise FileExistsError(f'Duplicate coadd name: {name}')
                grid, diagnostics = write_coadd(output, [stage/Path(p).name for p in parents],
                                                trial.run_id, candidate.model.domain)
                row.update(status='coadded', product=str(trial.output/name),
                           grid=grid, per_exposure=diagnostics)
            except ValueError as exc:
                if output.exists():
                    raise
                row.update(status='skipped', reason=str(exc))
            results.append(row)
        for row in results:
            if row['status'] in ('saved', 'coadded'):
                text_path = write_flux_text(stage/Path(row['product']).name, trial.day)
                row['text_product'] = str(trial.output/text_path.name)
        record = dict(date=trial.day, run_id=trial.run_id, standard=str(trial.standard['path']),
                      standard_sha=trial.standard['sha'], standard_airmass=airmass,
                      standard_members=[dict(path=str(exp['path']), sha256=exp['sha'],
                                             exptime=exp['header']['EXPTIME'], airmass=exp['airmass'],
                                             date_obs=exp['date_obs'], mjd=exp['mjd'])
                                        for exp in trial.standards],
                      standard_checks=trial.standard_checks, coadd=trial.coadd,
                      coadd_exclude=sorted(trial.coadd_exclude),
                      standard_date_obs=trial.standard['date_obs'],
                      reference=str(trial.reference), reference_format=trial.reference_format,
                      reference_sha=trial.reference_sha, response_basis='exp(Chebyshev)',
                      coefficients=candidate.model.coef.tolist(), domain=candidate.model.domain.tolist(),
                      exclude_wave_bit2=trial.exclude_wave_bit2, atmospheric_extinction=False, telluric=False,
                      status='PROVISIONAL', comparison_figure=str(trial.figure),
                      masked_standard_pixels=trial.masked_standard_pixels, results=results, **summary)
        records = transaction/trial.records_dir.relative_to(trial.root)
        records.mkdir(parents=True, exist_ok=True)
        (records/f'flux_run_{trial.run_id}.json').write_text(
            json.dumps(record, indent=2, ensure_ascii=False, allow_nan=False)+'\n')
    return results
