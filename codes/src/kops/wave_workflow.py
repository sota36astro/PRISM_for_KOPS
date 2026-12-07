"""Night selection, shared CLI/notebook calibration, and native FITS products."""
import csv
from dataclasses import asdict, dataclass
from fnmatch import fnmatchcase
import json
from pathlib import Path

import numpy as np
from astropy.io import fits

from .dark import PreprocessConfig, detector_settings
from .extraction import ExtractionConfig, Trace, extract_spectrum
from .io import load_dark_subtracted, sha256
from .observations import DEFAULT_SETTINGS, _merge_objects, load_settings, normalize_date, plan_night
from .products import extraction_path, product_update
from .wavelength import WaveConfig, measure_lines, read_lines, solve_lines, wave_figure
from .wave_grid import wavelength_grid


@dataclass
class WaveNight:
    day: str
    jobs: list
    lamps: list
    cfg: WaveConfig
    references: list
    reference_sha: str
    run_id: str
    publish_root: Path

    @property
    def output(self):
        return self.publish_root/'03_wavelength'

    @property
    def records_dir(self):
        return self.publish_root/'records'/'03_wavelength'

    @property
    def figure_dir(self):
        return self.publish_root/'figures'/'03_wavelength'


def prepare_wave(date, objects=None, *, settings_path=DEFAULT_SETTINGS, output_dir=None, options=None):
    plan = plan_night(date, objects, settings_path=settings_path)
    settings, parent, _ = load_settings(settings_path, date=plan.date)
    night = {normalize_date(k): v for k, v in settings.get('observations', {}).items()}.get(plan.date, {})
    cfg = WaveConfig(**(settings.get('wavelength', {}) | night.get('wavelength', {}) | (options or {})))
    cfg.validate()
    cfg.line_list = str((parent/Path(cfg.line_list).expanduser()).resolve())
    reference_sha = sha256(cfg.line_list)
    references = read_lines(cfg.line_list)
    profiles = _merge_objects(settings.get('objects', {}), night.get('objects', {}))
    lamps = []
    for row in plan.ignored:
        if row.get('role') != 'lamp' or row['object'].casefold() != cfg.lamp_object.casefold():
            continue
        path = Path(row['input'])
        if cfg.lamp_file and path.name != cfg.lamp_file:
            continue
        if profiles.get(row['object'].casefold(), {}).get('exclude'):
            continue
        if not any(fnmatchcase(path.name, p) for p in night.get('exclude_files', [])):
            lamps.append(path)
    # A later failed extraction supersedes an older FITS of the same name.
    latest = {}
    manifests = [*plan.output_dir.glob('extraction_run_*.json'), *plan.records_dir.glob('extraction_run_*.json')]
    for file in sorted(manifests, key=lambda p: (p.stat().st_mtime_ns, p.name)):
        manifest = json.loads(file.read_text())
        if manifest['plan']['date'] == plan.date:
            latest.update({row['input']: row for row in manifest['results']})
    jobs = []
    for j in plan.jobs:
        src = Path(j['input'])
        status = latest.get(str(src), {})
        recorded = (status.get('products') or {}).get('spectrum')
        canonical = extraction_path(plan.spectrum_dir, src.stem)
        legacy = extraction_path(plan.output_dir, src.stem, allow_legacy=True)
        # A missing product from a new run must not resurrect an older extraction.
        candidates = (canonical, legacy)
        path = next((p for p in candidates if str(p) == recorded), None)
        if path is None:
            path = canonical if canonical.exists() or recorded else legacy
        qa = plan.records_dir if path.parent == plan.spectrum_dir else path.parent
        eligible = status.get('status', 'saved') == 'saved' and path.is_file()
        jobs.append(dict(source=src, spectrum=path, qa=qa/(src.stem+'_qa.json'), object=j['object'], role=j['role'],
                         ready=eligible, prior_status=status.get('status', 'no_manifest')))
    from .reduction_log import nightly_output
    root, _ = nightly_output(plan.date, settings_path, output_dir)
    return WaveNight(plan.date, jobs, lamps, cfg, references, reference_sha, plan.run_id, root)


def select_lamp(source, lamps):
    target = fits.getheader(source)
    keys = ('NAXIS1','NAXIS2','DISPAXIS','GRATING','GRISM','FILTER','SLIT','CENWAVE')
    detector = PreprocessConfig()
    candidates = []
    for path in lamps:
        h = fits.getheader(path)
        if detector_settings(h, detector) != detector_settings(target, detector):
            continue
        if all(h.get(k) == target.get(k) for k in keys):
            dt = abs(float(h.get('MJD', np.nan))-float(target.get('MJD', np.nan)))
            candidates.append((dt, path))
    if not candidates:
        raise ValueError('No compatible accepted comparison lamp; inspect lamp_object, lamp_file and stage 01')
    if len(candidates) > 1:
        if not all(np.isfinite(dt) for dt, _ in candidates):
            raise ValueError('Missing lamp/target MJD; select wavelength.lamp_file')
        candidates.sort()
        if candidates[0][0] == candidates[1][0]:
            raise ValueError('Equidistant comparison lamps; select wavelength.lamp_file')
    return candidates[0][1]


def evaluate(night, job):
    """Return an in-memory preview. Failed line fits retain the measured arc for inspection."""
    if not job['ready']:
        raise ValueError('No successful stage 02 extraction for this exposure')
    source, spec = job['source'], job['spectrum']
    lamp = select_lamp(source, night.lamps)
    with fits.open(spec) as hdus:
        header = hdus[0].header
        if (header['SPREDUCE'] != 'EXTRACT1D' or header['SRCSHA'] != sha256(source)
                or Path(header['SRCFILE']).name != source.name or header['OBJECT'] != job['object']):
            raise ValueError('Stage 02 product does not match the current stage 01 input')
        qa = json.loads(job['qa'].read_text())
        if qa['metadata']['source_sha256'] != header['SRCSHA']:
            raise ValueError('Stage 02 provenance does not match its spectrum')
        axis = qa['metadata']['dispersion_axis_fits']
        frame = load_dark_subtracted(lamp, dispersion_axis=axis)
        shape = frame.data.shape
        table = hdus['SPECTRUM'].data
        if not np.array_equal(table['PIXEL'], np.arange(shape[1])):
            raise ValueError('Stage 02 and lamp pixel grids differ')
        trace = Trace(table['TRACE_Y'].copy(), shape, 'stage02', (0, shape[1]))
        config = ExtractionConfig(aperture_width=header['APWIDTH'], background_subtract=False)
        arc = extract_spectrum(frame, trace, config).net_counts
    rows = measure_lines(arc, night.references, night.cfg)
    report = dict(date=night.day, object=job['object'], spectrum=str(spec), spectrum_sha=sha256(spec),
                  lamp=str(lamp), lamp_sha=sha256(lamp), reference_sha=night.reference_sha,
                  config=asdict(night.cfg), run_id=night.run_id, state='FAILED')
    arrays = None
    try:
        arrays, quality = solve_lines(rows, len(arc), night.cfg)
        report.update(quality)
    except ValueError as exc:
        report['error'] = str(exc)
    return arc, rows, arrays, report


def save_wave(night, job, result, make_plot):
    arc, rows, arrays, report = result
    stem = job['source'].stem+'_wave'
    record_dir = night.records_dir if arrays is not None else night.records_dir/'failed'/night.run_id
    paths = dict(lines=record_dir/(stem+'_lines.csv'), qa=record_dir/(stem+'_qa.json'))
    if arrays is not None:
        paths['spectrum'] = night.output/(job['source'].stem+'_a_w.fits')
    if make_plot:
        figure_dir = night.figure_dir if arrays is not None else night.figure_dir/'failed'/night.run_id
        figure_path = figure_dir/(stem+'.png')
        paths['diagnostic'] = figure_path
    products = {key: str(path.relative_to(night.output, walk_up=True)) for key, path in paths.items()}
    with product_update(night.publish_root) as transaction:
        staged = {key: transaction/path.relative_to(night.publish_root) for key, path in paths.items()}
        for path in staged.values():
            path.parent.mkdir(parents=True, exist_ok=True)
        with staged['lines'].open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        if arrays is not None:
            with fits.open(job['spectrum']) as hdus:
                if sha256(job['spectrum']) != report['spectrum_sha']:
                    raise ValueError('Stage 02 changed during calibration')
                old = hdus['SPECTRUM']
                cols = []
                for name, data in arrays.items():
                    unit = dict(DISPERSION='Angstrom/pixel', MODEL_DIFF='pixel', WAVE_DQ=None).get(name, 'Angstrom')
                    cols.append(fits.Column(name=name, array=data, format='I' if name=='WAVE_DQ' else 'D', unit=unit))
                hdus['SPECTRUM'] = fits.BinTableHDU.from_columns(old.columns+fits.ColDefs(cols), header=old.header)
                hdr = hdus[0].header
                hdr['SPREDUCE'] = 'WAVECAL'
                hdr['WAVEMED'] = 'AIR'
                hdr['WAVEQA'] = report['state']
                hdr['WAVERMS'] = (report['fit_rms_px'], 'Fit RMS in native pixels')
                hdr['ARCFILE'] = Path(report['lamp']).name
                hdr['PARFILE'] = job['spectrum'].name
                hdr.add_history('WAVE_DQ: 1 outside support, 2 model difference >0.5 px,')
                hdr.add_history('4 interval lacks a passing held-out check. WAVE in air Angstrom.')
                if night.cfg.grid_step_A is not None:
                    hdus.append(wavelength_grid(hdus['SPECTRUM'], night.cfg.grid_step_A))
                hdus.writeto(staged['spectrum'], checksum=True)
        if make_plot:
            import matplotlib.pyplot as plt
            fig = wave_figure(arc, rows, arrays, f"{job['object']}   {job['source'].name}   {report['state']}", report=report)
            try:
                fig.savefig(staged['diagnostic'], dpi=130)
            finally:
                plt.close(fig)
        staged['qa'].write_text(json.dumps(report | {'products': products}, indent=2, allow_nan=False))
    return products


def run_wave(night, *, make_plot=True, console=None):
    results = []
    jobs = console.stage('Extracting lamp spectra and calibrating wavelengths')(night.jobs) if console else night.jobs
    for job in jobs:
        row = dict(input=str(job['spectrum']), object=job['object'], products={})
        if not job['ready']:
            row.update(status='skipped', reason='02: '+job['prior_status'])
        else:
            try:
                result = evaluate(night, job)
                report = result[-1]
                row['products'] = save_wave(night, job, result, make_plot)
                if result[2] is None:
                    row.update(status='failed', reason=report['error'])
                else:
                    row.update(status='saved', rms_px=report['fit_rms_px'], checks=report['check_lines'])
            except (OSError, ValueError, KeyError, TypeError) as exc:
                row.update(status='failed', reason=str(exc))
        results.append(row)
        if console:
            print(row)
            label = {'saved': 'Calibrated and saved', 'skipped': 'Skipped (no stage 02 spectrum)',
                     'failed': 'Calibration failed'}[row['status']]
            console.say(f"  {job['source'].name}  {label}")
    with product_update(night.publish_root) as stage:
        records = stage/night.records_dir.relative_to(night.publish_root)
        records.mkdir(parents=True)
        (records/f'wave_run_{night.run_id}.json').write_text(json.dumps(results, indent=2, ensure_ascii=False))
    return results
