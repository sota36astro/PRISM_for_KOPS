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
    output: Path
    jobs: list
    lamps: list
    cfg: WaveConfig
    references: list
    reference_sha: str
    run_id: str
    publish_root: Path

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
    for file in sorted(plan.output_dir.glob('extraction_run_*.json'), key=lambda p: p.stat().st_mtime_ns):
        manifest = json.loads(file.read_text())
        if manifest['plan']['date'] == plan.date:
            latest.update({row['input']: row for row in manifest['results']})
    jobs = []
    for j in plan.jobs:
        src = Path(j['input'])
        status = latest.get(str(src), {})
        recorded = (status.get('products') or {}).get('spectrum')
        canonical = extraction_path(plan.output_dir, src.stem)
        # A missing product from a new run must not resurrect an older extraction.
        allow_legacy = not recorded or Path(recorded).name != canonical.name
        path = extraction_path(plan.output_dir, src.stem, allow_legacy=allow_legacy)
        eligible = status.get('status', 'saved') == 'saved' and path.is_file()
        jobs.append(dict(source=src, spectrum=path, object=j['object'], role=j['role'],
                         ready=eligible, prior_status=status.get('status', 'no_manifest')))
    from .reduction_log import nightly_output
    directory, _ = nightly_output(plan.date, settings_path, output_dir or plan.output_dir/'wavelength')
    root = plan.output_dir if output_dir is None else directory
    return WaveNight(plan.date, directory, jobs, lamps, cfg, references, reference_sha, plan.run_id, root)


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
        qa = json.loads(spec.with_name(source.stem+'_qa.json').read_text())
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
    products = dict(lines=stem+'_lines.csv', qa=stem+'_qa.json')
    if arrays is not None:
        products['spectrum'] = extraction_path(night.output, job['source'].stem).stem+'_w.fits'
    if arrays is None:
        # Keep a previous successful spectrum and its provenance together.
        products = {k: f'failed/{night.run_id}/{v}' for k, v in products.items()}
    if make_plot:
        figure_dir = night.figure_dir if arrays is not None else night.figure_dir/'failed'/night.run_id
        figure_path = figure_dir/(stem+'.png')
        products['diagnostic'] = str(figure_path.relative_to(night.output, walk_up=True))
    with product_update(night.publish_root) as transaction:
        stage = transaction/night.output.relative_to(night.publish_root)
        (stage/products['lines']).parent.mkdir(parents=True, exist_ok=True)
        with (stage/products['lines']).open('w', newline='') as f:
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
                hdus.writeto(stage/products['spectrum'], checksum=True)
        if make_plot:
            import matplotlib.pyplot as plt
            fig = wave_figure(arc, rows, arrays, f"{job['object']}   {job['source'].name}   {report['state']}", report=report)
            try:
                staged_figure = transaction/figure_path.relative_to(night.publish_root)
                staged_figure.parent.mkdir(parents=True, exist_ok=True)
                fig.savefig(staged_figure, dpi=130)
            finally:
                plt.close(fig)
        (stage/products['qa']).write_text(json.dumps(report | {'products': products}, indent=2, allow_nan=False))
    return products


def run_wave(night, *, make_plot=True, console=None):
    results = []
    jobs = console.stage('比較灯の抽出・波長校正')(night.jobs) if console else night.jobs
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
            label = {'saved':'波長校正・保存', 'skipped':'対象外（02未完了）','failed':'校正失敗'}[row['status']]
            console.say(f"  {job['source'].name}  {label}")
    with product_update(night.output) as stage:
        (stage/f'wave_run_{night.run_id}.json').write_text(json.dumps(results, indent=2, ensure_ascii=False))
    return results
