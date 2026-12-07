"""Night selection, shared workdir and batch failure isolation."""
from pathlib import Path
import json

from astropy.io import fits
import numpy as np
import pytest
import yaml

from kops.cli import main
from kops.io import sha256
from kops.observations import ExtractionBatch, normalize_date, plan_night, run_night
from kops.workflow import ExtractionSession


@pytest.mark.parametrize('value', ['261130', 261130, '20261130', '2026-11-30'])
def test_date_formats(value):
    assert normalize_date(value) == '261130'


@pytest.mark.parametrize('value', ['261131', '260229', '../261130', '30-11-2026', '19991130'])
def test_invalid_dates(value):
    with pytest.raises(ValueError):
        normalize_date(value)


def image(path, name, *, processed=True, axis=1, kind=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    data = np.full((61, 16), 5.)
    data[29:32] += 20
    header = fits.Header(dict(OBJECT=name, DATE='2026-12-01', EXPTIME=900))
    if processed:
        header['SPREDUCE'] = 'DARKSUB'
    if axis is not None:
        header['DISPAXIS'] = axis
    if kind:
        header['OBSTYPE'] = kind
    fits.writeto(path, data, header)
    return path


@pytest.fixture
def layout(tmp_path):
    codes = tmp_path/'codes'
    codes.mkdir()
    data = tmp_path/'data/261130'
    image(data/'A_d1.fits', 'A')
    image(data/'A_d2.fits', 'A')
    image(data/'HR718_d1.fits', 'HR718')
    image(data/'HeAr_d.fits', 'HeAr', kind='ARC')
    image(data/'raw.fits', 'A', processed=False)
    config = dict(data_root='../data', work_root='../workdir',
        defaults=dict(trace=dict(mode='fixed', initial_center=30),
                      extraction=dict(background_subtract=False)),
        objects={'HR718': {'role': 'standard'}})
    settings = codes/'pipeline.yaml'
    settings.write_text(yaml.safe_dump(config))
    return tmp_path, settings, data


def test_all_objects_headers_and_arbitrary_working_directory(layout, monkeypatch):
    root, settings, data = layout
    monkeypatch.chdir('/')
    plan = plan_night('261130', settings_path=settings)
    assert [job['object'] for job in plan.jobs] == ['A', 'A', 'HR718']
    assert plan.jobs[-1]['role'] == 'standard'
    assert plan.output_dir == root/'workdir/261130'
    assert {row['reason'] for row in plan.ignored} == {
        'not_dark_subtracted_2d', 'calibration_requires_explicit_configuration'}
    assert not plan.output_dir.exists()


def test_select_one_or_multiple_and_reject_unknown(layout):
    root, settings, data = layout
    assert len(plan_night('261130', 'a', settings_path=settings).jobs) == 2
    assert len(plan_night('261130', ['a', 'hr718'], settings_path=settings).jobs) == 3
    with pytest.raises(ValueError, match='Objects not found: typo'):
        plan_night('261130', ['A', 'typo'], settings_path=settings)
    assert not (root/'workdir').exists()


def test_local_settings_and_workdir_dark_product_priority(layout):
    root, settings, data = layout
    work = root/'workdir/261130'
    preferred = image(work/'A_d1.fits', 'A')
    settings.with_name('pipeline.local.yaml').write_text(yaml.safe_dump({
        'observations': {'261130': {'exclude_files': ['A_d2.fits']}}}))
    plan = plan_night('261130', settings_path=settings)
    jobs = [job for job in plan.jobs if job['object'] == 'A']
    assert len(jobs) == 1 and jobs[0]['input'] == str(preferred)
    assert {row['reason'] for row in plan.ignored} >= {
        'excluded_by_settings', 'shadowed_by_earlier_input_directory'}
    # Dark-subtracted input and output can share workdir while raw data stay protected.
    batch = run_night(plan, make_plot=False)
    assert all(record.error is None for record in batch.records)
    assert (work/'02_extract'/'A_d1_a.fits').exists()
    assert preferred.exists()


def test_batch_continues_after_load_failure_and_preserves_existing_outputs(layout):
    root, settings, data = layout
    bad = image(data/'broken.fits', 'broken', axis=None)
    before = {path: sha256(path) for path in data.glob('*.fits')}
    plan = plan_night('261130', settings_path=settings)
    batch = run_night(plan, make_plot=False)
    records = batch.summary()
    assert sum(row['status'] == 'saved' for row in records) == 3
    failed = next(row for row in records if row['object'] == 'broken')
    assert failed['status'] == 'load_input_failed'
    assert not (plan.spectrum_dir/'broken_a.fits').exists()
    assert not (plan.output_dir/'A').exists()  # Every object shares the night directory.
    assert batch.manifest.parent == root/'workdir/261130/records/02_extract'
    report = json.loads(batch.manifest.read_text())
    assert len(report['results']) == 4
    assert all(sha256(path) == checksum for path, checksum in before.items())
    saved = plan.spectrum_dir/'A_d1_a.fits'
    again = run_night(plan_night('261130', settings_path=settings), make_plot=False)
    assert sum(r.status == 'saved' for r in again.records) == 3
    assert saved.is_file()
    assert again.save(make_plot=False).is_file()
    # Notebook stages compute the same numbers without writing.
    preview = ExtractionBatch(plan_night('261130', settings_path=settings))
    preview.load_inputs(); preview.fit_traces(); preview.extract_spectra()
    comparison = preview.compare_saved()
    assert comparison['same_as_saved_cli'] is True
    assert len(comparison['compared']) == 3 and comparison['failed_inputs'] == 1


def test_cli_date_list_and_multiple_objects(layout, capsys):
    root, settings, data = layout
    assert main(['261130', '--settings', str(settings), '--objects', 'A', 'HR718', '--list']) == 0
    assert not (root/'workdir').exists()
    assert main(['261130', '--settings', str(settings), '--objects', 'HR718', '--no-plot']) == 0
    products = list((root/'workdir/261130/02_extract').glob('*_a.fits'))
    assert [path.name for path in products] == ['HR718_d1_a.fits']
    assert main(['261130', '--settings', str(settings), '--objects', 'typo']) == 2
    terminal = capsys.readouterr()
    assert 'Objects not found' not in terminal.out + terminal.err
    log = (root/'workdir/261130/KOPS_reduction_261130.log').read_text()
    assert 'Objects not found' in log and 'HR718_d1.fits' in log
    assert log.count('Exit code:') == 2 and 'Fitting spectral traces' in terminal.out
    assert 'Python:' in log and 'Python:' not in terminal.out + terminal.err


def test_cli_review_opens_the_requested_exposure(layout, monkeypatch):
    root, settings, _ = layout
    opened = []

    def show_figure(console, path, *, label):
        assert Path(path).is_file()
        opened.append((Path(path), label))

    monkeypatch.setattr('kops.reduction_log.ReductionConsole.show_figure', show_figure)
    status = main(['261130', '--settings', str(settings), '--objects', 'A', '--review', 'A_d2.fits'])
    assert status == 0
    assert opened == [(root/'workdir/261130/figures/02_extract/A_d2_diagnostics.png', 'Extraction plot')]


def test_output_cannot_enter_raw_tree(layout):
    root, settings, data = layout
    with pytest.raises(ValueError, match='read-only'):
        plan_night('261130', settings_path=settings, output_dir=data/'results')


def test_failed_retrace_invalidates_previous_extraction(layout):
    root, settings, data = layout
    job = plan_night('261130', 'A', settings_path=settings).jobs[0]
    session = ExtractionSession(job['configuration'])
    session.load_input(); session.fit_trace(); session.extract_spectrum()
    session.trace_config.initial_center = -1
    with pytest.raises(ValueError):
        session.fit_trace()
    assert session.trace is None and session.spectrum is None
    with pytest.raises(ValueError, match='successful extraction'):
        session.save(make_plot=False)


def test_saved_object_trace_replaces_inherited_trace_defaults(layout):
    root, settings, data = layout
    from kops.extraction import Trace
    trace = Trace(np.full(16, 30.), (61, 16), 'fixed', (0, 16))
    reference = settings.parent/'reference_trace.json'
    reference.write_text(json.dumps(dict(trace=trace.to_dict(), dispersion_axis_fits=1)))
    settings.with_name('pipeline.local.yaml').write_text(yaml.safe_dump({
        'objects': {'A': {'trace_from': 'reference_trace.json'}}}))
    plan = plan_night('261130', 'A', settings_path=settings)
    assert all('trace' not in job['configuration'] for job in plan.jobs)
    batch = run_night(plan, make_plot=False)
    assert all(record.error is None and record.session.trace.method == 'fixed' for record in batch.records)


def test_trace_failure_plot_is_reported_without_a_spectrum(layout, tmp_path, capsys):
    root, settings, data = layout
    options = {'mode': 'auto', 'initial_center': 1}
    plan = plan_night('261130', 'HR718', settings_path=settings, trace_options=options)
    batch = run_night(plan, make_plot=True)
    row, = json.loads(batch.manifest.read_text())['results']
    assert row['status'] == 'fit_trace_failed' and 'edge' in row['error']
    path = Path(row['products']['trace_failure'])
    assert path == plan.output_dir/'figures/02_extract/trace_failures/HR718_d1.png'
    assert path.read_bytes().startswith(b'\x89PNG')
    assert not list(plan.spectrum_dir.glob('*_a.fits'))
    session = batch.records[0].session
    assert session.attempt.seed == 1 and session.attempt.window == (0, 14)
    assert not session.attempt.bin_snr
    # Single-image CLI uses the same diagnostic, and honours --no-plot.
    config = tmp_path/'single.yaml'
    config.write_text(yaml.safe_dump(plan.jobs[0]['configuration']))
    assert main(['--config', str(config), '--no-plot']) == 2
    assert list(path.parent.glob('*.png')) == [path]
    assert main(['--config', str(config)]) == 2
    assert list(path.parent.glob('*.png')) == [path]
    terminal = capsys.readouterr()
    assert '確認図:' not in terminal.out + terminal.err
    log = (plan.output_dir/'KOPS_reduction_261130.log').read_text()
    assert '確認図:' in log and 'too close to the image edge' in log
