from pathlib import Path
import json

import numpy as np
import pytest
from astropy.io import fits

from kops.extraction import (DQ, ExtractionConfig, Frame, Trace, TraceConfig,
                             extract_spectrum, fit_trace)
from kops.io import load_dark_subtracted, load_trace, write_products
from kops.cli import run_extraction


def fixed(shape, center):
    return Trace(np.full(shape[1], center), shape, 'fixed', (0, shape[1]))


def test_fractional_aperture_on_constant_image():
    # A constant image has a known integral even at fractional aperture edges.
    frame = Frame(np.full((21, 5), 7.))
    s = extract_spectrum(frame, fixed(frame.data.shape, 10.2),
                         ExtractionConfig(aperture_width=4.7, background_subtract=False))
    np.testing.assert_allclose(s.net_counts, 7*4.7, atol=1e-12)
    np.testing.assert_allclose(s.coverage, 1)
    assert np.isnan(s.variance).all()
    assert (s.dq & int(DQ.VAR_UNKNOWN)).all()


def test_linear_background_and_source_integral():
    y = np.arange(81.)[:, None]
    background = np.broadcast_to(20+.8*(y-40.2), (81, 6))
    source = np.zeros((81, 6)); source[39:42] = [10.]*6
    frame = Frame(background+source, variance=np.full((81, 6), 4.))
    s = extract_spectrum(frame, fixed(frame.data.shape, 40.2), ExtractionConfig(aperture_width=8))
    np.testing.assert_allclose(s.net_counts, 30., atol=1e-10)
    np.testing.assert_allclose(s.background_slope, .8, atol=1e-12)
    assert np.isfinite(s.variance).all() and (s.variance > 0).all()
    assert not (s.dq & int(DQ.VAR_UNKNOWN)).any()


def test_missing_central_source_pixel_is_not_rescaled():
    data = np.zeros((61, 3)); data[29:32] = 20
    mask = np.zeros_like(data, bool);mask[30, 0] = True; mask[27:34, 1] = True
    s = extract_spectrum(Frame(data, mask=mask), fixed(data.shape, 30),
                         ExtractionConfig(aperture_width=6, background_subtract=False))
    assert s.net_counts[0] == 40  # Not 48, nor a reconstructed central profile.
    assert s.dq[0] & int(DQ.APERTURE_INCOMPLETE)
    assert np.isnan(s.net_counts[1]) and s.dq[1] & int(DQ.LOW_COVERAGE)
    assert s.net_counts[2] == 60


def test_background_outlier_is_clipped():
    data = np.full((81, 2), 15.);data[39:42] += 10;data[22, 0] = 1e6
    s = extract_spectrum(Frame(data), fixed(data.shape, 40), ExtractionConfig(aperture_width=8))
    np.testing.assert_allclose(s.net_counts, 30, atol=1e-8)
    assert s.dq[0] & int(DQ.BACKGROUND_CLIPPED)


def test_no_background_support_does_not_produce_net_signal():
    frame = Frame(np.ones((15, 4)))
    s = extract_spectrum(frame, fixed(frame.data.shape, 7))
    assert np.isnan(s.net_counts).all()
    assert (s.dq & int(DQ.BACKGROUND_FAILED)).all()


def test_background_cannot_share_aperture_pixels():
    with pytest.raises(ValueError, match='overlap'):
        ExtractionConfig(aperture_width=10, background_intervals=((-8., -4.), (6., 10.))).validate()


def test_variance_matches_monte_carlo():
    rng = np.random.default_rng(819)
    ny = 61
    # Independent columns are 2000 separate realizations of the same aperture.
    data = rng.normal(10., 3., (ny, 2000))
    cfg = ExtractionConfig(aperture_width=7.4, background_sigma=None)
    s = extract_spectrum(Frame(data, variance=np.full_like(data, 9)), fixed(data.shape, 30.2), cfg)
    assert abs(np.var(s.net_counts, ddof=1)/np.mean(s.variance)-1) < .12
    assert np.mean(s.variance) > 9*6  # Includes the correlated fitted sky over the aperture.


def test_curved_trace_recovered_with_noise_and_defects():
    rng = np.random.default_rng(12)
    ny, nx = 101, 512
    x = np.linspace(-1, 1, nx); truth = 48.2+.9*x+.6*x*x
    y = np.arange(ny)[:, None]
    data = 50+2*(y-50)+150*np.exp(-.5*((y-truth)/1.5)**2)+rng.normal(0, 4, (ny, nx))
    data[5:8, 40] = np.nan;data[47, 260] += 1e6
    frame = Frame(data)
    before_data, before_mask = frame.data.copy(), frame.mask.copy()
    trace = fit_trace(frame, TraceConfig(initial_center=49, min_snr=5))
    np.testing.assert_equal(frame.data, before_data)
    np.testing.assert_equal(frame.mask, before_mask)
    assert trace.metadata['trace_only_clipped_pixels'] > 0
    assert np.max(abs(trace.centers-truth)) < .15
    assert trace.rms < .1
    assert len(trace.sample_x) >= 10


def test_noise_only_trace_rejected():
    frame = Frame(np.random.default_rng(18).normal(0, 1, (101, 256)))
    with pytest.raises(ValueError, match='trace|Trace'):
        fit_trace(frame, TraceConfig(initial_center=50, min_snr=30))


def make_dark_input(tmp_path, *, axis=1, missing=False):
    folder = tmp_path/'inputs';folder.mkdir()
    image = np.full((61, 10), 5.)
    bpm = np.full(image.shape, 16 | 32, dtype=np.uint16)
    bpm[30, 2] |= 2
    count = np.ones_like(bpm); count[30, 3] = 0
    if axis == 2:
        image,bpm,count = image.T,bpm.T,count.T
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(bpm, name='BPM'),
                  fits.ImageHDU(count, name='NVALID')]).writeto(folder/'dark.fits')
    header = fits.Header(dict(SPREDUCE='DARKSUB', DISPAXIS=axis, OBJECT='test', EXPTIME=900,
        BUNIT='adu', DQFILE=('missing.fits[BPM]' if missing else 'dark.fits[BPM]'),
        NVFILE='dark.fits[NVALID]'))
    fits.writeto(folder/'target.fits', image, header)
    return folder/'target.fits'


@pytest.mark.parametrize('axis', [1, 2])
def test_dark_reference_resolution_and_advisory_bits(tmp_path, monkeypatch, axis):
    path = make_dark_input(tmp_path, axis=axis)
    monkeypatch.chdir(tmp_path)
    frame = load_dark_subtracted(path)
    assert frame.data.shape == (61, 10)
    assert frame.mask[30, 2] and frame.mask[30, 3]
    assert not frame.mask[30, 1]
    assert frame.quality_known
    s = extract_spectrum(frame, fixed(frame.data.shape, 30), ExtractionConfig(background_subtract=False))
    assert (s.dq & int(DQ.DARK_ADVISORY)).all()
    assert np.isfinite(s.net_counts).all()


def test_missing_quality_reference_is_reported(tmp_path):
    frame = load_dark_subtracted(make_dark_input(tmp_path, missing=True))
    assert not frame.quality_known
    assert any('DQFILE' in text for text in frame.warnings)
    s = extract_spectrum(frame, fixed(frame.data.shape, 30), ExtractionConfig(background_subtract=False))
    assert (s.dq & int(DQ.QUALITY_UNKNOWN)).all()


def test_products_round_trip_and_replacement(tmp_path):
    frame = load_dark_subtracted(make_dark_input(tmp_path))
    tr = fixed(frame.data.shape, 30)
    s = extract_spectrum(frame, tr, ExtractionConfig(background_subtract=False))
    paths = write_products(s, tmp_path/'out', make_plot=False)
    with fits.open(paths['spectrum'], checksum=True) as hdul:
        hdul.verify('exception')
        np.testing.assert_equal(hdul['SPECTRUM'].data['NET_COUNTS'], s.net_counts)
        assert np.isnan(hdul['SPECTRUM'].data['VAR']).all()
        assert hdul['SPECTRUM'].header['PIXORIG'] == 0
        assert hdul[0].header['EXPTIME'] == 900
        assert hdul['DQDEF'].data.shape[0] == len(DQ)
    saved = load_trace(paths['trace'], frame.data.shape, dispersion_axis=1)
    np.testing.assert_equal(saved.centers, tr.centers)
    report = json.loads(paths['qa'].read_text())
    assert report['qa']['variance_source'] == 'unknown'
    s.net_counts += 7
    write_products(s, tmp_path/'out', make_plot=False)
    np.testing.assert_equal(fits.getdata(paths['spectrum'], 'SPECTRUM')['NET_COUNTS'], s.net_counts)
    before = paths['spectrum'].read_bytes()
    s.qa['invalid_for_json'] = float('nan')
    with pytest.raises(ValueError):
        write_products(s, tmp_path/'out', make_plot=False)
    assert paths['spectrum'].read_bytes() == before
    with pytest.raises(ValueError, match='shape'):
        load_trace(paths['trace'], (60, 10))
    with pytest.raises(ValueError, match='axis'):
        load_trace(paths['trace'], frame.data.shape, dispersion_axis=2)


def test_cli_api_path_resolution_and_readonly_guard(tmp_path, monkeypatch):
    source = make_dark_input(tmp_path)
    config = dict(input='inputs/target.fits', output_dir='products', read_only_root='inputs',
        trace=dict(mode='fixed', initial_center=30), extraction=dict(background_subtract=False))
    monkeypatch.chdir('/')
    result, paths = run_extraction(config, config_parent=tmp_path, make_plot=False)
    assert result.pixel[0] == 0 and result.pixel[-1] == 9
    assert paths['spectrum'].parent == tmp_path/'products'
    config['output_dir'] = 'inputs/bad'
    with pytest.raises(ValueError, match='read-only'):
        run_extraction(config, config_parent=tmp_path, make_plot=False)
    assert source.exists()


def test_arc_requires_explicit_trace_and_background_policy(tmp_path):
    path = make_dark_input(tmp_path)
    cfg = dict(input=str(path), output_dir=str(tmp_path/'out'), role='arc')
    with pytest.raises(ValueError, match='trace_from'):
        run_extraction(cfg, make_plot=False)


def test_unmarked_raw_input_rejected(tmp_path):
    path = tmp_path/'raw.fits';fits.writeto(path, np.ones((10, 20)))
    with pytest.raises(ValueError, match='DARKSUB'):
        load_dark_subtracted(path)


def test_fittrace_coordinates_masks_and_requested_dispersion_range(tmp_path):
    # A bright contaminant exists only outside the requested x-range. The
    # requested source curves across the native grid and one internal bin is lost.
    rng = np.random.default_rng(73)
    ny, nx = 91, 320
    x = np.arange(nx)
    truth = 41.3 + .6*(x-160)/160 + .25*((x-160)/160)**2
    yy = np.arange(ny)[:, None]
    data = 25 + 90*np.exp(-.5*((yy-truth)/1.7)**2) + rng.normal(0, 1, (ny, nx))
    data[:, (x < 40) | (x >= 280)] += 1e5*np.exp(-.5*((yy-47)/1.4)**2)
    mask = np.zeros_like(data, dtype=bool)
    mask[:, 100:130] = True
    frame = Frame(data, mask=mask)
    before_data, before_mask = frame.data.copy(), frame.mask.copy()
    trace = fit_trace(frame, TraceConfig(initial_center=41, x_range=(40, 280), bin_width=30))
    assert np.max(abs(trace.centers[40:280]-truth[40:280])) < .08
    assert trace.valid_range == (40, 280)
    assert trace.method == 'specreduce.FitTrace'
    assert trace.metadata['rejected_bins'] == 1
    np.testing.assert_equal(frame.data, before_data)
    np.testing.assert_equal(frame.mask, before_mask)
    spectrum = extract_spectrum(frame, trace, ExtractionConfig(background_subtract=False))
    products = write_products(spectrum, tmp_path/'out', make_plot=False)
    restored = load_trace(products['trace'], frame.data.shape)
    np.testing.assert_array_equal(restored.centers, trace.centers)
    assert restored.metadata['engine'] == 'specreduce.tracing.FitTrace'
    assert fits.getheader(products['spectrum'])['TRMETHOD'] == 'specreduce.FitTrace'
    report = json.loads(products['qa'].read_text())
    assert report['package_versions']['specreduce'] == trace.metadata['version']


def test_fittrace_search_window_selects_fainter_source():
    rng = np.random.default_rng(99)
    yy = np.arange(101)[:, None]
    data = 12+80*np.exp(-.5*((yy-34.6)/1.6)**2)+900*np.exp(-.5*((yy-73.2)/1.9)**2)
    data = data+rng.normal(0, 1, (101, 256))
    trace = fit_trace(Frame(data), TraceConfig(initial_center=35))
    np.testing.assert_allclose(trace.centers, 34.6, atol=.05)


def test_failed_product_publish_restores_previous_files(tmp_path, monkeypatch):
    from kops.products import product_update
    first, second = tmp_path/'a', tmp_path/'b'
    first.write_text('previous')
    second.write_text('previous')
    original = Path.replace

    def fail_second(path, target):
        if target == second and path.parent.name == 'new':
            raise OSError('interrupted publication')
        return original(path, target)

    monkeypatch.setattr(Path, 'replace', fail_second)
    with pytest.raises(OSError, match='interrupted publication'):
        with product_update(tmp_path, marker='.stage01_in_progress.json') as stage:
            (stage/'a').write_text('new')
            (stage/'b').write_text('new')
    assert first.read_text() == second.read_text() == 'previous'
    assert not (tmp_path/'.stage01_in_progress.json').exists()
