"""Additional boundary cases and comparison to the user's existing extraction.

The local-data checks are skipped on systems without this private dataset.
IRAF agreement is an engineering comparison, not a claim of scientific truth.
"""
import json
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
import yaml

from kops.extraction import DQ, Frame, ExtractionConfig, TraceConfig, extract_spectrum, fit_trace
from kops.cli import run_extraction
from kops.io import load_dark_subtracted, write_products

from test_extraction import fixed, make_dark_input


def test_auto_centre_without_initial_hint():
    rng = np.random.default_rng(43)
    yy = np.arange(91)[:, None]
    data = 7+70*np.exp(-.5*((yy-36.4)/1.6)**2)+rng.normal(0, 1, (91, 256))
    trace = fit_trace(Frame(data), TraceConfig())
    np.testing.assert_allclose(trace.centers, 36.4, atol=.1)


def test_aperture_at_image_edge_reports_lost_area():
    data = np.ones((31, 4))
    s = extract_spectrum(Frame(data), fixed(data.shape, 0.2),
        ExtractionConfig(aperture_width=6., min_coverage=.5, background_subtract=False))
    np.testing.assert_allclose(s.net_counts, 3.7)
    np.testing.assert_allclose(s.coverage, 3.7/6)
    assert (s.dq & int(DQ.APERTURE_INCOMPLETE)).all()


def test_variance_config_resolves_from_config_not_source_directory(tmp_path):
    source = make_dark_input(tmp_path)
    fits.writeto(tmp_path/'variance.fits', np.full((61, 10), 9.))
    cfg = dict(input='inputs/target.fits', output_dir='result', variance_reference='variance.fits',
               trace=dict(mode='fixed', initial_center=30), extraction=dict(background_subtract=False))
    s, paths = run_extraction(cfg, config_parent=tmp_path, make_plot=False)
    assert np.isfinite(s.variance).all()
    assert not (s.dq & int(DQ.VAR_UNKNOWN)).any()
    report = json.loads(paths['qa'].read_text())
    assert report['run_configuration']['variance_reference'] == str(tmp_path/'variance.fits')


def test_provided_variance_bad_pixel_is_masked():
    data = np.ones((31, 2));variance = np.ones_like(data);variance[15, 0] = -1
    s = extract_spectrum(Frame(data, variance=variance), fixed(data.shape, 15),
                         ExtractionConfig(aperture_width=8, background_subtract=False))
    assert s.coverage[0] < 1 and s.coverage[1] == 1
    assert np.isfinite(s.variance).all()


def test_direct_writer_protects_notebook_readonly_root(tmp_path):
    data = np.ones((31, 2))
    s = extract_spectrum(Frame(data), fixed(data.shape, 15),
                         ExtractionConfig(background_subtract=False))
    with pytest.raises(ValueError, match='read-only'):
        write_products(s, tmp_path/'source'/'out',
                       configuration=dict(read_only_root=str(tmp_path/'source')), make_plot=False)
    assert not (tmp_path/'source').exists()


def test_dark_bits_round_trip_unsigned_range(tmp_path):
    data = np.ones((31, 2));bits = np.full(data.shape, 2**31, dtype=np.uint32)
    s = extract_spectrum(Frame(data, dark_dq=bits), fixed(data.shape, 15),
                         ExtractionConfig(background_subtract=False))
    products = write_products(s, tmp_path/'out', make_plot=False)
    stored = fits.getdata(products['spectrum'], 'SPECTRUM')
    assert (stored['DARK_DQ'] == 2**31).all()


@pytest.mark.parametrize('name, max_bias', [('J00191270', .03), ('HR718', .015)])
def test_local_iraf_comparison(name, max_bias):
    project = Path(__file__).resolve().parents[1]
    path = project/'configs'/('extract_j00191270.yaml' if name=='J00191270' else 'extract_hr718.yaml')
    config = yaml.safe_load(path.read_text())
    source = (path.parent/Path(config['input'])).resolve()
    # This reference test compares both extractors on the same legacy 2D frame.
    legacy = project.parent/'archive/261130/before_raw_only/legacy_data'/source.name
    if legacy.is_file():
        source = legacy
    if not source.exists() or not (source.parent/f'{name}_a.fits').exists():
        pytest.skip('Private KOspec observation or IRAF reference is not available')
    frame = load_dark_subtracted(source)
    trace = fit_trace(frame, TraceConfig(**config['trace']))
    s = extract_spectrum(frame, trace, ExtractionConfig(**config['extraction']))
    old = fits.getdata(source.parent/f'{name}_a.fits')[0, 0]
    use = (s.pixel>=80)&(s.pixel<1000)&np.isfinite(s.net_counts)&(old>100)
    ratio = s.net_counts[use]/old[use]
    assert use.sum()>850
    assert abs(np.median(ratio)-1)<max_bias
    assert np.percentile(abs(ratio-1),95)<.07
    assert trace.rms<.15
