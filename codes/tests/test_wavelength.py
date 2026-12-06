import numpy as np
import pytest

from kops.wavelength import WaveConfig, measure_lines, solve_lines


@pytest.mark.parametrize('sign', [-1, 1])
def test_native_edges_checks_and_extrapolation(sign):
    pixels = np.array([10, 20, 30, 45, 60, 75, 90])
    cfg = WaveConfig(degree=1)
    refs = [dict(pixel=float(p), wave_air=1/(.0002+sign*1.e-7*p),
                 species='synthetic', use='check' if p == 45 else 'fit') for p in pixels]
    grid = np.arange(101)
    arc = sum(100*np.exp(-0.5*((grid-p)/1.1)**2) for p in pixels)
    rows = measure_lines(arc, refs, cfg)
    arrays, report = solve_lines(rows, len(arc), cfg)
    assert report['fit_lines'] == 6 and report['check_lines'] == 1
    assert report['fit_rms_px'] < 1.e-6
    assert np.isnan(arrays['WAVE'][10]) and arrays['WAVE_DQ'][10] == 1
    assert arrays['WAVE_LO'][45] < arrays['WAVE'][45] < arrays['WAVE_HI'][45]
    assert arrays['WAVE_DQ'][45] == 0 and arrays['WAVE_DQ'][80] & 4


def test_no_identification_on_featureless_arc():
    refs = [dict(pixel=p, wave_air=6000-p, species='test', use='fit') for p in range(10, 90, 10)]
    cfg = WaveConfig()
    rows = measure_lines(np.ones(100), refs, cfg)
    assert all(r['status'] == 'no_peak' for r in rows)
    with pytest.raises(ValueError, match='Only 0 fit lines'):
        solve_lines(rows, 100, cfg)


def test_decreasing_grid_conserves_counts_and_transfers_quality():
    from astropy.io import fits
    from kops.wave_grid import wavelength_grid

    cols = []
    for name, a in dict(WAVE_LO=[4,2,0], WAVE_HI=[6,4,2],
                        NET_COUNTS=[8,6,2], RAW_COUNTS=[9,7,3], SKY_COUNTS=[1,1,1],
                        VAR=[4,4,4], SKY_VAR=[1,1,1], COVERAGE=[1,1,1]).items():
        cols.append(fits.Column(name=name, array=a, format='D'))
    for k in ('WAVE_DQ','DQ','DARK_DQ'):
        cols.append(fits.Column(name=k, array=[2,4,1], format='K'))
    grid = wavelength_grid(fits.BinTableHDU.from_columns(cols), 3).data
    np.testing.assert_allclose(grid['NET_COUNTS'], [5,11])
    np.testing.assert_allclose(grid['RAW_COUNTS']-grid['SKY_COUNTS'], grid['NET_COUNTS'])
    np.testing.assert_allclose(grid['VAR'], [5,5])
    np.testing.assert_array_equal(grid['WAVE_DQ'], [5,6])


def test_unidentified_neighbor_is_not_assigned_to_a_known_line():
    refs = [dict(pixel=29, wave_air=6000, species='test', use='fit')]
    arc = np.zeros(60)
    arc[[28, 32]] = [10, 100]
    row, = measure_lines(arc, refs, WaveConfig())
    assert row['status'] == 'ambiguous_peaks' and row['center'] is None


def test_iraf_default_anchors_and_internal_residuals():
    from pathlib import Path
    from kops.wavelength import read_lines

    refs = read_lines(Path(__file__).resolve().parents[1]/'configs/hear_lines.csv')
    assert [r['use'] for r in refs] == ['fit']*15
    assert {(r['species'], r['wave_air']) for r in refs} >= {('Ar I', 7147.042), ('Ar I', 7948.176)}
    rows = [dict(r, status='fit', center=r['pixel'], loo_residual_px=None) for r in refs]
    arrays, report = solve_lines(rows, 1056, WaveConfig())
    assert report['fit_lines'] == 15 and report['check_lines'] == 0
    assert all(np.isfinite(r['loo_residual_px']) for r in rows[1:-1])
    assert rows[0]['loo_residual_px'] is None and rows[-1]['loo_residual_px'] is None
    assert np.all(arrays['WAVE_DQ'][np.isfinite(arrays['WAVE'])] & 4)
