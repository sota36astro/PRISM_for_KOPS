import json

import numpy as np
from numpy.polynomial import Chebyshev

from kops.flux_bands import Reference, measure_bands, validate_bands
from kops.flux_workflow import DEGREES, FluxDQ, flux_arrays, latest_wavelength


def test_masked_band_integration_and_holdout_use_the_same_reference_width():
    # Native bins run from red to blue. Perfect counts correspond to a flat response.
    wave = np.arange(6185., 4390., -10.)
    table = np.rec.fromarrays([wave, wave-5, wave+5, np.full(len(wave), 120.)],
                              names='WAVE,WAVE_LO,WAVE_HI,NET_COUNTS')
    ref = Reference(np.array([4300., 6300.]), np.array([.2]), np.array([True]))
    keep = (wave != 4405) & (wave != 4415)
    bands = measure_bands(dict(table=table, header={'EXPTIME': 20.}), keep, ref)
    assert bands[0].coverage == 80
    assert len(bands) == 18
    for degree in DEGREES:
        model, held_out = validate_bands(bands, degree)
        np.testing.assert_allclose(np.exp(model([band.center for band in bands])), 3.)
        assert min(held_out) == 4600
        assert max(held_out) == 5900
        np.testing.assert_allclose(list(held_out.values()), 1.)


def test_flux_keeps_science_features_and_flags_unsupported_or_suspect_bins():
    wave = [6500., 6280., 6100., 6000., 5800.]
    table = np.rec.fromarrays([wave, [6490., 6275., 6090., 5990., 5799.],
                               [6510., 6285., 6110., 6010., 5801.],
                               [300., 50., 200., 80., 20.], [25., 9., np.inf, 4., -1.]],
                              names='WAVE,WAVE_LO,WAVE_HI,NET_COUNTS,VAR')
    exposure = dict(obj='science', table=table, header={'EXPTIME': 10.},
                    good=np.array([True, True, True, False, True]), spikes=[2])
    model = Chebyshev([np.log(2.)], domain=[6000., 6500.])
    flux, variance, response, dq = flux_arrays(exposure, model, [])
    np.testing.assert_allclose(flux, [.75, .25, .5, np.nan, np.nan], equal_nan=True)
    np.testing.assert_allclose(variance, [25/400**2, 9/200**2, np.nan, np.nan, np.nan],
                               equal_nan=True)
    assert dq[1] & FluxDQ.TELLURIC
    assert dq[2] & FluxDQ.SPIKE
    assert dq[2] & FluxDQ.VAR_UNKNOWN
    assert dq[3] & FluxDQ.INPUT_BAD
    assert dq[4] & FluxDQ.NO_RESPONSE
    assert np.isnan(response[4])


def test_later_wave_failure_supersedes_an_older_saved_product(tmp_path):
    older = tmp_path/'wave_run_1.json'
    newer = tmp_path/'wave_run_2.json'
    older.write_text(json.dumps([{'input': 'spectrum_1d.fits', 'status': 'saved'}]))
    newer.write_text(json.dumps([{'input': 'spectrum_a.fits', 'status': 'failed'}]))
    assert latest_wavelength(tmp_path)['spectrum']['status'] == 'failed'


def test_standard_selection_balances_time_and_airmass_and_keeps_manual_override(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from kops import flux_workflow as flux

    def exposure(name, minutes, airmass, *, role='standard', setup='same'):
        path = tmp_path / f'{name}.fits'
        return dict(obj=name, role=role, path=path, stem=path.stem, source=path, setup=setup,
                    mjd=61000 + minutes/1440, airmass=airmass, header={'EXPTIME': 100})

    exposures = [
        exposure('Target', 0, 1.2, role='science'),
        exposure('OtherTarget', 120, 1.6, role='science'),
        exposure('TimeClose', 5, 1.5),
        exposure('Balanced', 30, 1.23),
        exposure('Invalid', 0, 1.2),
        exposure('DifferentSetup', 0, 1.2, setup='different'),
    ]
    jobs = [dict(object=exp['obj'], input=str(exp['path'])) for exp in exposures]
    plan = SimpleNamespace(date='261006', output_dir=tmp_path, run_id='test', jobs=jobs)
    settings = dict(flux=dict(standards={exp['obj']: {} for exp in exposures if exp['role'] == 'standard'}))
    monkeypatch.setattr(flux, 'plan_night', lambda *a, **kw: plan)
    monkeypatch.setattr(flux, 'load_settings', lambda *a, **kw: (settings, tmp_path, []))
    monkeypatch.setattr(flux, 'nightly_output', lambda *a, **kw: (tmp_path, '261006'))
    monkeypatch.setattr(flux, 'read_exposure',
                        lambda job, *args: next(exp for exp in exposures if exp['obj'] == job['object']))
    monkeypatch.setattr(flux, '_flag_spikes', lambda *args: None)

    def fit_response(standards, *args):
        if standards[0]['obj'] == 'Invalid':
            raise ValueError('No usable response bands')
        return standards, [], {}, {}, tmp_path/'reference', 'calspec', 'hash', {6: object()}

    monkeypatch.setattr(flux, '_standard_response', fit_response)
    trial = flux.prepare_flux('261006', ['Target'])
    selection = trial.standard_checks['selection']
    assert [exp['obj'] for exp in trial.inputs] == ['Target']
    assert trial.standard['obj'] == 'Balanced'
    assert selection['mode'] == 'automatic'
    assert np.isclose(selection['selected']['score'], .8)
    assert {c['object']: c['status'] for c in selection['candidates']} == {
        'TimeClose': 'candidate', 'Balanced': 'selected', 'Invalid': 'rejected'}
    manual = flux.prepare_flux('261006', ['Target'], options={'standard': 'TimeClose'})
    assert manual.standard['obj'] == 'TimeClose'
    assert manual.standard_checks['selection']['mode'] == 'manual'


def test_repeat_standard_excludes_a_large_throughput_outlier():
    import pytest

    from kops.flux_bands import Band, combine_bands
    from kops.flux_coadd import select_standard_members

    def bands(level):
        return [Band(start, start+50, 100., np.array([4.]), np.array([4.*level]), np.array([start+50.]))
                for start in range(4500, 5500, 100)]

    inputs = [bands(.13), bands(1.), bands(1.05)]
    members, checks = select_standard_members(inputs, 1.5)
    assert members == (1, 2)
    assert [c['passed'] for c in checks] == [False, False, True]
    combined = combine_bands(inputs[1:], [5., 10.])
    response = (1.+2*1.05)/3
    np.testing.assert_allclose([b.response() for b in combined], response)
    model, held_out = validate_bands(combined, 5)
    assert held_out
    np.testing.assert_allclose([b.recovery(model) for b in combined], 1.)
    with pytest.raises(ValueError, match='consistent majority'):
        select_standard_members(inputs[:2], 1.5)


def test_shifted_grid_preserves_integrals_and_coadd_propagates_flags():
    from kops.flux_coadd import coadd_data
    from kops.wave_grid import rebin_density

    def table(edges, flux, variance, flags):
        lo, hi = edges[:-1], edges[1:]
        return np.rec.fromarrays([np.arange(len(lo)), (lo+hi)/2, lo, hi, flux,
                                  np.full(len(lo), variance), np.array(flags, dtype=np.int16),
                                  np.full(len(lo), 4, dtype=np.int16)],
                                 names='PIXEL,WAVE,WAVE_LO,WAVE_HI,FLUX,FLUX_VAR,FLUX_DQ,WAVE_DQ')

    coarse = table(np.array([0., 2., 4., 6.]), [2., 4., 6.], 4., [0, 0, 0])
    fine = table(np.array([0., .5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.]),
                 [2., 6., 10., 30., 10., 6., 2.], 9., [0, 0, 0, 16, 0, 0, 0])[::-1]
    rebinned, _, _ = rebin_density(fine, coarse.WAVE_LO, coarse.WAVE_HI, np.ones(len(fine), bool))
    assert np.isclose(rebinned @ (coarse.WAVE_HI-coarse.WAVE_LO),
                      fine.FLUX @ (fine.WAVE_HI-fine.WAVE_LO))

    merged, grid_index, diagnostics = coadd_data([coarse, fine], [1., 3.], (0., 6.), reject_flags=16)
    assert grid_index == 0
    np.testing.assert_array_equal(merged['NEXP'], [2, 1, 2])
    np.testing.assert_array_equal(merged['EXPTIME'], [4., 1., 4.])
    np.testing.assert_allclose(merged['FLUX'], [5., 4., 6.])
    np.testing.assert_allclose(merged['FLUX_VAR'], [(4+9*9*.375)/16, 4., (4+9*9*.375)/16])
    np.testing.assert_array_equal(merged['WAVE_DQ'], [4, 4, 4])
    assert diagnostics[1]['n_bins'] == 2


def test_legacy_calspec_can_read_unnamed_table_without_dataqual(tmp_path):
    from astropy.io import fits

    from kops.flux_bands import read_calspec

    path = tmp_path/'legacy.fits'
    fits.HDUList([
        fits.PrimaryHDU(),
        fits.BinTableHDU.from_columns([
            fits.Column(name='WAVELENGTH', array=[4500., 4501., 4502.], format='E'),
            fits.Column(name='FLUX', array=[2., 3., 0.], format='E'),
        ]),
    ]).writeto(path)
    reference = read_calspec(path)
    np.testing.assert_array_equal(reference.good, [True, True, False])
    flux, complete = reference.integrate(reference.edges[:-1], reference.edges[1:])
    np.testing.assert_allclose(flux, [2., 3., 0.])
    np.testing.assert_array_equal(complete, reference.good)


def test_two_column_flux_export_preserves_valid_samples_and_names(tmp_path):
    from astropy.io import fits

    from kops.flux_workflow import write_flux_text

    rows = [[6500., 6000., 5500., 5000.], [2e-15, np.nan, -3e-16, 7e-14]]
    spectrum = fits.BinTableHDU.from_columns([
        fits.Column(name=name, array=values, format='D')
        for name, values in zip(('WAVE', 'FLUX'), rows)
    ], name='SPECTRUM')
    for input_name, seconds, output_name in [
        ('Target_d1_a_w_f.fits', 100.0, '261016_Target_d1_100s.txt'),
        ('Target_d2_a_w_f.fits', 100.0, '261016_Target_d2_100s.txt'),
        ('Target_coadd_a_w_f.fits', 200.0, '261016_Target_coadd_200s.txt'),
        ('Target_d_a_w_f.fits', .30000000000000004, '261016_Target_0.3s.txt'),
    ]:
        path = tmp_path/input_name
        header = fits.Header(dict(OBJECT='Target', EXPTIME=seconds))
        fits.HDUList([fits.PrimaryHDU(header=header), spectrum.copy()]).writeto(path)
        output = write_flux_text(path, '261016')
        assert output.name == output_name
        np.testing.assert_array_equal(np.loadtxt(output), [[5000., 7e-14], [5500., -3e-16], [6500., 2e-15]])


def test_iraf_ab_reference_uses_published_band_widths_and_count_integrals(tmp_path):
    from astropy import constants as const, units as u
    from kops.flux_bands import read_iraf_ab

    path = tmp_path/'standard.dat'
    path.write_text('# IRAF standard\n4800 10 80\n4900 11 60\n')
    ref = read_iraf_ab(path)
    expected = 3.68e-20*10**(-0.4*np.array([10., 11.]))*const.c.to_value(u.AA/u.s)/np.array([4800., 4900.])**2
    np.testing.assert_allclose(ref.density, expected)
    wave = np.arange(4752.5, 4950., 5.)
    net = np.where(wave < 4860, expected[0], expected[1])*2.*30.*5.
    table = np.rec.fromarrays([wave, wave-2.5, wave+2.5, net],
                              names='WAVE,WAVE_LO,WAVE_HI,NET_COUNTS')
    bands = measure_bands(dict(table=table, header={'EXPTIME': 30.}), np.ones(len(wave), bool), ref)
    np.testing.assert_array_equal([band.start for band in bands], [4760., 4870.])
    np.testing.assert_array_equal([band.coverage for band in bands], [80., 60.])
    np.testing.assert_allclose([band.response() for band in bands], 2.)
