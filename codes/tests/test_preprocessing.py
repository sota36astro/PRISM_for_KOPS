"""Scientific and workflow tests for the stage 01 port; no IRAF/DS9 required."""
from pathlib import Path
import json

import numpy as np
import pytest
from astropy.io import fits
from astropy.time import Time
import yaml

from kops.dark import PreprocessingRun
from kops.dark_quality import QualityConfig, edge_masks
from kops.io import load_dark_subtracted, sha256
from kops.observations import plan_night


@pytest.fixture
def layout(tmp_path):
    codes=tmp_path/'codes'; codes.mkdir()
    data=tmp_path/'data/261130'; data.mkdir(parents=True)
    settings=codes/'pipeline.yaml'
    config=dict(data_root='../data',work_root='../workdir',
        defaults=dict(trace=dict(mode='fixed',initial_center=16),extraction=dict(background_subtract=False)),
        preprocessing=dict(quality=dict(edge_rows=4,edge_trim=1,dispersion_trim=1,
            reference_enabled=True),residual_limit=100.))
    settings.write_text(yaml.safe_dump(config))
    return settings,data,tmp_path/'workdir/261130'


def raw(folder,n,level=365.,*,obj='dark',seconds=300,shape=(32,40),dtype=np.float32,extra=None):
    array=np.full(shape,level,dtype=dtype) if np.ndim(level)==0 else np.asarray(level,dtype=dtype)
    header=fits.Header(dict(OBJECT=obj,EXPTIME=seconds,DETECTOR='TEST',GAIN=1,BUNIT='adu',
        DISPAXIS=1,DATE_UT='2026/11/30',UT='12:00:00',
        MJD=float(Time('2026-11-30T12:00:00').mjd)+n/86400))
    header.update(extra or {})
    path=folder/f'spec261130-{n:04d}.fits'
    fits.writeto(path,array,header)
    return path


def external(path,*,seconds=300,level=365,quality=True,extra=None,shape=(32,40)):
    header=fits.Header(dict(OBJECT='dark',EXPTIME=seconds,DETECTOR='TEST',GAIN=1,BUNIT='adu',
                           SPREDUCE='DARKAVG',NCOMBINE=5,MJD=61374.))
    header.update(extra or {})
    hd=[fits.PrimaryHDU(np.full(shape,level,dtype=np.float32),header)]
    if quality:
        hd += [fits.ImageHDU(np.full(shape,5,dtype=np.int32),name='NVALID'),
               fits.ImageHDU(np.zeros(shape,dtype=np.uint16),name='BPM')]
    fits.HDUList(hd).writeto(path)
    return dict(path=str(path),approved=True)


def prepare(settings,**options):
    r=PreprocessingRun('261130',settings_path=settings,options=options)
    r.scan();r.assess_darks();r.build_masters();r.reduce_images()
    return r


def test_edges_ignore_bright_slit_and_hold_global_background(layout):
    settings,data,out=layout
    for n in range(1,5):
        raw(data,n)
    raw(data,5,2000)  # An independent reference rejects a high dark.
    star=np.full((32,40),385.);star[5:27]=10000  # Most of the image is illuminated.
    raw(data,6,star,obj='star')
    raw(data,7,900,obj='star')
    originals={p:sha256(p) for p in data.iterdir()}
    r=prepare(settings)
    assert len(r.masters)==1 and r.masters[0].header['NCOMBINE']==4
    assert [row['status'] for row in r.results]==['reduced','held']
    assert r.results[0]['residual_stats']['lower_median']==20
    assert r.results[0]['residual_stats']['upper_median']==20
    assert r.results[1]['output'].endswith('star_d2.fits')
    r.save(diagnostics=False)
    assert (out/'01_preprocess'/'star_d1.fits').exists() and not (out/'01_preprocess'/'star_d2.fits').exists()
    assert (r.run_dir/'quarantine/star_d2.fits').exists()
    with fits.open(out/'01_preprocess'/'star_d1.fits') as h:
        assert len(h)==1 and h[0].header['SPREDUCE']=='DARKSUB'
        assert not h[0].header['BKGHIGH']
    assert all(sha256(p)==value for p,value in originals.items())
    assert r.compare_saved()['same_as_saved_cli'] is True


def test_non_dark_images_use_their_own_sampling_rectangles(layout):
    settings, data, _ = layout
    dark = np.full((32, 40), 365.)
    dark[8:12, 5:31] = 2000.
    dark[20:24, 5:31] = 2000.
    for n in range(1, 4):
        raw(data, n, dark)
    image = np.full((32, 40), 385.)
    image[8:12, 5:31] = 2150.
    image[20:24, 5:31] = 2025.
    for n, obj in enumerate(('star', 'HR718', 'He+Ar'), 4):
        raw(data, n, image, obj=obj)
    run = prepare(settings, image_quality={'sample_regions': [[5, 30, 8, 11], [5, 30, 20, 23]]})

    assert all(row['accepted'] and row['median'] == 365 for row in run.dark_records.values())
    assert {row['role'] for row in run.results} == {'science', 'standard', 'lamp'}
    for row in run.results:
        assert row['status'] == 'held'
        assert row['raw_stats']['lower_median'] == 2150
        assert row['raw_stats']['upper_median'] == 2025
        assert row['residual_stats']['lower_median'] == 150
        assert row['residual_stats']['upper_median'] == 25


def test_master_pixel_clipping_hot_pixels_variance_and_loader(layout):
    settings,data,out=layout
    rng=np.random.default_rng(3)
    for n in range(1,6):
        image=365+rng.normal(0,.1,(32,40));image[4,4]=5000
        if n==1:image[8,8]=10000
        if n<=4:image[9,9]=np.nan
        raw(data,n,image)
    science=np.full((32,40),385.);science[4,4]=5020
    raw(data,6,science,obj='star')
    r=prepare(settings)
    m=r.masters[0]
    assert m.count[8,8]==4 and abs(float(m.data[8,8])-365)<.2
    assert m.dq[4,4]&1 and m.data[4,4]==5000
    assert m.dq[9,9]&2 and np.isnan(m.data[9,9])
    assert np.isfinite(m.variance[10,10]) and m.variance[10,10]>=0
    r.save(diagnostics=False)
    frame=load_dark_subtracted(out/'01_preprocess'/'star_d.fits')
    assert frame.quality_known and frame.mask[9,9]
    assert not frame.mask[4,4] and frame.data[4,4]==20
    assert frame.variance is None  # Master variance is not total science variance.


def test_unsigned_scaling_is_not_applied_twice(layout):
    settings,data,out=layout
    for n in range(1,4):raw(data,n,365,dtype=np.uint16)
    raw(data,4,382,obj='star',dtype=np.uint16)
    r=prepare(settings);r.save(diagnostics=False)
    np.testing.assert_equal(fits.getdata(out/'01_preprocess'/'star_d.fits'),17)
    assert 'BZERO' not in fits.getheader(out/'01_preprocess'/'star_d.fits')
    np.testing.assert_equal(fits.getdata(r.masters[0].path),365)


def test_accepted_nightly_single_precedes_library_in_auto_mode(layout,tmp_path):
    settings,data,out=layout
    raw(data,1);raw(data,2,385,obj='star')
    r=prepare(settings)
    assert r.masters[0].source_kind=='local_single'
    assert np.all(r.masters[0].dq&32)
    assert not np.any(r.masters[0].dq&(2|8))
    r2=prepare(settings,master_library=[external(tmp_path/'approved.fits')])
    assert r2.results[0]['master_source']=='local_single'


def test_archive_fills_only_missing_exposures_and_skips_ineligible_masters(layout):
    settings, data, out = layout
    archive = out.parent/'master_dark'/'reviewed'
    archive.mkdir(parents=True)
    raw(data, 1, seconds=5)
    raw(data, 2, 385, obj='local', seconds=5)
    for n in (3, 4):
        raw(data, n, 385, obj='star', extra={'CCD-TEMP': -10})
    raw(data, 5, 385, obj='missing', seconds=100)

    def master(name, date, **options):
        header = {'MJD': float(Time(date).mjd), 'CCD-TEMP': -10}
        header.update(options.pop('extra', {}))
        return external(archive/name, extra=header, **options)

    master('future.fits', '2026-12-01')
    master('future100.fits', '2026-12-01', seconds=100)
    master('exptime.fits', '2026-11-29', seconds=301)
    master('temperature.fits', '2026-11-29', extra={'CCD-TEMP': -20})
    master('raw.fits', '2026-11-29', extra={'SPREDUCE': 'RAW'})
    master('held.fits', '2026-11-29', extra={'QCSTATE': 'HOLD'})
    master('no_quality.fits', '2026-11-29', quality=False)
    master('older.fits', '2026-11-25', level=361)
    winner = master('closest.fits', '2026-11-27', level=360)
    master('for_local.fits', '2026-11-29', seconds=5)
    run = prepare(settings)
    assert [row.get('master_source') for row in run.results] == ['local_single', 'archive', 'archive', None]
    assert run.results[-1]['status'] == 'failed'
    assert 'later master nights excluded from automatic search: 261201' in run.results[-1]['reason']
    assert run.results[1]['master_night'] == '261127'
    assert np.all(run.results[1]['data'] == 25)
    archived = [m for m in run.masters if m.source_kind == 'archive']
    assert len(archived) == 1 and archived[0].sources[0]['path'] == winner['path']
    run.save(diagnostics=False)
    assert fits.getheader(out/'01_preprocess'/'star_d1.fits')['DARKNITE'] == '261127'
    assert load_dark_subtracted(out/'01_preprocess'/'star_d1.fits').quality_known
    assert len([e for e in run.library_errors if e['path'].endswith('no_quality.fits')]) == 1
    assert prepare(settings, master_source='local').results[1]['status'] == 'failed'


def test_empirical_median_limit_rejects_alternating_high_darks(layout):
    settings, data, _ = layout
    for n, level in enumerate((6200, 2999, 6400, 3000, 6600, 3000), 1):
        raw(data, n, level, seconds=2000)
    run = prepare(settings, quality=dict(max_dark_median=3000, reference_enabled=False))
    assert [row['reason'] for row in run.dark_records.values()] == ['dark_median_above_limit', 'accepted'] * 3
    master, = run.masters
    assert master.header['NCOMBINE'] == 3
    assert master.header['DARKLIM'] == 3000 and np.all(master.data <= 3000)


def test_archive_skips_master_over_empirical_median_limit(layout):
    settings, data, out = layout
    raw(data, 1, 1450, obj='star', seconds=2000)
    archive = out.parent/'master_dark'
    archive.mkdir(parents=True)
    older = external(archive/'older.fits', seconds=2000, level=1400, extra={'OBSNIGHT': '261128'})
    newer = external(archive/'newer.fits', seconds=2000, level=3900, extra={'OBSNIGHT': '261129'})
    run = prepare(settings, quality=dict(max_dark_median=3000, reference_enabled=False))
    assert run.results[0]['status'] == 'reduced'
    assert run.masters[0].sources[0]['path'] == older['path']
    assert any(error['path'] == newer['path'] and 'max_dark_median' in error['error']
               for error in run.library_errors)


def test_archive_replaces_rejected_nightly_dark_and_respects_work_root(layout, tmp_path):
    settings, data, out = layout
    raw(data, 1, 2000)
    raw(data, 2, 385, obj='star')
    archive = out.parent/'curated'
    archive.mkdir(parents=True)
    path = archive/'approved.fits'
    external(path, extra={'DATE_UT': '2026/11/29', 'UT': '23:30:00'})
    fits.delval(path, 'MJD')
    run = PreprocessingRun('261130', settings_path=settings, output_dir=tmp_path/'retry',
                           options={'master_archive': 'curated'})
    run.build_masters()
    run.reduce_images()
    assert run.results[0]['master_source'] == 'archive'
    assert run.results[0]['master_night'] == '261129'
    assert run.masters[-1].mjd == pytest.approx(Time('2026-11-29T23:30:00').mjd, abs=1e-8, rel=0)
    assert run.results[0]['status'] == 'reduced'


def test_external_only_without_local_darks(layout,tmp_path):
    settings,data,out=layout
    raw(data,1,385,obj='star')
    r=prepare(settings,master_source='library',master_library=[external(tmp_path/'approved.fits')])
    assert not r.groups and r.results[0]['status']=='reduced'
    r.save(diagnostics=False)
    assert load_dark_subtracted(out/'01_preprocess'/'star_d.fits').quality_known
    assert r.results[0]['notes']  # Temperature / absent settings remain unverified.


@pytest.mark.parametrize('change',[
    dict(seconds=150),dict(extra={'GAIN':2}),dict(extra={'DETECTOR':'OTHER'}),
    dict(shape=(34,40)),dict(extra={'CCD-TEMP':0}),dict(level=2000)])
def test_external_mismatch_or_bad_reference_never_scaled(layout,tmp_path,change):
    settings,data,out=layout
    raw(data,1,385,obj='star',extra={'CCD-TEMP':-10})
    entry=external(tmp_path/'external.fits',**change)
    r=prepare(settings,master_source='library',master_library=[entry])
    assert r.results[0]['status']=='failed'
    assert 'data' not in r.results[0]


def test_plain_external_master_requires_explicit_quality_opt_in(layout,tmp_path):
    settings,data,out=layout
    raw(data,1,385,obj='star')
    entry=external(tmp_path/'plain.fits',quality=False)
    r=prepare(settings,master_source='library',master_library=[entry])
    assert r.results[0]['status']=='failed'
    entry['allow_unknown_quality']=True
    r=prepare(settings,master_source='library',master_library=[entry]);r.save(diagnostics=False)
    assert r.results[0]['master_source']=='library'
    frame=load_dark_subtracted(out/'01_preprocess'/'star_d.fits')
    assert not frame.quality_known
    assert np.all(frame.data==20)


def test_library_mode_overrides_qualified_local_master(layout,tmp_path):
    settings,data,out=layout
    for n in range(1,4):raw(data,n)
    raw(data,4,385,obj='star')
    r=prepare(settings,master_source='library',master_library=[external(tmp_path/'approved.fits',level=360)])
    assert r.results[0]['master_source']=='library'
    assert np.all(r.results[0]['data']==25)


def test_manual_adoption_and_exclusion_are_recorded(layout):
    settings,data,out=layout
    for n in range(1,4):raw(data,n)
    star=raw(data,4,900,obj='star')
    r=prepare(settings)
    assert r.results[0]['status']=='held'
    r.reduce_images({star.name:'include'})
    assert r.results[0]['status']=='reduced' and r.results[0]['automatic_background_anomaly']
    assert r.results[0]['header']['QCSTATE']=='REVIEW_REQUIRED'
    r.reduce_images({star.name:'exclude'})
    assert r.results[0]['status']=='held' and r.results[0]['reason']=='operator_exclude'
    with pytest.raises(ValueError,match='Unknown image'):
        r.reduce_images({'typo.fits':'include'})


def test_stage02_authoritative_index_blocks_legacy_rejected_images(layout):
    settings,data,out=layout
    for n in range(1,4):raw(data,n)
    raw(data,4,900,obj='star');raw(data,5,385,obj='star')
    r=prepare(settings);r.save(diagnostics=False)
    fits.writeto(data/'star_d1.fits',np.ones((32,40)),fits.Header(dict(OBJECT='star',SPREDUCE='DARKSUB',DISPAXIS=1)))
    plan=plan_night('261130',settings_path=settings)
    assert [Path(j['input']).name for j in plan.jobs]==['star_d2.fits']
    assert any(row['reason']=='excluded_by_stage01_index' for row in plan.ignored)
    with fits.open(out/'01_preprocess'/'star_d2.fits',mode='update') as h:h[0].data[0,0]+=1
    with pytest.raises(ValueError,match='missing, changed'):
        plan_night('261130',settings_path=settings)


@pytest.mark.parametrize('marker', ['.stage01_in_progress.json', '.stage0_in_progress.json'])
def test_incomplete_save_blocks_stage02(layout, marker):
    settings,data,out=layout
    out.mkdir(parents=True)
    (out/marker).write_text('{}')
    with pytest.raises(ValueError,match='incomplete'):
        plan_night('261130',settings_path=settings)


def test_rerun_replaces_darksub_and_refreshes_index(layout):
    settings,data,out=layout
    for n in range(1,4):raw(data,n)
    star=raw(data,4,385,obj='star')
    r=prepare(settings);r.save(diagnostics=False)
    original=sha256(out/'01_preprocess'/'star_d.fits')
    with fits.open(star, mode='update') as hd:
        hd[0].data[:] = 390
    r2=prepare(settings);r2.save(diagnostics=False)
    assert sha256(out/'01_preprocess'/'star_d.fits') != original
    np.testing.assert_equal(fits.getdata(out/'01_preprocess'/'star_d.fits'), 25)
    r2.save(diagnostics=False)  # rerun the notebook save cell
    assert json.loads((out/'records'/'01_preprocess'/'stage01_index.json').read_text())['manifest'] == str(r2.manifest)
    r3=prepare(settings, image_decisions={star.name:'exclude'});r3.save(diagnostics=False)
    ix=json.loads((out/'records'/'01_preprocess'/'stage01_index.json').read_text())
    assert ix['accepted']==[] and ix['excluded'][0]['status']=='held'
    assert (r3.run_dir/'quarantine/star_d.fits').is_file()


def test_legacy_preprocess_index_and_new_index_precedence(layout):
    settings, data, out = layout
    for n in range(1, 4):
        raw(data, n)
    star = raw(data, 4, 385, obj='star')
    first = prepare(settings)
    first.save(diagnostics=False)
    current = out/'records'/'01_preprocess'/'stage01_index.json'
    index = json.loads(current.read_text())
    assert index['stage'] == 1 and first.run_dir.parent == out/'records'/'01_preprocess'
    from shutil import copyfile
    old = out/'stage0_index.json'
    for master in first.masters:
        copyfile(master.path, out/master.path.name)
    accepted = []
    for row in index['accepted']:
        source = Path(row['path'])
        copied = copyfile(source, out/source.name)
        accepted.append(dict(row, path=str(copied)))
    old.write_text(json.dumps(dict(index, stage=0, accepted=accepted)))
    current.unlink()
    assert len(plan_night('261130', settings_path=settings).jobs) == 1
    assert prepare(settings).compare_saved()['same_as_saved_cli']
    rerun = prepare(settings, image_decisions={star.name: 'exclude'})
    rerun.save(diagnostics=False)
    assert json.loads(current.read_text())['accepted'] == []
    with pytest.raises(ValueError, match='No eligible'):
        plan_night('261130', settings_path=settings)


def test_reference_not_applied_to_short_exposures(layout):
    settings,data,out=layout
    for n in range(1,4):raw(data,n,272,seconds=5)
    raw(data,4,280,obj='star',seconds=5)
    r=prepare(settings)
    assert r.rates()[0]['reference_high'] is None
    assert r.results[0]['status']=='reduced'


def test_edge_orientation_and_temperature_groups(layout):
    settings,data,out=layout
    for n,temp in [(1,-10),(2,-10),(3,-5),(4,-5)]:
        raw(data,n,extra={'CCD-TEMP':temp})
    raw(data,5,385,obj='star',extra={'CCD-TEMP':-10})
    r=prepare(settings)
    assert len(r.groups)==2
    low,high=edge_masks((32,40),QualityConfig(spatial_axis=1,edge_rows=4,edge_trim=1,dispersion_trim=1))
    assert low[10,1] and high[10,38] and not low[10,20]


def test_dark_only_night_can_prepare_master_library(layout):
    settings,data,out=layout
    for n in range(1,4):raw(data,n)
    r=prepare(settings);r.save(diagnostics=False)
    assert len(r.masters)==1 and r.masters[0].path.exists()
    assert not (out/'records'/'01_preprocess'/'stage01_index.json').exists()


def test_changed_raw_input_is_rejected_before_any_save(layout):
    settings,data,out=layout
    for n in range(1,4):raw(data,n)
    star=raw(data,4,385,obj='star')
    r=prepare(settings)
    with fits.open(star,mode='update') as h:h[0].data[2,2]+=1
    with pytest.raises(ValueError,match='Raw input changed'):
        r.save(diagnostics=False)
    assert not out.exists()


def test_reassessing_invalidates_previous_master_and_subtraction(layout):
    settings,data,out=layout
    for n in range(1,4):raw(data,n)
    raw(data,4,385,obj='star')
    r=prepare(settings)
    r.assess_darks()
    assert not r.masters and not r.results
    with pytest.raises(ValueError,match='Build/select'):
        r.reduce_images()
    with pytest.raises(ValueError,match='Build/select'):
        r.save(diagnostics=False)


def test_master_mean_variance_has_known_analytical_value(layout):
    settings,data,out=layout
    for n in range(1,10):raw(data,n,365+n-5)
    raw(data,10,385,obj='star')
    r=prepare(settings,quality=dict(edge_rows=4,edge_trim=1,dispersion_trim=1,
                                   min_clip_frames=100,reference_enabled=True))
    np.testing.assert_allclose(r.masters[0].data,365,rtol=0,atol=1e-6)
    np.testing.assert_allclose(r.masters[0].variance,7.5/9,rtol=1e-6)


def test_nonfinite_dark_is_unknown_in_rate_denominator(layout):
    settings,data,out=layout
    raw(data,1)
    raw(data,2,np.full((32,40),np.nan))
    raw(data,3,np.full((32,40),np.nan))
    raw(data,4,385,obj='star')
    r=prepare(settings)
    rate=r.rates()[0]
    assert rate['frames']==3 and rate['reference_tested']==1
    assert rate['reference_high']==0 and rate['rejected']==2


def test_external_variance_is_not_relabelled_as_variance_of_mean(layout,tmp_path):
    settings,data,out=layout
    raw(data,1,385,obj='star')
    entry=external(tmp_path/'external.fits')
    with fits.open(entry['path'],mode='update') as h:
        v=fits.ImageHDU(np.full((32,40),4.),name='VAR')
        v.header['VARTYPE']='SAMPLE_VARIANCE'
        h.append(v)
    r=prepare(settings,master_source='library',master_library=[entry]);r.save(diagnostics=False)
    assert fits.getheader(r.masters[0].path,'VAR')['VARTYPE']=='SAMPLE_VARIANCE'
    assert load_dark_subtracted(out/'01_preprocess'/'star_d.fits').variance is None


def test_cli_interactive_review_can_adopt_a_held_frame(layout,monkeypatch,capsys):
    settings,data,out=layout
    for n in range(1,4):raw(data,n)
    raw(data,4,385,obj='star')
    bad=raw(data,5,900,obj='star')
    import sys
    from types import SimpleNamespace
    from kops.dark_cli import main
    answers=iter(['',bad.name+'=include'])
    monkeypatch.setattr(sys,'stdin',SimpleNamespace(isatty=lambda:True))
    monkeypatch.setattr('builtins.input',lambda prompt:next(answers))
    assert main(['261130','--settings',str(settings),'--review','--no-plot'])==0
    terminal = capsys.readouterr()
    assert 'Dark subtracted and saved' in terminal.out and 'Residual outside slit' not in terminal.out
    assert 'Example: spec261130-0001.fits=exclude, spec261130-0002.fits=include' in terminal.out
    assert 'Example: spec261130-0004.fits=exclude, spec261130-0005.fits=include' in terminal.out
    log = (out/'KOPS_reduction_261130.log').read_text()
    assert 'Residual outside slit' in log and bad.name+'=include' in log
    header=fits.getheader(out/'01_preprocess'/'star_d2.fits')
    assert header['BKGHIGH'] and header['QCSTATE']=='REVIEW_REQUIRED'
    index=json.loads((out/'records'/'01_preprocess'/'stage01_index.json').read_text())
    assert len(index['accepted'])==2


def test_cli_review_requires_terminal(layout,monkeypatch):
    settings,data,out=layout
    import sys
    from types import SimpleNamespace
    from kops.dark_cli import main
    monkeypatch.setattr(sys,'stdin',SimpleNamespace(isatty=lambda:False))
    with pytest.raises(SystemExit) as exc:
        main(['261130','--settings',str(settings),'--review'])
    assert exc.value.code==2 and not out.exists()


def test_prepared_object_labels_drive_both_stages(layout):
    import csv
    import subprocess
    import sys

    from kops.cli import main as extract
    from kops.dark_cli import main as preprocess

    old_settings, data, out = layout
    settings = old_settings.with_name('main_param.yaml')
    old_settings.rename(settings.with_name('default_param.yaml'))
    settings.write_text("objects:\n  target: {role: science}\n")
    script = Path(__file__).resolve().parents[1]/'prepare_night.py'
    def inventory():
        subprocess.run([sys.executable, str(script), '261130', '--settings', str(settings)], check=True)
    def rows():
        with (out/'obslog.tsv').open() as stream:
            return list(csv.DictReader(stream, delimiter='\t'))

    for n in range(1, 4):
        raw(data, n, obj='Shutter')
    for n, name in enumerate(('Ref', 'Target', 'Tube'), 4):
        raw(data, n, 385, obj=name)
    inventory()
    night = out/'night_param.yaml'
    assert list(yaml.safe_load(night.read_text())['objects']) == ['Shutter','Ref','Target','Tube']
    assert 'role' not in rows()[0]
    assert list(rows()[0])[-1] == 'sha256'
    assert all(v['role'] == 'science' for v in yaml.safe_load(night.read_text())['objects'].values())
    text = night.read_text()
    for name, role in [('Ref','standard'), ('Shutter','dark'), ('Tube','lamp')]:
        text = text.replace(f'"{name}":\n    role: science', f'"{name}":\n    role: {role}  # checked')
    night.write_text(text)
    raw(data, 7, 385, obj='Nova')
    inventory()
    assert '# checked' not in night.read_text() and 'Nova' in yaml.safe_load(night.read_text())['objects']
    assert yaml.safe_load(night.read_text())['objects']['Ref']['role']=='science'
    for name, role in [('Ref','standard'), ('Shutter','dark'), ('Tube','lamp')]:
        night.write_text(night.read_text().replace(f'"{name}":\n    role: science', f'"{name}":\n    role: {role}'))
    assert 'role' not in rows()[0]
    args = ['261130','--settings',str(settings),'--no-plot']
    assert preprocess(args) == 0
    assert list(rows()[0]) == ['filename','object','role','exptime_s','utc','mjd','status','detail','sha256']
    roles = {r['object']: r['role'] for r in rows()}
    assert roles == {'Shutter':'dark', 'Ref':'standard', 'Target':'science', 'Tube':'lamp','Nova':'science'}
    assert (out/'01_preprocess'/'Tube_d.fits').exists() and not (out/'01_preprocess'/'Shutter_d1.fits').exists()
    labelled = night.read_text()
    inventory()
    assert 'role' not in rows()[0]
    night.write_text(labelled)
    # An edit between 00 and 01 must reach both the inventory and the extraction.
    night.write_text(night.read_text().replace('"Nova":\n    role: science', '"Nova":\n    role: lamp'))
    assert extract(args) == 0
    assert {r['object']: r['role'] for r in rows()}['Nova'] == 'lamp'
    assert fits.getheader(out/'02_extract'/'Ref_d_a.fits')['KOPSROLE'] == 'standard'
    assert fits.getheader(out/'02_extract'/'Target_d_a.fits')['KOPSROLE'] == 'science'
    assert not list((out/'02_extract').glob('Tube*_a.fits')) and not list((out/'02_extract').glob('Nova*_a.fits'))


def test_automatic_night_roles():
    from kops.night_inventory import role_from_name

    expected = {'He+Ar':'lamp', 'myHElamp':'science', 'long_DaRk_1':'dark', 'hr718':'standard',
                'hD338808':'standard', 'BD+28':'standard', 'XHD12':'science',
                'Feige34':'standard', 'V488Sge':'science'}
    proposed = {name: role_from_name(name) for name in expected}
    assert proposed == expected


def test_automatic_archive_coadds_nightly_masters_once_and_falls_back_for_older_dates(layout):
    settings, data, out = layout
    for n in range(1, 5):
        raw(data, n, 365., extra={'CCD-TEMP': -70.})
    first = prepare(settings, master_archive_update=True, master_archive_combine=True)
    first.save(diagnostics=False)

    next_date = '261201'
    later_data = data.parent/next_date
    later_data.mkdir()
    mjd = Time('2026-12-01T12:00:00').mjd
    for n in range(1, 7):
        raw(later_data, n, 375., extra=dict(DATE_UT='2026/12/01', MJD=mjd+n/86400, **{'CCD-TEMP': -70.}))
    second = PreprocessingRun(next_date, settings_path=settings, options={'master_archive_update': True, 'master_archive_combine': True})
    second.scan()
    second.assess_darks()
    second.build_masters()
    second.save(diagnostics=False)
    assert second.archive_summary['masters'] == 1
    assert second.archive_summary['sources'] == 2

    archive = out.parent/'master_dark'
    aggregate, = (archive/'combined').glob('*.fits')
    with fits.open(aggregate) as hdus:
        assert hdus[0].header['NCOMBINE'] == 10
        assert hdus[0].header['OBSNIGHT'] == next_date
        assert np.all(hdus['NVALID'].data == 10)
        np.testing.assert_allclose(hdus[0].data, 371.)
        np.testing.assert_allclose(hdus['VAR'].data, 240/90)
    second.save(diagnostics=False)
    assert second.archive_summary['sources'] == 2
    with fits.open(aggregate) as hdus:
        assert hdus[0].header['NCOMBINE'] == 10

    first._archive_index = None
    old = first._archive_for(first.exposures[0])
    assert old.header['OBSNIGHT'] == '261130'
    assert old.header['NCOMBINE'] == 4
    current = second._archive_for(second.exposures[0])
    assert current.header['OBSNIGHT'] == next_date
    assert current.header['NCOMBINE'] == 10

    preserved = sha256(aggregate)
    second.cfg.master_archive_combine = False
    second.save(diagnostics=False)
    assert second.archive_summary['sources'] == 2
    assert second.archive_summary['masters'] == 0
    assert sha256(aggregate) == preserved

    individual = PreprocessingRun(next_date, settings_path=settings,
                                  options={'master_archive_use_combined': False})
    individual.scan()
    individual.assess_darks()
    individual.build_masters()
    current = individual._archive_for(second.exposures[0])
    assert current.header['NCOMBINE'] == 6
    assert Path(current.sources[0]['path']).is_relative_to(archive/'inputs')


def test_manual_archive_combine_and_prefer_current_combined_master(layout, capsys):
    from kops.dark_archive_cli import main

    settings, data, out = layout
    for date, day, level, temperature in [
        ('2026-11-30', '261130', 360., -70.),
        ('2026-12-01', '261201', 370., -70.),
        ('2026-12-02', '261202', 380., None),
    ]:
        folder = data.parent/day
        folder.mkdir(exist_ok=True)
        mjd = Time(f'{date}T12:00:00').mjd
        header = {'DATE_UT': date.replace('-', '/')}
        if temperature is not None:
            header['CCD-TEMP'] = temperature
        for n in range(1, 5):
            raw(folder, n, level, extra=header | {'MJD': mjd+n/86400})
        night = PreprocessingRun(day, settings_path=settings, options={'master_archive_update': True})
        night.build_masters()
        night.save(diagnostics=False)

    archive = out.parent/'master_dark'
    assert not list((archive/'combined').glob('*.fits'))
    assert main(['261204', '--settings', str(settings), '--combine']) == 0
    assert 'アーカイブ合成版 1 種類 / 検出器温度なし 1 枚' in capsys.readouterr().out

    science_date = '261203'
    science_dir = data.parent/science_date
    science_dir.mkdir()
    raw(science_dir, 1, 390., obj='star', extra={'DATE_UT': '2026/12/03',
                                                  'MJD': Time('2026-12-03T12:00:00').mjd})
    def reduce():
        run = PreprocessingRun(science_date, settings_path=settings)
        run.build_masters()
        run.reduce_images()
        return run.masters[-1]

    selected = reduce()
    assert selected.header['NCOMBINE'] == 8
    assert Path(selected.sources[0]['path']).is_relative_to(archive/'combined')

    index = archive/'master_archive_index.json'
    catalog = json.loads(index.read_text())
    catalog['sources'] = [row for row in catalog['sources'] if row['night'] != '261130']
    index.write_text(json.dumps(catalog))
    fallback = reduce()
    assert fallback.header['NCOMBINE'] == 4 and fallback.header['OBSNIGHT'] == '261202'
    assert Path(fallback.sources[0]['path']).is_relative_to(archive/'inputs')


def test_prepared_night_can_choose_archive_over_local_dark(layout):
    import subprocess
    import sys
    from kops.dark_cli import main

    old_settings, data, out = layout
    settings = old_settings.with_name('main_param.yaml')
    old_settings.rename(settings.with_name('default_param.yaml'))
    settings.write_text('{}\n')
    for n in range(1, 4):
        raw(data, n, level=365.)
    raw(data, 4, 385., obj='star')
    archive = out.parent/'master_dark'
    archive.mkdir(parents=True)
    external(archive/'older.fits', level=360., extra={'OBSNIGHT': '261129'})
    script = Path(__file__).resolve().parents[1]/'prepare_night.py'
    args = ['261130', '--settings', str(settings)]
    subprocess.run([sys.executable, str(script), *args], check=True)
    night = out/'night_param.yaml'
    config = yaml.safe_load(night.read_text())
    assert config['preprocessing']['master_source'] == 'auto'

    product = out/'01_preprocess'/'star_d.fits'
    assert main([*args, '--no-plot']) == 0
    assert fits.getheader(product)['DARKSRC'] == 'local_group'
    np.testing.assert_array_equal(fits.getdata(product), 20.)

    config['preprocessing']['master_source'] = 'library'
    night.write_text(yaml.safe_dump(config))
    assert main([*args, '--no-plot']) == 0
    assert fits.getheader(product)['DARKSRC'] == 'archive'
    np.testing.assert_array_equal(fits.getdata(product), 25.)

    notebook_run = prepare(settings)
    assert notebook_run.cfg.master_source == 'library'
    assert notebook_run.compare_saved()['same_as_saved_cli'] is True
