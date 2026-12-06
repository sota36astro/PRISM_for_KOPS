"""Command line front end to the same extraction API used by notebooks."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import yaml

from .workflow import run_extraction
from .observations import DEFAULT_SETTINGS, normalize_date, plan_night, run_night
from .reduction_log import logged_run, nightly_output


def _heading(title, *, level=1):
    print(f"\n{'#'*level} {title}\n", flush=True)


def _print_plan(plan):
    _heading('対象データ')
    objects = sorted({job['object'] for job in plan.jobs})
    print(f'観測日 : {plan.date}')
    print(f'天体   : {", ".join(objects)}')
    print(f'画像数 : {len(plan.jobs)} 枚')
    print(f'出力先 : {plan.output_dir}')
    _heading('入力一覧')
    for name in objects:
        jobs = [job for job in plan.jobs if job['object'] == name]
        role = '標準星' if jobs[0]['role'] == 'standard' else '対象天体'
        print(f'{name} [{role}] — {len(jobs)} 枚')
        for job in jobs:
            print(f"  {Path(job['input']).name}")
        print()


def _print_batch_summary(batch, console):
    results = batch.summary()
    saved, failed = [], []
    for row in results:
        if row['status'] == 'saved':
            saved.append(row)
        else:
            failed.append(row)
    extracted = sum(row['qa'] is not None for row in results)
    _heading('実行結果まとめ')
    print(f'対象画像   : {len(results)} 枚')
    print(f'抽出成功   : {extracted} 枚')
    print(f'保存成功   : {len(saved)} 枚')
    print(f'失敗       : {len(failed)} 枚')

    _heading(f'保存成功 ({len(saved)} 枚)', level=2)
    if saved:
        for row in saved:
            print(f"  [OK] {Path(row['input']).name}  ({row['object']})")
    else:
        print('  なし')

    _heading(f'失敗 ({len(failed)} 枚)', level=2)
    stages = {'load_input_failed': '入力読み込み', 'fit_trace_failed': 'トレース推定',
              'extract_spectrum_failed': '一次元抽出', 'save_failed': '保存'}
    if failed:
        for row in failed:
            stage = stages.get(row['status'], row['status'])
            print(f"  [失敗: {stage}] {Path(row['input']).name}  ({row['object']})")
            if 'trace_failure' in row['products']:
                print(f"    確認図: {row['products']['trace_failure']}")
            print(f"    理由: {row['error'] or row['status']}\n")
    else:
        print('  なし')
    for row in results:
        name = Path(row['input']).name
        if row['status'] == 'saved':
            result = '抽出・保存 → '+Path(row['products']['spectrum']).name
        else:
            result = stages.get(row['status'], row['status'])+'失敗'
        console.say(f"  {name}  {result}")
    console.say(f'保存 {len(saved)} 枚 / 失敗 {len(failed)} 枚')
    print(f'\n出力先   : {batch.plan.output_dir}')
    print(f'実行記録 : {batch.manifest}\n', flush=True)


def _single_day(source):
    # A reduction night can cross UTC midnight. Prefer its data directory.
    for parent in source.parents:
        try:
            return normalize_date(parent.name)
        except ValueError:
            continue
    from astropy.io import fits
    from astropy.time import Time
    try:
        header = fits.getheader(source)
        for key in ('OBSNIGHT', 'DATE_UT', 'DATE-OBS'):
            if header.get(key):
                return normalize_date(str(header[key])[:10].replace('/', '-'))
        if 'MJD' in header:
            return normalize_date(Time(header['MJD'], format='mjd').isot[:10])
    except (OSError, ValueError, TypeError):
        pass
    return 'undated'


def main(argv=None):
    parser = argparse.ArgumentParser(description='Stage 02: Extract native-pixel 1D counts from dark-subtracted 2D FITS')
    parser.add_argument('date', nargs='?', help='Observation directory date: YYMMDD, YYYYMMDD or YYYY-MM-DD')
    parser.add_argument('--objects', nargs='+', help='FITS OBJECT names; omit for all science/standard objects')
    parser.add_argument('--settings', type=Path, default=DEFAULT_SETTINGS, help='Night settings (default: codes/main_param.yaml)')
    parser.add_argument('--list', action='store_true', help='List selected inputs without extracting or writing')
    parser.add_argument('--config', type=Path, help='Single-image YAML, including explicit arc/trace configurations')
    parser.add_argument('--input', type=Path, help='Override input (relative to current working directory)')
    parser.add_argument('--output-dir', type=Path, help='Override output directory; reruns replace products')
    parser.add_argument('--trace-from', type=Path, help='Saved *_trace.json (relative to current directory)')
    parser.add_argument('--no-plot', action='store_true')
    args = parser.parse_args(argv)
    if bool(args.date) == bool(args.config):
        parser.error('Specify either a date or --config for a single image')
    if args.date and (args.input is not None or args.trace_from is not None):
        parser.error('--input and --trace-from apply to single-image --config mode')
    if args.config and (args.objects is not None or args.list):
        parser.error('--objects and --list apply to date mode')
    # CLI exports use the same plotting function as the notebook.
    import matplotlib
    matplotlib.use('Agg')
    try:
        if args.date:
            if args.list:
                plan = plan_night(args.date, args.objects, settings_path=args.settings, output_dir=args.output_dir)
                _print_plan(plan)
                print(f'処理対象: {len(plan.jobs)} 枚 / 対象外・除外: {len(plan.ignored)} 枚')
                return 0
            directory, day = nightly_output(args.date, args.settings, args.output_dir)

            def extract_night(console):
                plan = plan_night(day, args.objects, settings_path=args.settings, output_dir=args.output_dir, update_obslog=True)
                _print_plan(plan)
                batch = run_night(plan, make_plot=not args.no_plot, stage=console.stage)
                _print_batch_summary(batch, console)
                return int(any(r.error for r in batch.records))

            return logged_run(directory, day, '02 一次元抽出', extract_night)

        cfg = yaml.safe_load(args.config.read_text())
        if not isinstance(cfg, dict):
            raise ValueError('Configuration must be a mapping')
        for key in ['input', 'output_dir', 'trace_from']:
            value = getattr(args, key)
            if value is not None:
                cfg[key] = str(value.resolve())
        if args.trace_from is not None:
            cfg.pop('trace', None)
        parent = args.config.resolve().parent
        source = (parent/Path(cfg['input']).expanduser()).resolve()
        directory = (parent/Path(cfg['output_dir']).expanduser()).resolve()
        if cfg.get('read_only_root') and directory.is_relative_to((parent/Path(cfg['read_only_root']).expanduser()).resolve()):
            raise ValueError('Output directory lies inside the read-only data root')

        def extract_single(console):
            console.say(f'一次元抽出  {source.name}')
            spectrum, paths = run_extraction(cfg, config_parent=parent, make_plot=not args.no_plot)
            print(f"[OK] {spectrum.metadata['object']}: {spectrum.qa['usable_columns']} native pixels; {spectrum.qa['state']}")
            for note in spectrum.qa['warnings']:
                print(f'  Note: {note}')
            for label, path in paths.items():
                print(f'{label}: {path}')
            console.say(f'  {source.name}  抽出・保存')
            return 0

        return logged_run(directory, _single_day(source), '02 単画像の一次元抽出', extract_single)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, yaml.YAMLError) as exc:
        print(f'CLI設定またはログを確認してください: {exc}', file=sys.stderr)
        return 2

if __name__ == '__main__':
    raise SystemExit(main())
