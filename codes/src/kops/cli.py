"""Command line front end to the same extraction API used by notebooks."""
from __future__ import annotations

from pathlib import Path
import sys

import yaml

from .cli_help import ObservationParser
from .workflow import run_extraction
from .observations import DEFAULT_SETTINGS, normalize_date, plan_night, run_night
from .reduction_log import logged_run, nightly_output


def _heading(title, *, level=1):
    print(f"\n{'#'*level} {title}\n", flush=True)


def _print_plan(plan):
    _heading('Selected inputs')
    objects = sorted({job['object'] for job in plan.jobs})
    print(f'Date: {plan.date}')
    print(f'Objects: {", ".join(objects)}')
    print(f'Images: {len(plan.jobs)}')
    print(f'Output: {plan.output_dir}')
    _heading('Input files')
    for name in objects:
        jobs = [job for job in plan.jobs if job['object'] == name]
        role = jobs[0]['role']
        print(f'{name} [{role}] ({len(jobs)} images)')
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
    _heading('Run summary')
    print(f'Inputs: {len(results)}')
    print(f'Extracted: {extracted}')
    print(f'Saved: {len(saved)}')
    print(f'Failed: {len(failed)}')

    _heading(f'Saved ({len(saved)})', level=2)
    if saved:
        for row in saved:
            print(f"  [OK] {Path(row['input']).name}  ({row['object']})")
    else:
        print('  None')

    _heading(f'Failed ({len(failed)})', level=2)
    stages = {'load_input_failed': 'Input read', 'fit_trace_failed': 'Trace fit',
              'extract_spectrum_failed': 'Extraction', 'save_failed': 'Save'}
    if failed:
        for row in failed:
            stage = stages.get(row['status'], row['status'])
            print(f"  [Failed: {stage}] {Path(row['input']).name}  ({row['object']})")
            if 'trace_failure' in row['products']:
                print(f"    Review plot: {row['products']['trace_failure']}")
            print(f"    Reason: {row['error'] or row['status']}\n")
    else:
        print('  None')
    for row in results:
        name = Path(row['input']).name
        if row['status'] == 'saved':
            result = 'Extracted and saved -> '+Path(row['products']['spectrum']).name
        else:
            result = stages.get(row['status'], row['status'])+' failed'
        console.say(f"  {name}  {result}")
    console.say(f'Saved: {len(saved)} | Failed: {len(failed)}')
    console.say(f'Output: {batch.plan.spectrum_dir}')
    console.say(f'Run record: {batch.manifest}')
    return results


def _show_review(console, results, filename):
    entries = [(Path(row['input']).name, row['products']) for row in results]
    if filename:
        entries = [entry for entry in entries if entry[0] == filename]
    shown = False
    for key, label in [('diagnostic', 'Extraction plot'), ('trace_failure', 'Trace failure plot')]:
        path = next((products[key] for _, products in entries if key in products), None)
        if path is not None:
            console.show_figure(path, label=label)
            shown = True
    if not shown:
        console.say('No review plot was generated for the selected input.')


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
    parser = ObservationParser(
        description='02: Trace each spectrum on its image and extract it as a 1D spectrum.',
        example='./extract_1d.py 261006 --review',
        usage='%(prog)s DATE [options] | %(prog)s --config FILE [options]',
    )
    parser.add_argument('date', nargs='?', metavar='DATE', help='Observation date in YYMMDD format, such as 261006')
    parser.add_argument('--objects', nargs='+', metavar='NAME', help='Process only these targets by FITS object name')
    parser.add_argument('--settings', type=Path, metavar='FILE', default=DEFAULT_SETTINGS,
                        help='Settings file (default: main_param.yaml)')
    parser.add_argument('--list', action='store_true', help='Show which images would be processed')
    parser.add_argument('--config', type=Path, metavar='FILE', help='Use a YAML file to process a single image')
    parser.add_argument('--input', type=Path, metavar='FITS', help='Use this image with --config')
    parser.add_argument('--output-dir', type=Path, metavar='DIR', help='Save the results in this folder')
    parser.add_argument('--trace-from', type=Path, metavar='JSON', help='Reuse this saved trace with --config')
    plots = parser.add_mutually_exclusive_group()
    plots.add_argument('--no-plot', action='store_true', help='Skip saving review plots')
    plots.add_argument('--review', nargs='?', const='', metavar='FITS',
                       help='Open a saved extraction plot and a trace failure plot, if available. '
                            'Use --review INPUT.fits to show a specific exposure in date mode.')
    args = parser.parse_args(argv)
    if bool(args.date) == bool(args.config):
        parser.error('Specify either a date or --config for a single image')
    if args.date and (args.input is not None or args.trace_from is not None):
        parser.error('--input and --trace-from apply to single-image --config mode')
    if args.config and (args.objects is not None or args.list):
        parser.error('--objects and --list apply to date mode')
    if args.list and args.review is not None:
        parser.error('--review requires running the extraction')
    if args.config and args.review:
        parser.error('Use --review without a filename in single-image --config mode')
    # CLI exports use the same plotting function as the notebook.
    import matplotlib
    matplotlib.use('Agg')
    try:
        if args.date:
            if args.list:
                plan = plan_night(args.date, args.objects, settings_path=args.settings, output_dir=args.output_dir)
                _print_plan(plan)
                print(f'Selected: {len(plan.jobs)} | Excluded: {len(plan.ignored)}')
                return 0
            directory, day = nightly_output(args.date, args.settings, args.output_dir)

            def extract_night(console):
                plan = plan_night(day, args.objects, settings_path=args.settings, output_dir=args.output_dir, update_obslog=True)
                _print_plan(plan)
                if args.review and not any(Path(job['input']).name == args.review for job in plan.jobs):
                    raise ValueError(f'Review input {args.review!r} is not selected. Check --list.')
                batch = run_night(plan, make_plot=not args.no_plot, stage=console.stage)
                results = _print_batch_summary(batch, console)
                if not args.no_plot:
                    console.say(f'Review plots: {plan.output_dir / "figures" / "02_extract"}')
                if args.review is not None:
                    _show_review(console, results, args.review)
                return int(any(r.error for r in batch.records))

            return logged_run(directory, day, '02 1D Extraction', extract_night)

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
            console.say(f'Extracting {source.name}')
            spectrum, paths = run_extraction(cfg, config_parent=parent, make_plot=not args.no_plot, nightly=True)
            print(f"[OK] {spectrum.metadata['object']}: {spectrum.qa['usable_columns']} native pixels; {spectrum.qa['state']}")
            for note in spectrum.qa['warnings']:
                print(f'  Note: {note}')
            for label, path in paths.items():
                print(f'{label}: {path}')
            console.say(f'  {source.name}  Extracted and saved')
            if args.review is not None:
                console.show_figure(paths['diagnostic'], label='Extraction plot')
            return 0

        return logged_run(directory, _single_day(source), '02 1D Extraction (single image)', extract_single)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, yaml.YAMLError) as exc:
        print(f'Check the CLI settings and the run log: {exc}', file=sys.stderr)
        return 2

if __name__ == '__main__':
    raise SystemExit(main())
