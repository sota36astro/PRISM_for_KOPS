"""Date-based CLI for stage 01 two-dimensional preprocessing."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import yaml

from .cli_help import ObservationParser
from .dark import PreprocessingRun
from .observations import DEFAULT_SETTINGS
from .products import product_update
from .reduction_log import logged_run, nightly_output


def _heading(text):
    print(f'\n# {text}\n', flush=True)


def _decisions(text):
    result = {}
    if not text.strip():
        return result
    for piece in text.split(','):
        name, value = piece.strip().rsplit('=', 1)
        if not name or value.strip() not in ('include', 'exclude'):
            raise ValueError('Use filename=include or filename=exclude')
        result[name.strip()] = value.strip()
    return result


def _ask_decisions(console, label, paths):
    names = [path.name for path in paths]
    if not names:
        return {}
    examples = [f'{names[0]}=exclude']
    if len(names) > 1:
        examples.append(f'{names[1]}=include')
    return _decisions(console.ask(
        f'{label}. Use include or exclude. Separate entries with commas. Press Enter to keep the current choices.'
        f'\nExample: {", ".join(examples)}'
    ))


def _residual_limit(value):
    if value.casefold() in ('none', 'null'):
        return None
    return float(value)


def _print_dark_quality(run):
    _heading('Dark-frame quality (outside the slit)')
    print('Image                        Decision       Lower     Upper  Reason')
    for item in run.exposures:
        row = run.dark_records.get(item.path)
        if row is None:
            continue
        print(f"{item.path.name:27s} {'Accepted' if row['accepted'] else 'Excluded':8s} "
              f"{row['lower_median']:9.2f} {row['upper_median']:9.2f}  {row['reason']}")
    print('\nThe reference level is based on measurements from this instrument.')


def _print_results(run):
    _heading('Science, standard and lamp image quality')
    for row in run.result_table():
        stats = row.get('residual_stats', {})
        print(f"[{row['status']}] {Path(row['input']).name} ({row['object']})")
        print(f"  master: {row.get('master', 'none')}; source: {row.get('master_source', 'none')}")
        if row.get('master_source') in ('archive', 'library'):
            print(f"  Archived master date: {row['master_night']}")
        def value(key):
            number = stats.get(key)
            return f'{number:.3f}' if number is not None else 'not measured'
        print(f"  Residual outside slit: lower={value('lower_median')} / upper={value('upper_median')}")
        print(f"  Reason: {row['reason']}\n")


def _dark_decisions(run, console):
    for path, row in run.dark_records.items():
        console.say(f"  {path.name}  Dark {'accepted' if row['accepted'] else 'excluded'}")


def _image_results(run, console, *, preview=False):
    labels = {'saved': 'Dark subtracted and saved', 'failed': 'Dark subtraction failed', 'held': 'Held for review',
              'reduced': 'Dark subtracted' if preview else 'Dark subtracted (not saved)'}
    for row in run.result_table():
        result = labels[row['status']]
        if row['status'] == 'saved':
            result += ' -> '+Path(row['output']).name
        console.say(f"  {Path(row['input']).name} ({row['object']})  {result}")


def _show_quality_review(run, console, name):
    import matplotlib.pyplot as plt

    from .dark_diagnostics import overview_figure

    relative = Path('figures')/'01_preprocess'/run.run_id/'review'/name
    figure = overview_figure(run)
    try:
        with product_update(run.output_dir) as stage:
            path = stage/relative
            path.parent.mkdir(parents=True)
            figure.savefig(path, dpi=130)
    finally:
        plt.close(figure)
    console.show_figure(run.output_dir/relative)


def main(argv=None):
    parser = ObservationParser(
        description='01: Check the raw images and subtract the detector background using dark frames.',
        example='./preprocess_2d.py 261006',
    )
    parser.add_argument('date', metavar='DATE', help='Observation date in YYMMDD format, such as 261006')
    parser.add_argument('--settings', type=Path, metavar='FILE', default=DEFAULT_SETTINGS,
                        help='Settings file (default: main_param.yaml)')
    parser.add_argument('--output-dir', type=Path, metavar='DIR', help='Save the results in this folder')
    parser.add_argument('--master-source', choices=['auto', 'local', 'library'],
                        help='Choose darks from the same night, the archive, or both (auto)')
    parser.add_argument('--master', action='append', type=Path, metavar='FITS',
                        help='Use an approved master dark file. Repeat to add more files.')
    parser.add_argument('--allow-unknown-master-quality', action='store_true',
                        help='Allow a specified master dark without quality information')
    parser.add_argument('--residual-limit', type=_residual_limit, default=argparse.SUPPRESS, metavar='COUNTS',
                        help='Set the maximum leftover background in counts. Use none to disable the limit.')
    parser.add_argument('--edge-rows', type=int, help='Set how many rows to check at each edge of the image')
    parser.add_argument('--edge-trim', type=int, help='Set how many outer rows to skip')
    parser.add_argument('--review', action='store_true', help='Show the plots and ask which images to keep')
    parser.add_argument('--list', action='store_true', help='Check the inputs and dark quality without saving')
    parser.add_argument('--no-archive-update', action='store_true', help='Keep the master dark archive as it is')
    parser.add_argument('--no-plot', action='store_true', help='Skip saving plots')
    args = parser.parse_args(argv)
    if args.review and not sys.stdin.isatty():
        parser.error('--review requires an interactive terminal; notebooks can use decision dictionaries')
    options = {}
    if args.no_archive_update:
        options['master_archive_update'] = False
    if args.master_source:
        options['master_source'] = args.master_source
    if hasattr(args, 'residual_limit'):
        options['residual_limit'] = args.residual_limit
    if args.edge_rows is not None or args.edge_trim is not None:
        options['quality'] = {}
        for name in ('edge_rows', 'edge_trim'):
            value = getattr(args, name)
            if value is not None:
                options['quality'][name] = value
    if args.master:
        options['master_library'] = [dict(path=str(path.expanduser().resolve()), approved=True,
                allow_unknown_quality=args.allow_unknown_master_quality) for path in args.master]
    def process(console):
        run = PreprocessingRun(args.date, settings_path=args.settings, output_dir=args.output_dir, options=options)
        _heading('Stage 01: 2D preprocessing')
        print(f'Date: {run.date}\nInput: {run.input_dir}\nOutput: {run.product_dir}', flush=True)
        console.say(f'Master dark source: {run.cfg.master_source}')
        console.say('Reading raw images')
        run.scan(update_obslog=True)
        for row in run.scan_errors:
            print(f"Read error: {row['input']}: {row['error']}")
            console.say(f"  {Path(row['input']).name}  Read failed")
        run.assess_darks(progress=console.stage('Checking dark quality'))
        _print_dark_quality(run)
        _dark_decisions(run, console)
        if args.review:
            if not args.no_plot:
                _show_quality_review(run, console, 'dark_quality.png')
            decisions = _ask_decisions(console, 'Change dark-frame decisions', run.dark_records)
            if decisions:
                run.assess_darks({**run.cfg.dark_decisions, **decisions}, progress=console.progress)
                _print_dark_quality(run)
                _dark_decisions(run, console)
        _heading('Master dark selection and subtraction')
        run.build_masters(progress=console.stage('Building master darks'))
        run.reduce_images(progress=console.stage('Subtracting darks'))
        for error in run.library_errors:
            print(f"Library warning: {error['path']}: {error['error']}")
        _print_results(run)
        if args.review:
            _image_results(run, console, preview=True)
            if not args.no_plot:
                _show_quality_review(run, console, 'image_quality.png')
            decisions = _ask_decisions(console, 'Change science, standard or lamp image decisions', run.outputs)
            if decisions:
                run.reduce_images({**run.cfg.image_decisions, **decisions}, progress=console.progress)
                _print_results(run)
        console.say('Saving products')
        manifest = run.save(diagnostics=not args.no_plot)
        if run.archive_summary:
            console.say(f'Master darks archived: {run.archive_summary["sources"]}')
            if run.archive_summary['combine']:
                console.say(f'Combined archive masters updated: {run.archive_summary["masters"]}')
        _image_results(run, console)
        rows = run.result_table()
        _heading('Run summary')
        print(f'Input images: {len(rows)}')
        counts = {s: sum(r['status'] == s for r in rows) for s in ('saved','reduced','held','failed')}
        console.say(f"Saved: {counts['saved']} | Not saved: {counts['reduced']} | Held: {counts['held']} | Failed: {counts['failed']}")
        console.say(f'Run record: {manifest}')
        return int(bool(run.scan_errors or counts['failed']))

    try:
        import matplotlib
        matplotlib.use('Agg')
        if args.list:
            run = PreprocessingRun(args.date, settings_path=args.settings, output_dir=args.output_dir, options=options)
            run.scan()
            run.assess_darks()
            _print_dark_quality(run)
            print(f'Raw images: {len(run.exposures)} | Read errors: {len(run.scan_errors)}')
            return int(bool(run.scan_errors))
        directory, day = nightly_output(args.date, args.settings, args.output_dir)
        return logged_run(directory, day, '01 2D Preprocessing', process)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, yaml.YAMLError) as exc:
        print(f'Check the CLI settings and the run log: {exc}', file=sys.stderr)
        return 2

if __name__ == '__main__':
    raise SystemExit(main())
