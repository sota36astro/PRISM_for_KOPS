from pathlib import Path

from .cli_help import ObservationParser
from .observations import DEFAULT_SETTINGS
from .reduction_log import logged_run, nightly_output
from .wave_workflow import prepare_wave, run_wave


def main(argv=None):
    parser = ObservationParser(
        description='03: Use a lamp spectrum to put a wavelength scale on the extracted spectra.',
        example='./calibrate_wavelength.py 261006 --plot',
    )
    parser.add_argument('date', metavar='DATE', help='Observation date in YYMMDD format, such as 261006')
    parser.add_argument('--objects', nargs='+', metavar='NAME', help='Process only these targets by FITS object name')
    parser.add_argument('--settings', type=Path, metavar='FILE', default=DEFAULT_SETTINGS,
                        help='Settings file (default: main_param.yaml)')
    parser.add_argument('--output-dir', type=Path, metavar='DIR', help='Save the results in this folder')
    parser.add_argument('--line-list', type=Path, metavar='CSV', help='Use this table of known lamp wavelengths')
    parser.add_argument('--lamp-file', metavar='FITS', help='Use this lamp image from step 01')
    plots = parser.add_mutually_exclusive_group()
    plots.add_argument('--plot', action='store_true', help='Open the calibrated spectra after saving')
    plots.add_argument('--no-plot', action='store_true', help='Skip saving plots')
    parser.add_argument('--list', action='store_true', help='Show which spectra are ready without processing them')
    args = parser.parse_args(argv)
    if args.list and args.plot:
        parser.error('--plot needs a calibration run. Omit --list to run it.')
    options = {}
    if args.line_list:
        options['line_list'] = str(args.line_list.resolve())
    if args.lamp_file:
        options['lamp_file'] = args.lamp_file
    def prepare():
        return prepare_wave(args.date, args.objects, settings_path=args.settings,
                            output_dir=args.output_dir, options=options)
    def process(console):
        import matplotlib
        matplotlib.use('Agg')
        from .wave_review import save_spectrum_overview

        night = prepare()
        ready = sum(job['ready'] for job in night.jobs)
        console.say(f'Lamp images: {len(night.lamps)} | Stage 02 spectra: {ready}/{len(night.jobs)}')
        if night.jobs and not ready:
            console.say('Run stage 02 (1D extraction) before retrying stage 03.')
        rows = run_wave(night, make_plot=not args.no_plot, console=console)
        saved, skipped, failed = (sum(r['status']==s for r in rows) for s in ('saved','skipped','failed'))
        console.say(f'Saved: {saved} (review recommended) | Skipped: {skipped} | Failed: {failed}')
        console.say(f'Output: {night.output}')
        if not args.no_plot:
            pages = save_spectrum_overview(night, rows)
            console.say(f'Review plots: {night.figure_dir}')
            if args.plot:
                console.show_overview(pages, label='Wavelength-calibrated spectra')
        return 0 if saved and not failed else 1
    try:
        directory, day = nightly_output(args.date, args.settings, args.output_dir)
        if args.list:
            night = prepare()
            for job in night.jobs:
                print(job['spectrum'].name, 'ready' if job['ready'] else 'skip (stage 02)')
            print('Lamp images:', ', '.join(p.name for p in night.lamps) or 'none')
            return 0
        return logged_run(directory, day, '03 Wavelength Calibration', process)
    except (ValueError, OSError, TypeError, KeyError) as exc:
        parser.exit(2, f'{exc}\n')
