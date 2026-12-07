"""Stage 04 CLI."""
from pathlib import Path

from .cli_help import ObservationParser
from .flux_workflow import DEGREES, apply_flux, prepare_flux
from .observations import DEFAULT_SETTINGS
from .reduction_log import logged_run, nightly_output


def choose_degree(console, trial):
    choices = '/'.join(str(degree) for degree in trial.candidates)
    example = next(iter(trial.candidates))
    has_default = trial.degree in trial.candidates
    actions = f'Enter = {trial.degree}, q = quit' if has_default else 'q = quit'
    prompt = (f'Choose the fit degree after reviewing the plot [{choices}] ({actions}).'
              f'\nExample: {example}')
    while True:
        try:
            value = console.ask(prompt)
        except EOFError:
            return None
        value = value.strip()
        if value.casefold() == 'q':
            return None
        if not value and has_default:
            return trial.degree
        if value.isdecimal() and int(value) in trial.candidates:
            return int(value)
        console.say(f'Available degrees: {choices}')


def main(argv=None):
    parser = ObservationParser(
        description='04: Use a standard star to calibrate the brightness of each spectrum.',
        example='./calibrate_flux.py 261006 --plot',
    )
    parser.add_argument('date', metavar='DATE', help='Observation date in YYMMDD format, such as 261006')
    parser.add_argument('--objects', nargs='+', metavar='NAME', help='Save final spectra only for these FITS object names')
    parser.add_argument('--settings', type=Path, metavar='FILE', default=DEFAULT_SETTINGS,
                        help='Settings file (default: main_param.yaml)')
    parser.add_argument('--output-dir', type=Path, metavar='DIR', help='Save the results in this folder')
    parser.add_argument('--wave-dir', type=Path, metavar='DIR', help='Find step 03 results in this folder')
    parser.add_argument('--standard', metavar='NAME', help='Use this standard star or a specific step 03 FITS file')
    parser.add_argument('--reference', type=Path, metavar='FILE', help='Read the standard star reference from this file')
    parser.add_argument('--reference-format', choices=['calspec', 'eso', 'iraf_ab'], help='Format of the reference file')
    parser.add_argument('--degree', type=int, choices=DEGREES, help='Set the fit degree (normally read from the settings)')
    parser.add_argument('--no-coadd', action='store_true', help='Use one standard and save only individual spectra')
    parser.add_argument('--coadd-exclude', nargs='+', metavar='FITS', help='Leave these step 03 files out of the combined spectrum')
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--review', action='store_true', help='Show the response fits and ask which degree to use')
    modes.add_argument('--compare-only', action='store_true', help='Save the response fit comparison and stop there')
    parser.add_argument('--plot', action='store_true', help='Open the final calibrated spectra after saving')
    args = parser.parse_args(argv)
    if args.compare_only and args.plot:
        parser.error('--plot needs final calibrated spectra. Omit --compare-only to save them.')
    options = {key: getattr(args, key) for key in ('standard', 'reference_format', 'degree')
               if getattr(args, key) is not None}
    if args.no_coadd:
        options['coadd'] = False
    if args.coadd_exclude:
        options['coadd_exclude'] = args.coadd_exclude
    if args.reference:
        options['reference'] = str(args.reference.expanduser().resolve())

    def process(console):
        import matplotlib
        matplotlib.use('Agg')
        from .flux_review import rms_label, save_comparison, save_spectrum_overview

        console.say('Fitting the standard-star response')
        trial = prepare_flux(args.date, args.objects, settings_path=args.settings,
                             output_dir=args.output_dir, wave_dir=args.wave_dir, options=options)
        figure = save_comparison(trial)
        selection = trial.standard_checks['selection']
        print(f'Standard selection: {selection}')
        chosen = selection['selected']
        gaps = []
        if chosen['time_minutes'] is not None:
            gaps.append(f"{chosen['time_minutes']:.1f} min time gap")
        if chosen['airmass'] is not None:
            gaps.append(f"{chosen['airmass']:.3f} airmass gap")
        details = f" (median: {', '.join(gaps)})" if gaps else ''
        console.say(f"Standard ({selection['mode']}): {chosen['object']}{details}")
        console.say('Standard exposures: ' + ', '.join(exp['path'].name for exp in trial.standards))
        for entry in trial.standard_checks['exposures']:
            if not entry['used']:
                console.say(f'  Excluded from response fit: {entry["file"]}')
        for degree in DEGREES:
            if degree not in trial.candidates:
                console.say(f'  Degree {degree}: too few usable bands')
                continue
            summary = trial.candidates[degree].summary()
            console.say(f'  Degree {degree}: fit RMS {rms_label(summary["fit_rms_pct"])}'
                        f' / held-out band RMS {rms_label(summary["prediction_rms_pct"])}')
        if args.review:
            console.show_figure(figure, label='Response comparison plot')
        else:
            console.say(f'Response comparison plot: {figure}')
        if args.compare_only:
            return 0
        degree = choose_degree(console, trial) if args.review else trial.degree
        if degree is None:
            console.say('Comparison plot saved.')
            return 0
        if degree not in trial.candidates:
            console.say('The selected degree is unavailable. Choose another with --degree or --review.')
            return 2
        console.say(f'Using degree {degree}')
        rows = apply_flux(trial, degree)
        pages = save_spectrum_overview(trial, rows, degree)
        for row in rows:
            print(row)
            if row['status'] == 'saved':
                console.say(f'  Saved: {Path(row["product"]).name}')
            if row['status'] == 'coadded':
                console.say(f'  Combined: {Path(row["product"]).name} ({len(row["inputs"])} exposures)')
        saved, skipped, failed = (sum(row['status'] == s for row in rows) for s in ('saved','skipped','failed'))
        combined = sum(row['status'] == 'coadded' for row in rows)
        console.say(f'Saved: {saved} individual, {combined} combined (provisional) | Skipped: {skipped} | Failed: {failed}')
        console.say(f'FITS and text output: {trial.output}')
        console.say(f'Calibration records: {trial.records_dir}')
        if args.objects and not saved:
            console.say('No spectra were saved for the requested targets. Check step 03 and the night log.')
        if args.plot and pages:
            console.show_overview(pages, label='Flux-calibrated spectra')
        return 0 if saved and not failed else 1

    try:
        directory, day = nightly_output(args.date, args.settings, args.output_dir)
    except (ValueError, OSError, TypeError, KeyError) as exc:
        parser.exit(2, f'{exc}\n')
    return logged_run(directory, day, '04 Flux Calibration', process)
