#!/usr/bin/env python3
"""Run the four reduction commands for one observing night."""
from pathlib import Path
import subprocess
import sys

from scripts._project_python import ensure_project_python

ensure_project_python()

from kops.cli_help import ObservationParser
from kops.observations import DEFAULT_SETTINGS, normalize_date


def main(argv=None):
    parser = ObservationParser(
        description='Run steps 01 through 04 for one night, using the saved settings for that night.',
        example='./prism_KOPS.py 261006 --plot',
    )
    parser.add_argument('date', metavar='DATE', help='Observation date in YYMMDD format, such as 261006')
    parser.add_argument('--settings', type=Path, metavar='FILE', default=DEFAULT_SETTINGS,
                        help='Settings file shared by all four steps (default: main_param.yaml)')
    parser.add_argument('--plot', action='store_true', help='Open the calibrated spectra after steps 03 and 04')
    parser.add_argument('--standard', metavar='NAME', help='Use this standard star in step 04')
    args = parser.parse_args(argv)
    try:
        day = normalize_date(args.date)
    except ValueError as exc:
        parser.error(str(exc))

    plots = ['--plot'] if args.plot else []
    standard = ['--standard', args.standard] if args.standard else []
    steps = (
        ('preprocess_2d.py', []),
        ('extract_1d.py', []),
        ('calibrate_wavelength.py', plots),
        ('calibrate_flux.py', plots + standard),
    )
    codes = Path(__file__).resolve().parent
    common = [day, '--settings', str(args.settings.expanduser().resolve())]
    incomplete = []
    for index, (script, options) in enumerate(steps, 1):
        print(f'\n[{index}/4] {script}', flush=True)
        try:
            status = subprocess.run([sys.executable, str(codes/script), *common, *options], check=False).returncode
        except KeyboardInterrupt:
            print('Run interrupted.', file=sys.stderr)
            return 130
        except OSError as exc:
            print(f'Could not start {script}: {exc}', file=sys.stderr)
            return 2
        if status == 1:
            incomplete.append(f'{index:02}')
            print(f'Step {index:02} reported incomplete results. See the step summary and the night log.', flush=True)
        elif status:
            print(f'Stopped at step {index:02}. See the messages above and the night log.', file=sys.stderr)
            return status if status > 0 else 128 - status
    if incomplete:
        print(f'Finished with incomplete results in steps {", ".join(incomplete)}. See the night log.')
        return 1
    print('All four steps completed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
