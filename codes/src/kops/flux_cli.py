"""Stage 04 CLI."""
import argparse
from pathlib import Path

from .flux_workflow import DEGREES, apply_flux, prepare_flux
from .observations import DEFAULT_SETTINGS
from .reduction_log import logged_run, nightly_output


def choose_degree(console, trial):
    choices = '/'.join(str(degree) for degree in trial.candidates)
    while True:
        try:
            value = console.ask(f'確認図を開き、採用次数を入力 [{choices}] (Enter = {trial.degree}, q = 終了)')
        except EOFError:
            return None
        value = value.strip()
        if value.casefold() == 'q':
            return None
        if not value and trial.degree in trial.candidates:
            return trial.degree
        if value.isdecimal() and int(value) in trial.candidates:
            return int(value)
        console.say(f'利用できる次数は {choices} です')


def main(argv=None):
    parser = argparse.ArgumentParser(description='04 強度校正（標準星からの感度曲線）')
    parser.add_argument('date')
    parser.add_argument('--objects', nargs='+')
    parser.add_argument('--settings', type=Path, default=DEFAULT_SETTINGS)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--wave-dir', type=Path, help='Stage 03 directory if saved at a custom location')
    parser.add_argument('--standard', help='Standard OBJECT for repeated exposures, or one specific stage 03 FITS filename')
    parser.add_argument('--reference', type=Path, help='Local reference table relative to current directory')
    parser.add_argument('--reference-format', choices=['calspec', 'eso', 'iraf_ab'])
    parser.add_argument('--degree', type=int, choices=DEGREES, help='Degree to apply (default: settings or 6)')
    parser.add_argument('--no-coadd', action='store_true', help='Use one standard and save only individual spectra')
    parser.add_argument('--coadd-exclude', nargs='+', metavar='FITS',
                        help='Stage 03 filenames to exclude from the coadd')
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--review', action='store_true', help='Save the plot and prompt for the degree')
    modes.add_argument('--compare-only', action='store_true', help='Save comparison without calibrated FITS')
    args = parser.parse_args(argv)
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
        from .flux_review import rms_label, save_comparison

        console.say('標準星の感度曲線をフィット')
        trial = prepare_flux(args.date, args.objects, settings_path=args.settings,
                             output_dir=args.output_dir, wave_dir=args.wave_dir, options=options)
        figure = save_comparison(trial)
        console.say('採用標準星  ' + ', '.join(exp['path'].name for exp in trial.standards))
        for entry in trial.standard_checks['exposures']:
            if not entry['used']:
                console.say(f'  感度フィットから除外  {entry["file"]}')
        for degree in DEGREES:
            if degree not in trial.candidates:
                console.say(f'  {degree}次  帯域不足')
                continue
            summary = trial.candidates[degree].summary()
            console.say(f'  {degree}次  フィットRMS {rms_label(summary["fit_rms_pct"])}'
                        f' / 保留帯域RMS {rms_label(summary["prediction_rms_pct"])}')
        console.say(f'比較図  {figure}')
        if args.compare_only:
            return 0
        degree = choose_degree(console, trial) if args.review else trial.degree
        if degree is None:
            console.say('確認図を保存しました')
            return 0
        if degree not in trial.candidates:
            console.say('選択した次数は利用できません。--degree または --review で選び直してください')
            return 2
        console.say(f'採用  {degree}次')
        rows = apply_flux(trial, degree)
        for row in rows:
            print(row)
            if row['status'] == 'saved':
                console.say(f'  保存  {Path(row["product"]).name}')
            if row['status'] == 'coadded':
                console.say(f'  合成  {Path(row["product"]).name}（{len(row["inputs"])} 露出）')
        saved, skipped, failed = (sum(row['status'] == s for row in rows) for s in ('saved','skipped','failed'))
        combined = sum(row['status'] == 'coadded' for row in rows)
        console.say(f'個別 {saved} 枚 / 合成 {combined} 枚（暫定） / 保留 {skipped} 件 / 失敗 {failed} 件')
        console.say(f'FITS・テキスト出力  {trial.output}')
        return 0 if saved and not failed else 1

    try:
        directory, day = nightly_output(args.date, args.settings)
    except (ValueError, OSError, TypeError, KeyError) as exc:
        parser.exit(2, f'{exc}\n')
    return logged_run(directory, day, '04 強度校正', process)
