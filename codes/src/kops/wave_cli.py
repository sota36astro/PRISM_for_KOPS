import argparse
from pathlib import Path

from .observations import DEFAULT_SETTINGS
from .reduction_log import logged_run, nightly_output
from .wave_workflow import prepare_wave, run_wave


def main(argv=None):
    parser = argparse.ArgumentParser(description='03 波長校正（He+Ar 比較灯、ネイティブピクセル）')
    parser.add_argument('date')
    parser.add_argument('--objects', nargs='+')
    parser.add_argument('--settings', type=Path, default=DEFAULT_SETTINGS)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--line-list', type=Path, help='Air wavelength CSV; relative to current directory')
    parser.add_argument('--lamp-file', help='Select a specific stage 01 lamp filename')
    parser.add_argument('--no-plot', action='store_true')
    parser.add_argument('--list', action='store_true')
    args = parser.parse_args(argv)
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
        night = prepare()
        ready = sum(job['ready'] for job in night.jobs)
        console.say(f'比較灯候補 {len(night.lamps)} 枚 / 02抽出済み {ready} / {len(night.jobs)} 枚')
        if night.jobs and not ready:
            console.say('02の一次元抽出を実行してから03を再実行してください')
        rows = run_wave(night, make_plot=not args.no_plot, console=console)
        saved, skipped, failed = (sum(r['status']==s for r in rows) for s in ('saved','skipped','failed'))
        console.say(f'保存 {saved} 枚（要確認） / 02未完了 {skipped} 枚 / 校正失敗 {failed} 枚')
        console.say(f'出力  {night.output}')
        if not args.no_plot:
            console.say(f'確認図  {night.figure_dir}')
        return 0 if saved and not failed else 1
    try:
        directory, day = nightly_output(args.date, args.settings)
        if args.list:
            night = prepare()
            for job in night.jobs:
                print(job['spectrum'].name, 'ready' if job['ready'] else 'skip (stage 02)')
            print('比較灯候補', ', '.join(p.name for p in night.lamps) or 'なし')
            return 0
        return logged_run(directory, day, '03 波長校正', process)
    except (ValueError, OSError, TypeError, KeyError) as exc:
        parser.exit(2, f'{exc}\n')
