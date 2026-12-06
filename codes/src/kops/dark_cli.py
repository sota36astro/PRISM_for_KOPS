"""Date-based CLI for stage 01 two-dimensional preprocessing."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import yaml

from .dark import PreprocessingRun
from .observations import DEFAULT_SETTINGS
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


def _residual_limit(value):
    if value.casefold() in ('none', 'null'):
        return None
    return float(value)


def _print_dark_quality(run):
    _heading('dark画像の品質 — slit外の上下端')
    print('画像                         採否       下端       上端  理由')
    for item in run.exposures:
        row = run.dark_records.get(item.path)
        if row is None:
            continue
        print(f"{item.path.name:27s} {'採用' if row['accepted'] else '除外':4s} "
              f"{row['lower_median']:9.2f} {row['upper_median']:9.2f}  {row['reason']}")
    print('\n※ 基準式は装置ごとの経験式です。普遍的な暗電流の理論式ではありません。')


def _print_results(run):
    _heading('対象・標準星・比較灯の品質')
    for row in run.result_table():
        stats = row.get('residual_stats', {})
        print(f"[{row['status']}] {Path(row['input']).name} ({row['object']})")
        print(f"  master: {row.get('master', 'なし')}; source: {row.get('master_source', 'なし')}")
        if row.get('master_source') in ('archive', 'library'):
            print(f"  保管マスターの観測日: {row['master_night']}")
        def value(key):
            number = stats.get(key)
            return f'{number:.3f}' if number is not None else '未測定'
        print(f"  減算後のslit外: 下端={value('lower_median')} / 上端={value('upper_median')}")
        print(f"  理由: {row['reason']}\n")


def _dark_decisions(run, console):
    for path, row in run.dark_records.items():
        console.say(f"  {path.name}  ダーク品質 {'採用' if row['accepted'] else '除外'}")


def _image_results(run, console, *, preview=False):
    labels = {'saved': 'ダーク引き・保存', 'failed': 'ダーク引き失敗', 'held': '保留',
              'reduced': 'ダーク引き済' if preview else 'ダーク引き済・保存見送り'}
    for row in run.result_table():
        result = labels[row['status']]
        if row['status'] == 'saved':
            result += ' → '+Path(row['output']).name
        console.say(f"  {Path(row['input']).name} ({row['object']})  {result}")


def main(argv=None):
    parser = argparse.ArgumentParser(description='Stage 01: inspect raw 2D images, combine darks, subtract and quarantine anomalies')
    parser.add_argument('date')
    parser.add_argument('--settings', type=Path, default=DEFAULT_SETTINGS)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--master-source', choices=['auto', 'local', 'library'])
    parser.add_argument('--master', action='append', type=Path, help='Explicitly select an approved external master; repeatable')
    parser.add_argument('--allow-unknown-master-quality', action='store_true', help='Explicitly allow a supplied master without BPM/NVALID')
    parser.add_argument('--residual-limit', type=_residual_limit, default=argparse.SUPPRESS,
                        help='Maximum absolute slit-free residual median in counts, or none to disable')
    parser.add_argument('--edge-rows', type=int)
    parser.add_argument('--edge-trim', type=int)
    parser.add_argument('--review', action='store_true', help='Interactively change dark/image inclusion decisions')
    parser.add_argument('--list', action='store_true', help='Inventory and QC only; do not combine, subtract or save')
    parser.add_argument('--no-archive-update', action='store_true')
    parser.add_argument('--no-plot', action='store_true')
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
        _heading('第01段階 — 2D画像の一次処理')
        print(f'観測日: {run.date}\n入力先: {run.input_dir}\n出力先: {run.output_dir}', flush=True)
        console.say('生画像の読み込み')
        run.scan(update_obslog=True)
        for row in run.scan_errors:
            print(f"読み込み不備: {row['input']}: {row['error']}")
            console.say(f"  {Path(row['input']).name}  読み込み失敗")
        run.assess_darks(progress=console.stage('ダーク品質判定'))
        _print_dark_quality(run)
        _dark_decisions(run, console)
        if args.review:
            text = console.ask('darkの採否変更（filename=include/exclude、複数はカンマ区切り、Enterで変更なし）')
            if text.strip():
                run.assess_darks({**run.cfg.dark_decisions, **_decisions(text)}, progress=console.progress)
                _print_dark_quality(run)
                _dark_decisions(run, console)
        _heading('マスターダーク作成・選択と減算')
        run.build_masters(progress=console.stage('マスターダーク作成'))
        run.reduce_images(progress=console.stage('ダーク引き'))
        for error in run.library_errors:
            print(f"ライブラリ注意: {error['path']}: {error['error']}")
        _print_results(run)
        if args.review:
            _image_results(run, console, preview=True)
            text = console.ask('対象画像の採否変更（filename=include/exclude、複数はカンマ区切り、Enterで変更なし）')
            if text.strip():
                run.reduce_images({**run.cfg.image_decisions, **_decisions(text)}, progress=console.progress)
                _print_results(run)
        console.say('成果物の保存')
        manifest = run.save(diagnostics=not args.no_plot)
        if run.archive_summary:
            console.say(f'個別マスターダークを保管  {run.archive_summary["sources"]} 枚')
            if run.archive_summary['combine']:
                console.say(f'アーカイブ合成版を更新  {run.archive_summary["masters"]} 種類')
        _image_results(run, console)
        rows = run.result_table()
        _heading('実行結果まとめ')
        print(f'対象画像: {len(rows)} 枚')
        counts = {s: sum(r['status'] == s for r in rows) for s in ('saved','reduced','held','failed')}
        console.say(f"保存 {counts['saved']} 枚 / 見送り {counts['reduced']} 枚 / 保留 {counts['held']} 枚 / 失敗 {counts['failed']} 枚")
        print(f'実行記録: {manifest}')
        return int(bool(run.scan_errors or counts['failed']))

    try:
        import matplotlib
        matplotlib.use('Agg')
        if args.list:
            run = PreprocessingRun(args.date, settings_path=args.settings, output_dir=args.output_dir, options=options)
            run.scan()
            run.assess_darks()
            _print_dark_quality(run)
            print(f'生画像: {len(run.exposures)} 枚 / 読み込み不備: {len(run.scan_errors)} 枚')
            return int(bool(run.scan_errors))
        directory, day = nightly_output(args.date, args.settings, args.output_dir)
        return logged_run(directory, day, '01 二次元一次処理', process)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, yaml.YAMLError) as exc:
        print(f'CLI設定またはログを確認してください: {exc}', file=sys.stderr)
        return 2

if __name__ == '__main__':
    raise SystemExit(main())
