#!/usr/bin/env python3
"""Create the nightly observation log and editable parameters before reduction."""
import argparse
import csv
from io import StringIO
from pathlib import Path
import sys
import json

from _project_python import ensure_project_python
ensure_project_python()

import yaml
from kops.dark import PreprocessingRun
from kops.night_inventory import role_from_name
from kops.products import product_update
from kops.observations import DEFAULT_SETTINGS
from kops.reduction_log import logged_run, nightly_output


def prepare(date, settings):
    if settings.name != 'main_param.yaml':
        raise ValueError('Choose a main_param.yaml with a sibling default_param.yaml')
    directory, day = nightly_output(date, settings, use_night_file=False)
    return logged_run(directory, day, '準備 観測ログ', lambda console: _prepare(day, settings, console))


def _prepare(date, settings, console):
    run = PreprocessingRun(date, settings_path=settings, use_night_file=False)
    console.say('Raw dataの一覧を取得')
    run.scan()
    run.output_dir.mkdir(parents=True, exist_ok=True)
    night = run.output_dir / 'night_param.yaml'
    roles = {}
    for item in run.exposures:
        name = item.object
        configured = run.profiles.get(name.casefold(), {}).get('role')
        roles[name] = ('lamp' if configured == 'arc' else configured) or role_from_name(name)
    object_lines = ''.join(f'  {json.dumps(name, ensure_ascii=False)}:\n    role: {role}\n' for name, role in roles.items())
    template = f"""# この観測日だけに適用する設定。prepare を再実行すると再生成します。
date: '{run.date}'
notes: |  # 観測・解析メモ。

# 例外を編集した後は01または02から実行してください。
objects:
{object_lines}defaults: {{}}
preprocessing:
  dark_decisions: {{}}
  image_decisions: {{}}
"""
    log = run.output_dir / 'obslog.tsv'
    rows = []
    for item in run.exposures:
        rows.append([item.path.name, item.object, item.seconds, item.timestamp, item.mjd,
                     'raw', '', run.source_hashes[item.path]])
    for entry in run.scan_errors + run.ignored:
        rows.append([Path(entry['input']).name, '', '', '', '',
                     'error' if 'error' in entry else 'ignored', entry.get('error') or entry['reason'], ''])
    header = ['filename', 'object', 'exptime_s', 'utc', 'mjd', 'status', 'detail', 'sha256']
    old = log.read_text() if log.exists() else None
    buf = StringIO()
    writer = csv.writer(buf, delimiter='\t', lineterminator='\n')
    writer.writerow(header)
    writer.writerows(rows)
    text = buf.getvalue()
    if old != text:
        if old is not None:
            def by_name(content):
                return {r['filename']: r for r in csv.DictReader(StringIO(content), delimiter='\t')}
            before, after = by_name(old), by_name(text)
            for label, names in [('追加', after.keys() - before.keys()), ('削除', before.keys() - after.keys()),
                                 ('変更', {n for n in before.keys() & after.keys() if before[n] != after[n]})]:
                if names:
                    print(f'{label}: {", ".join(sorted(names))}')
    with product_update(run.output_dir) as stage:
        (stage/night.name).write_text(template)
        (stage/log.name).write_text(text)
    print(f'観測ログ: {log}（生画像 {len(run.exposures)}枚、読み込み不備 {len(run.scan_errors)}枚）')
    console.say(f'OBJECTの自動ラベルを確認（例外のみ編集）  {night}  (science / standard / lamp / dark)')
    console.say(f'観測ログ・当夜設定を確認  生画像 {len(run.exposures)} 枚 / 読み込み失敗 {len(run.scan_errors)} 枚')
    return int(bool(run.scan_errors))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('date')
    parser.add_argument('--settings', type=Path, default=DEFAULT_SETTINGS)
    args = parser.parse_args()
    try:
        sys.exit(prepare(args.date, args.settings))
    except (OSError, ValueError, TypeError, KeyError, yaml.YAMLError) as exc:
        parser.exit(2, f'準備エラー: {exc}\n')
