"""Rebuild the archive from the current stage 01 runs without reducing images."""
import argparse
import json
from pathlib import Path

from .dark import PreprocessingRun
from .dark_archive import refresh_archive
from .observations import DEFAULT_SETTINGS
from .products import preprocess_index


def main(argv=None):
    parser = argparse.ArgumentParser(description='01 マスターダークの再集計')
    parser.add_argument('date', help='Observation date whose archive settings should be used')
    parser.add_argument('--settings', type=Path, default=DEFAULT_SETTINGS)
    args = parser.parse_args(argv)
    try:
        run = PreprocessingRun(args.date, settings_path=args.settings)
        if run.archive_dir is None:
            raise ValueError('master_archive is disabled')
        manifests = []
        for directory in sorted(run.work_root.glob('[0-9]'*6)):
            candidates = set(directory.glob('stage01_runs/*/manifest.json'))
            index = preprocess_index(directory)
            if index.is_file():
                candidates.add(Path(json.loads(index.read_text())['manifest']))
            for candidate in sorted(candidates, key=lambda p: p.stat().st_mtime_ns, reverse=True):
                record = json.loads(candidate.read_text())
                if any(row['source_kind'].startswith('local_') for row in record['masters']):
                    manifests.append(candidate)
                    break
        summary = refresh_archive(run, manifests)
    except (ValueError, OSError, KeyError) as exc:
        parser.exit(2, f'{exc}\n')
    print(f'個別マスターダーク {summary["sources"]} 枚 / 外部保管 {summary["external"]} 枚')
    if summary['combine']:
        print(f'アーカイブ合成版 {summary["masters"]} 種類')
    else:
        print('アーカイブ合成は停止中')
    print(summary['directory'])
    return 0
