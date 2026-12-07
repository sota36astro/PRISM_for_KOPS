"""Rebuild the archive from the current stage 01 runs without reducing images."""
import json
from pathlib import Path

from .cli_help import ObservationParser
from .dark import PreprocessingRun
from .dark_archive import refresh_archive
from .observations import DEFAULT_SETTINGS
from .products import preprocess_index


def main(argv=None):
    parser = ObservationParser(
        description='Rebuild the master dark archive from the darks saved by step 01.',
        example='./scripts/rebuild_master_dark.py 261006 --combine',
    )
    parser.add_argument('date', metavar='DATE', help='Observation date to use for the archive settings, such as 261006')
    parser.add_argument('--settings', type=Path, metavar='FILE', default=DEFAULT_SETTINGS,
                        help='Settings file (default: main_param.yaml)')
    parser.add_argument('--combine', action='store_true',
                        help='Combine master darks with matching exposure times and detector settings')
    args = parser.parse_args(argv)
    try:
        run = PreprocessingRun(args.date, settings_path=args.settings, require_input=False)
        if run.archive_dir is None:
            raise ValueError('master_archive is disabled')
        manifests = []
        directories = () if args.combine else sorted(run.work_root.glob('[0-9]'*6))
        for directory in directories:
            candidates = set(directory.glob('stage01_runs/*/manifest.json'))
            candidates.update(directory.glob('records/01_preprocess/*/manifest.json'))
            index = preprocess_index(directory)
            if index.is_file():
                candidates.add(Path(json.loads(index.read_text())['manifest']))
            for candidate in sorted(candidates, key=lambda p: p.stat().st_mtime_ns, reverse=True):
                record = json.loads(candidate.read_text())
                if any(row['source_kind'].startswith('local_') for row in record['masters']):
                    manifests.append(candidate)
                    break
        summary = refresh_archive(run, manifests, combine=True if args.combine else None)
    except (ValueError, OSError, KeyError) as exc:
        parser.exit(2, f'{exc}\n')
    print(f'個別マスターダーク {summary["sources"]} 枚 / 外部保管 {summary["external"]} 枚')
    if summary['combine']:
        print(f'アーカイブ合成版 {summary["masters"]} 種類 / 検出器温度なし {summary["temperature_unknown"]} 枚')
        if not summary['masters']:
            print('同じ露光時間と検出器条件・温度帯を満たすマスターの組がありません。')
    else:
        print('アーカイブ合成は停止中')
    print(summary['directory'])
    return 0
