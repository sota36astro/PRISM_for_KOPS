"""Terminal summaries and an append-only transcript for the reduction CLIs."""
from contextlib import redirect_stderr, redirect_stdout
from datetime import datetime
from pathlib import Path
import sys
import traceback

import yaml

from .observations import _date_directories, _resolve, load_settings, normalize_date


def nightly_output(date, settings_path, override=None, *, use_night_file=True):
    day = normalize_date(date)
    settings, parent, _ = load_settings(settings_path, date=day if use_night_file else None)
    _, relative = _date_directories(settings, day)
    directory = _resolve(override, Path.cwd()) if override else (_resolve(settings['work_root'], parent)/relative).resolve()
    night = {normalize_date(k): v for k, v in settings.get('observations', {}).items()}.get(day, {})
    for value in (settings['data_root'], night.get('read_only_root', settings['data_root'])):
        root = _resolve(value, parent)
        if directory == root or root in directory.parents:
            raise ValueError('Output directory lies inside the read-only data root')
    return directory, day


class ReductionConsole:
    def __init__(self, terminal, log):
        self.terminal = terminal
        self.log = log

    def say(self, message):
        print(message, file=self.terminal, flush=True)
        print(message, file=self.log, flush=True)

    def stage(self, label):
        self.say(label)
        return self.progress

    def progress(self, items):
        total = len(items)
        if not self.terminal.isatty() or not total:
            yield from items
            return
        def draw(count):
            filled = 16*count//total
            self.terminal.write(f"\r  [{'#'*filled}{'-'*(16-filled)}] {count}/{total}")
            self.terminal.flush()
        draw(0)
        try:
            for count, item in enumerate(items, 1):
                yield item
                draw(count)
        finally:
            print(file=self.terminal, flush=True)

    def ask(self, prompt):
        self.say(prompt)
        answer = input('')
        print(answer, file=self.log)
        return answer


def logged_run(directory, day, stage, process):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory/f'KOPS_reduction_{day}.log'
    terminal = sys.stdout
    with path.open('a', encoding='utf-8', buffering=1) as stream:
        console = ReductionConsole(terminal, stream)
        with redirect_stdout(stream), redirect_stderr(stream):
            print(f'\n===== {datetime.now().astimezone().isoformat(timespec="seconds")} =====')
            console.say(f'# {stage}  {day}')
            console.say(f'ログ  {path}')
            try:
                code = process(console)
            except (OSError, ValueError, KeyError, TypeError, RuntimeError, yaml.YAMLError) as exc:
                print(f'{type(exc).__name__}: {exc}')
                for note in getattr(exc, '__notes__', []):
                    print(note)
                console.say('処理失敗（詳細はログ）')
                code = 2
            except Exception:
                traceback.print_exc(file=stream)
                console.say('処理失敗（詳細はログ）')
                code = 2
            except KeyboardInterrupt:
                console.say('処理を中断しました')
                code = 130
            print(f'終了コード {code}', flush=True)
            return code
