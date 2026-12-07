"""Terminal summaries and an append-only transcript for the reduction CLIs."""
from contextlib import redirect_stderr, redirect_stdout
from datetime import datetime
import os
from pathlib import Path
import subprocess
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

    def show_figure(self, path, *, label='Review plot'):
        self.say(f'{label}: {path}')
        if sys.platform != 'darwin' and not (os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY')):
            self.say('No display is available. Open the saved plot above.')
            return
        opener = 'open' if sys.platform == 'darwin' else 'xdg-open'
        try:
            viewer = subprocess.Popen(
                [opener, str(Path(path).resolve())], stdin=subprocess.DEVNULL,
                stdout=self.log, stderr=self.log, start_new_session=True,
            )
            status = viewer.wait(timeout=0.5)
        except subprocess.TimeoutExpired:
            return
        except OSError as exc:
            print(f'{opener}: {exc}', file=self.log)
            status = 1
        if status:
            self.say('Could not open the image viewer. Open the saved plot above.')

    def show_overview(self, pages, *, label):
        if not pages:
            self.say('No calibrated spectra to display.')
            return
        if len(pages) > 1:
            self.say(f'All {len(pages)} pages: {pages[0].parent}')
        for i, page in enumerate(pages, start=1):
            page_label = f'{label} ({i}/{len(pages)})' if len(pages) > 1 else label
            self.show_figure(page, label=page_label)

    def ask(self, prompt):
        self.say(prompt)
        answer = input('')
        print(answer, file=self.log)
        return answer


def _log_path(directory, day):
    return Path(directory)/f'KOPS_reduction_{day}.log'


def notebook_run(directory, day, stage, process):
    result = []
    def save(console):
        result.append(process())
        console.say('Notebookの保存完了')
        return 0
    status = logged_run(directory, day, stage, save)
    if status:
        path = _log_path(directory, day)
        raise RuntimeError(f'{stage}のNotebook保存に失敗しました。詳細: {path}')
    return result[0]


def logged_run(directory, day, stage, process):
    path = _log_path(directory, day)
    path.parent.mkdir(parents=True, exist_ok=True)
    terminal = sys.stdout
    with path.open('a', encoding='utf-8', buffering=1) as stream:
        console = ReductionConsole(terminal, stream)
        with redirect_stdout(stream), redirect_stderr(stream):
            print(f'\n===== {datetime.now().astimezone().isoformat(timespec="seconds")} =====')
            console.say(f'# {stage}  {day}')
            print(f'Python: {sys.executable}')
            console.say(f'Log: {path}')
            try:
                code = process(console)
            except (OSError, ValueError, KeyError, TypeError, RuntimeError, yaml.YAMLError) as exc:
                print(f'{type(exc).__name__}: {exc}')
                for note in getattr(exc, '__notes__', []):
                    print(note)
                console.say('Run failed. See the log for details.')
                code = 2
            except Exception:
                traceback.print_exc(file=stream)
                console.say('Run failed. See the log for details.')
                code = 2
            except KeyboardInterrupt:
                console.say('Run interrupted.')
                code = 130
            print(f'Exit code: {code}', flush=True)
            return code
