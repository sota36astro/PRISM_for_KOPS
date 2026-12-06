"""Choose the existing project environment without installing anything."""
from pathlib import Path
import os
import sys


def ensure_project_python():
    project = Path(__file__).resolve().parents[1]
    environment = project/'.venv'
    if Path(sys.prefix).resolve() == environment.resolve():
        return
    interpreter = environment/'bin/python'
    if not interpreter.is_file():
        print(f'専用環境がありません。bash {project}/scripts/setup_environment.sh を実行してください。', file=sys.stderr)
        raise SystemExit(2)
    print(f'専用Pythonへ切り替えます: {interpreter}', file=sys.stderr, flush=True)
    os.execv(str(interpreter), [str(interpreter), str(Path(sys.argv[0]).resolve()), *sys.argv[1:]])
