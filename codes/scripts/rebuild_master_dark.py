#!/usr/bin/env python3
"""Run the master dark archive with the checkout's Python environment."""
from _project_python import ensure_project_python
ensure_project_python()

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'))
from kops.dark_archive_cli import main

if __name__ == '__main__':
    raise SystemExit(main())
