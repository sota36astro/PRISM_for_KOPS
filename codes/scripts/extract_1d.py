#!/usr/bin/env python3
"""Run from a checkout without installing the package."""
from _project_python import ensure_project_python
ensure_project_python()

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'))
from kops.cli import main

if __name__ == '__main__':
    raise SystemExit(main())
