#!/usr/bin/env python3
"""Run stage 03 with the checkout's Python environment."""
from scripts._project_python import ensure_project_python
ensure_project_python()

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent/'src'))
from kops.wave_cli import main

if __name__ == '__main__':
    raise SystemExit(main())
