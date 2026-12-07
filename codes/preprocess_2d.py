#!/usr/bin/env python3
"""Run stage 01 in the dedicated project environment."""
from scripts._project_python import ensure_project_python
ensure_project_python()
from kops.dark_cli import main

if __name__ == '__main__':
    raise SystemExit(main())
