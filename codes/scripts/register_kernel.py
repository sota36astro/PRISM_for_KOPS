#!/usr/bin/env python3
"""Register only this project's .venv, protecting unrelated named kernels."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--name', default='kops-analysis')
    parser.add_argument('--display-name', default='Python (KOPS analysis)')
    args = parser.parse_args(argv)
    project = Path(__file__).resolve().parents[1]
    expected = project/'.venv'
    if Path(sys.prefix).resolve() != expected.resolve():
        parser.error('Run using this project environment: uv run --locked --all-extras python scripts/register_kernel.py')
    from jupyter_client.kernelspec import KernelSpecManager
    manager = KernelSpecManager()
    if args.name in manager.find_kernel_specs():
        existing = manager.get_kernel_spec(args.name)
        # Compare the lexical environment path: resolving a Python symlink would
        # misleadingly make different venvs look like the same system Python.
        executable = Path(os.path.abspath(existing.argv[0]))
        same_environment = expected == executable or expected in executable.parents
        # Recognize the authorized move from this project's root into codes/.
        old_root = existing.env.get('KOPS_PROJECT_ROOT') if existing.env else None
        old_environment = project.parent/'.venv'
        layout_migration = (project.name == 'codes' and old_root == str(project.parent)
                            and old_environment in executable.parents)
        if not same_environment and not layout_migration:
            parser.error(f'Kernel {args.name!r} belongs to {executable}; use another --name')
    completed = subprocess.run([sys.executable, '-m', 'ipykernel', 'install', '--user',
        '--name', args.name, '--display-name', args.display_name], check=True, capture_output=True, text=True)
    print(completed.stdout.strip())
    spec = KernelSpecManager().get_kernel_spec(args.name)
    path = Path(spec.resource_dir)/'kernel.json'
    data = json.loads(path.read_text())
    if '-I' not in data['argv']:
        data['argv'].insert(1, '-I')
    data.setdefault('env', {}).update(KOPS_PROJECT_ROOT=str(project), PYTHONNOUSERSITE='1')
    path.write_text(json.dumps(data, indent=2)+'\n')
    print(f'Kernel interpreter: {sys.executable}')
    print(f'Kernel specification: {path}')
    return 0


if __name__=='__main__':
    raise SystemExit(main())
