#!/usr/bin/env python3
"""Run the extraction notebook in its registered, dedicated kernel."""
from __future__ import annotations

import argparse
import ast
from datetime import datetime, timezone
import json
from pathlib import Path
import tempfile
import sys


def main(argv=None):
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
        default=project/'test_outputs/notebook_checks/02_extract_1d.executed.ipynb')
    parser.add_argument('--kernel', default='kops-analysis')
    parser.add_argument('--notebook', type=Path, default=project/'notebooks/02_extract_1d.ipynb')
    parser.add_argument('--processing-output-dir', type=Path, help='Override OUTPUT_DIR in the executed copy only')
    parser.add_argument('--date', help='Override DATE in the executed copy only')
    parser.add_argument('--objects', nargs='+', help='Override OBJECTS in the executed copy only')
    parser.add_argument('--require-cli-match', action='store_true',
                        help='Also require a matching saved CLI extraction')
    args = parser.parse_args(argv)
    if Path(sys.prefix).resolve() != (project/'.venv').resolve():
        parser.error('Use the project .venv to run this check')
    output = args.output.expanduser().resolve()
    source = args.notebook.expanduser().resolve()
    if output == source.resolve() or output.exists():
        parser.error('Choose a fresh output path; source and existing notebooks are protected')
    from jupyter_client.kernelspec import KernelSpecManager
    spec = KernelSpecManager().get_kernel_spec(args.kernel)
    interpreter = Path(spec.argv[0]).absolute()
    if project/'.venv' not in interpreter.parents:
        parser.error('The requested kernel does not use this project environment')
    import nbformat
    from nbclient import NotebookClient
    notebook = nbformat.read(source, as_version=4)
    if args.date is not None or args.objects is not None or args.processing_output_dir is not None:
        settings_cells = [cell for cell in notebook.cells if cell.cell_type == 'code'
                          and cell.source.startswith('DATE =')]
        if len(settings_cells) != 1:
            raise RuntimeError('Cannot locate the notebook date/object settings cell')
        if args.processing_output_dir is not None:
            settings_cells[0].source += '\nOUTPUT_DIR = '+repr(str(args.processing_output_dir.resolve()))+'\n'
        if args.date is not None:
            settings_cells[0].source += '\nDATE = '+repr(args.date)+'\n'
        if args.objects is not None:
            settings_cells[0].source += '\nOBJECTS = '+repr(args.objects)+'\n'
    nbformat.validate(notebook)
    with tempfile.TemporaryDirectory(prefix='kops-notebook-check-') as directory:
        client = NotebookClient(notebook, kernel_name=args.kernel, timeout=120,
            resources={'metadata': {'path': directory}})
        client.execute()
    nbformat.validate(notebook)
    # nbclient intentionally leaves empty code cells unexecuted.
    cells = [cell for cell in notebook.cells if cell.cell_type=='code' and cell.source.strip()]
    assert cells and all(cell.execution_count is not None for cell in cells)
    assert not any(o.output_type=='error' for cell in cells for o in cell.outputs)
    images = sum('image/png' in o.get('data', {}) for cell in cells for o in cell.outputs)
    assert images, 'No inline diagnostic image was produced'
    cli_match = None
    for cell in cells:
        for entry in cell.outputs:
            if entry.output_type != 'stream':
                continue
            for line in entry.text.splitlines():
                if 'same_as_saved_cli' not in line:
                    continue
                value = ast.literal_eval(line)
                cli_match = value['same_as_saved_cli']
    if args.require_cli_match and cli_match is not True:
        raise RuntimeError('Notebook result did not match a saved CLI extraction')
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('x') as stream:
        nbformat.write(notebook, stream)
    report = dict(checked_utc=datetime.now(timezone.utc).isoformat(),
        source=str(source), output=str(output), kernel=args.kernel,
        kernel_interpreter=str(interpreter), code_cells=len(cells), inline_images=images,
        fresh_kernel=True, arbitrary_working_directory=True, same_as_saved_cli=cli_match)
    print(json.dumps(report, indent=2))
    return 0


if __name__=='__main__':
    raise SystemExit(main())
