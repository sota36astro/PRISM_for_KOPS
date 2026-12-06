#!/usr/bin/env bash
# Recreate the locked project environment and register its dedicated kernel.
set -euo pipefail
project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_dir"
if ! command -v uv >/dev/null 2>&1; then
    echo 'uv is required. See docs/environment.md for installation and setup.' >&2
    exit 2
fi
export UV_PROJECT_ENVIRONMENT="$project_dir/.venv"
uv sync --locked --all-extras
uv run --no-sync python scripts/register_kernel.py "$@"
echo 'Ready. Start Jupyter with: uv run --locked --all-extras jupyter lab'
