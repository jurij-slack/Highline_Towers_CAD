#!/usr/bin/env bash
set -euo pipefail
project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
conda_bin="${CONDA_EXE:-/home/jurij/miniconda3/bin/conda}"
cd "$project_root"
python3 -m unittest discover -s tests
exec "$conda_bin" run --no-capture-output -n freecad_env python src/validate_cad.py
