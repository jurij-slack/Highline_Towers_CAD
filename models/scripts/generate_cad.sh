#!/usr/bin/env bash
set -euo pipefail
project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
conda_bin="${CONDA_EXE:-/home/jurij/miniconda3/bin/conda}"
cd "$project_root"
# Offscreen view providers retain colors and visibility; set HIGHLINE_VIEW=0 to skip.
export HIGHLINE_VIEW="${HIGHLINE_VIEW:-1}"
if [[ "$HIGHLINE_VIEW" == 1 ]]; then
  export QT_QPA_PLATFORM="${QT_QPA_PLATFORM:-offscreen}"
  export XDG_CACHE_HOME="${XDG_CACHE_HOME:-/tmp/highline-freecad-cache}"
fi
exec "$conda_bin" run --no-capture-output -n freecad_env python src/generate_model.py
