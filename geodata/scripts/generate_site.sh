#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
cache=$(mktemp -d)
trap 'rm -rf -- "$cache"' EXIT
export MPLCONFIGDIR="$cache/matplotlib" PYTHONDONTWRITEBYTECODE=1
geo() { /usr/bin/python3 -B "$@"; }
cad() {
    QT_QPA_PLATFORM=offscreen LIBGL_ALWAYS_SOFTWARE=1 XDG_CACHE_HOME="$cache" \
      "${CONDA_EXE:-conda}" run -n freecad_env --no-capture-output python -Bu scripts/generate_site.py "$@"
}
validate_geometry() {
    PYTHONPATH="$PWD/scripts" geo -m unittest discover -s tests -p test_phase2.py -v
    geo scripts/validate_site_model.py
}
case "${1:-all}" in
    all)
        geo scripts/preserve_site.py before "$cache/inputs.json"
        geo scripts/verify_site.py
        geo scripts/prepare_terrain.py
        validate_geometry
        cad
        geo scripts/preserve_site.py after "$cache/inputs.json"
        geo scripts/validate_site_model.py --report
        ;;
    prepare) geo scripts/prepare_terrain.py ;;
    validate) validate_geometry ;;
    cad) cad ;;
    reopen) cad --verify ;;
    report) geo scripts/validate_site_model.py --report ;;
    *) echo "Use all, prepare, validate, cad, reopen or report" >&2; exit 2 ;;
esac
