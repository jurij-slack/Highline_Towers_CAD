#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
cache=$(mktemp -d)
trap 'rm -rf -- "$cache"' EXIT
export MPLCONFIGDIR="$cache/matplotlib" PYTHONDONTWRITEBYTECODE=1
/usr/bin/python3 -Bu scripts/validate_surroundings.py "$@"
