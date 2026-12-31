#!/usr/bin/env bash
set -eu
exec /usr/bin/python3 -B "$(dirname "$0")/site_editor.py" "$@"
