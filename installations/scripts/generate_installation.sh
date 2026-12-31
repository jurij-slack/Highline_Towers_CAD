#!/usr/bin/env bash
set -euo pipefail
exec /usr/bin/python3 -Bu "$(dirname "$0")/generate_installation.py" "$@"
