#!/usr/bin/python3
"""Check an installation and print geometric results without launching an editor."""
import argparse
import json
import sys

from installation_config import EXISTING, Installation


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", default=EXISTING)
    parser.add_argument("--json", action="store_true", help="Include site coordinates and metrics")
    args = parser.parse_args()
    try:
        plan = Installation.load(args.path)
    except (ValueError, OSError, OverflowError) as exc:
        print("error", exc, file=sys.stderr)
        return 1
    if args.json:
        print(json.dumps(plan.resolved(), indent=2, allow_nan=False))
    else:
        print(plan.data["name"], "•", len(plan.positions), "sites •", len(plan.lines), "connections")
        for issue in plan.issues:
            print(*issue, sep="  ")
        print("Schema and references checked. Planning geometry only.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
