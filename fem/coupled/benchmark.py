"""Measure memory after releasing substep buffers and check unchanged physics."""

import argparse
import filecmp
import json
from pathlib import Path

from .study import RUNS
from .verify import table


def compare(name, repeated):
    original = RUNS / name
    new = repeated / name
    # Compare every sampled scalar and spatial field, including event history.
    for field in ("q", "output", "position", "ledger.npz"):
        if not filecmp.cmp(original / field, new / field, shallow=False):
            raise ArithmeticError(("Different accepted trajectory", name, field))
    a, b = [json.loads((d / "run.json").read_text()) for d in (original, new)]
    if a["events"] != b["events"]:
        raise ArithmeticError(("Different event sequence", name))
    return {
        "case": name,
        "original_MiB": a["performance"]["rss_MiB"],
        "repeat_MiB": b["performance"]["rss_MiB"],
        "repeat_wall_s": b["performance"]["wall"],
        "repeat_rate": b["performance"]["rate"],
        "identical": True,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("repeated", type=Path)
    args = p.parse_args()
    table("benchmark", [compare(n, args.repeated) for n in ("coarse", "standing")])
