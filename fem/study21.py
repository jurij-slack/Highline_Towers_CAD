"""FEM 2.1 controlled comparisons, pretension grid and fixed-cut branches."""

from copy import deepcopy

from .materials import ROOT, read
from .study import PRELOAD, main as launch

OUT = ROOT / "fem/results21"
MID = [300, *PRELOAD]


def grid_name(upper, mid):
    if upper == 600 and mid in (None, 600):
        return "B" if mid is None else "D"
    return f"u{upper}_m{mid or 'off'}"


def configurations():
    old = read("fem/config.json")
    base = old | read("fem/fem21.json")
    runs = {"A": (old | read("fem/fem2.json"), "midpoint")}

    def add(name, mode="normal", **changes):
        config = deepcopy(base)
        for k, options in changes.items():
            config[k].update(options)
        runs[name] = (config, mode)

    add("C", foundation={"angle_deg": 90})
    for upper in PRELOAD:
        for mid in [None, *MID]:
            name = grid_name(upper, mid)
            mode = "midpoint" if name in ("B", "D", "u600_m2000", "u2000_m2000") else "normal"
            add(name, mode, guy={"preload_N": upper},
                intermediate={"enabled": mid is not None, "preload_N": mid or 0})
    add("vertical_off", intermediate={"enabled": False}, foundation={"angle_deg": 90})
    for n in (8, 16, 32):
        add(f"touch{n}", foundation={"gap_m": 0.0, "depth_cells": n})
    add("fine", mesh={"beam": 2, "guy": 16})
    add("fine_steps", "fine_steps")
    return runs


if __name__ == "__main__":
    launch(configurations, OUT, "D")
