"""Nonlinear checks at simultaneous peak-pull instants."""

from copy import deepcopy

import numpy as np

from .loads import NAMES, RUNS
from .modal import table
from .transient import models


def ramp(t, force, depth=0):
    # Bisect rejected load steps without committing any trial state.
    try:
        t.equilibrate(force)
    except (ArithmeticError, ValueError):
        if depth >= 9:
            raise
        ramp(t, (force + t.force) / 2, depth + 1)
        ramp(t, force, depth + 1)


def main():
    rows = []
    for c in "BD":
        towers = models(c)
        for name in NAMES[:3]:
            for s in "AB":
                t = deepcopy(towers[3 if name == "standing" else 2, s])
                f = np.load(RUNS / f"{c}{s}_{name}.npz")["force"]
                k = np.linalg.norm(f, axis=1).argmax()
                t.equilibrate(f[0])
                for force in np.linspace(f[0], f[k], 7)[1:]:
                    ramp(t, force)
                m, g, p, _ = t.unpack(t.y0)
                A, I, J, r = t.props
                i = next(
                    i for i, e in enumerate(t.elements) if e.endswith("X34V_5000_3_Chord_3_seg_1")
                )
                vm = np.hypot(
                    abs(m[:, 0, None]) / A[:, None] + m[:, [4, 8]] * (r / I)[:, None],
                    np.sqrt(3) * m[:, [3, 7]] * (r / J)[:, None],
                )
                rows.append(
                    {
                        "config": c,
                        "side": s,
                        "case": name,
                        "time": k / 2000,
                        "E": f[k, 0],
                        "N": f[k, 1],
                        "U": f[k, 2],
                        "head_mm": 1000 * (t.u[0] + t.q0[:3]) @ t.axis,
                        "vm": vm.max() / 1e6,
                        "c3": (m[i, 0] / A[i] - m[i, 6] * r[i] / I[i]) / 1e6,
                        "guy_min": g[:, 0].min(),
                        "kPa": p.max() / 1e3,
                    }
                )
                print(rows[-1], flush=True)
    table("ramps", rows)


if __name__ == "__main__":
    main()
