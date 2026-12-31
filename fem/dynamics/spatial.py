"""Refine both beams and strands, and separate the assumed splice mass."""

import numpy as np

from .modal import characteristics, modes, table
from .transient import models


def main():
    rows = []
    for c in "BD":
        for mesh, hardware in [(1, 0.1), (1, 0), (1, 0.2), (2, 0.1)]:
            towers = models(c, mesh, hardware)
            for s in "AB":
                t = towers[3, s]
                t.prepare(t.stage_force)
                w, P = modes(t, 320)
                f = w / (2 * np.pi)
                _, B, _support, _tilt, twist, _ = characteristics(t, P, w)
                # Track the mixed lateral/rocking families in fixed bands.
                L = (abs(B[0]) / w) * (f > 9) * (f < 13)
                T = (abs(B[1]) / w) * (f > 3) * (f < 7)
                row = {
                    "config": c,
                    "side": s,
                    "mesh": mesh,
                    "kg": hardware,
                    "first": f[0],
                    "lateral": f[T.argmax()],
                    "inward": f[L.argmax()],
                    "spin": f[(twist / w).argmax()],
                    "vertical": f[(abs(B[2]) / w).argmax()],
                }
                print(row, flush=True)
                rows.append(row)
    table("spatial", rows)


if __name__ == "__main__":
    main()
