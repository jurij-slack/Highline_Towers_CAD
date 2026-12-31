"""Cross-check archived inputs, accepted Newmark states and contact restarts."""

from copy import deepcopy

import numpy as np

from .loads import NAMES, OUT, RUNS, source
from .modal import table
from .results import mapped
from .transient import models, rayleigh


def check(t, file):
    C = rayleigh(0.01)
    state, raw, soil, load = (mapped(file, k) for k in ("state", "output", "soil", "force"))
    t.prepare(load[0])
    np.testing.assert_allclose(state[0, 0], t.q0, atol=1e-10)
    np.testing.assert_allclose(soil[0], t.history, atol=1e-10)
    E = mapped(file, "energy")
    assert E[:, 8].max() < 0.002 and np.all(np.diff(E[:, 3:5], axis=0) >= 0)
    # Restart 10 ms blocks near the primary events, with exact accepted history.
    max_r = 0.0
    for block in (12, 134, 467, 599):
        old = soil[block].copy()
        for i in range(20 * block + 1, 20 * block + 21):
            q, v, a = state[i]
            last, speed, acc = state[i - 1]
            np.testing.assert_allclose(q - last, (v + speed) / 4000, atol=1e-12)
            np.testing.assert_allclose(v - speed, (a + acc) / 4000, atol=1e-10)
            r, old, out = t.evaluate(q, load[i], old)
            residual = r + t.M @ (a + C[0] * v) + C[1] * (t.K @ v)
            max_r = max(max_r, np.max(abs(residual)))
            np.testing.assert_allclose(out, raw[i], rtol=1e-6, atol=1e-7)
        np.testing.assert_allclose(old, soil[block + 1], atol=1e-12)
    assert max_r < 0.00201
    return max_r


def main():
    np.testing.assert_allclose(
        np.load(OUT.parent / "results31/loads.npz")["tower_N"],
        source("standing")[0][::10],
        rtol=0,
        atol=1e-7,
    )
    towers = {c: models(c) for c in "BD"}
    rows = []
    for name in NAMES:
        stage = source(name)[2]
        for s in "AB":
            file = RUNS / f"B{s}_{name}.npz"
            other = RUNS / f"D{s}_{name}.npz"
            np.testing.assert_array_equal(mapped(file, "force"), mapped(other, "force"))
            for c, f in zip("BD", (file, other)):
                err = check(deepcopy(towers[c][stage, s]), f)
                rows.append({"case": name, "config": c, "side": s, "restart_residual": err})
        print(name, flush=True)
    table("restart", rows)


if __name__ == "__main__":
    main()
