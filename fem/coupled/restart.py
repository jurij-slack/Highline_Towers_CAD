"""Dynamic equilibrium and restart checks on the actual installed meshes."""

import pickle

import numpy as np

from ..bounce.study import cases
from .line import clone, install
from .solver import Options, Solver
from .verify import table


def verify(name, rule="gradient"):
    ts, line = install(cases()[name])
    test = clone(line)
    test.control = test.control.copy()
    if not test.c["incoming"]:
        test.control[0] = 1e15
    else:
        # Probe the unloaded line before the first leg compression. The
        # descending walker is introduced on the original state below.
        test.off[0] = 0.0
    h = test.advance(1)[0]
    residual = abs(test.v[:-3] * test.mass[:-3, None] / line.dt).max()
    loads = np.array([[h[s + "_" + k + "_N"][0] for k in "ENU"] for s in "AB"])
    structural = max(abs(t.evaluate(t.q0, f, t.history)[0]).max() for t, f in zip(ts, loads))
    gap = max(
        abs(t.interface(t.q0, t.zero, t.zero)[0] - line.origin - line.q[j - 3] @ line.basis).max()
        for j, t in enumerate(ts)
    )
    assert residual < 1e-5 and structural < 2e-5 and gap < 1e-10
    solver = Solver(ts, line, Options(guy_rule=rule))
    for _ in range(600):
        solver.step()
    other = pickle.loads(pickle.dumps(solver))
    for _ in range(20):
        r = solver.step()[-1]
        z = other.step()[-1]
        for field in ("q", "v", "off", "memory"):
            np.testing.assert_array_equal(getattr(r.line, field), getattr(z.line, field))
        for a, b in zip(r.states, z.states):
            for field in ("q", "v", "acc", "soil", "y"):
                np.testing.assert_array_equal(getattr(a, field), getattr(b, field))
    slip = max((s.soil[:, 3] - t.history[:, 3]).max() for s, t in zip(solver.states, ts))
    if name == "both":
        assert slip > 0 and np.any(solver.line.memory)
    return {
        "case": name,
        "line_N": residual,
        "structure_N": structural,
        "gap_m": gap,
        "restart_s": 0.3,
        "identical_steps": 20,
        "slip_mm": slip * 1000,
    }


if __name__ == "__main__":
    table("restart", [verify(name, "trapezoid") for name in ("standing", "both", "b150")])
