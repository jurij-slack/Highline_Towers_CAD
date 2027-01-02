"""Taped equilibrium at eccentric installed exits and trial-local line integration."""

import numpy as np

from ..bounce.model import Run, defaults
from ..coupled.line import clone, install
from ..pumping.air import areas
from ..remount.model import Mount
from ..study21 import configurations
from ..tapes.model import attach, layout


class Line(Run):
    def advance(self, steps, stride=None, *, heads=None):
        # Exact free-node flow for the same vertical quadratic drag as 3.3f.
        # Prescribed endpoint DOFs instead transmit drag in the port traction.
        def half():
            v = self.v[:, 2]
            old = v.copy()
            v /= 1 + 0.5 * steps * self.dt * self.rate * abs(v)
            impulse = self.mass * (v - old)
            return np.array([impulse.sum(), -0.5 * impulse @ (old + v)])

        before = half()
        result = super().advance(steps, stride, heads=heads, pump=self.command)
        h = result[0]
        self.air = before + half()
        h["line_K_J"][-1] = 0.5 * (self.mass[:-1] @ (self.v[:-1] ** 2).sum(1))
        h["walker_K_J"][-1] = 0.5 * self.mass[-1] * (self.v[-1] @ self.v[-1])
        h["P_U_Ns"][-1] = self.mass @ self.v[:, 2]
        if heads is not None:
            v = heads[:, 1, :, 2]
            drag = -self.terminal * abs(v) * v
            for i, s in enumerate("AB"):
                h[s + "_U_N"] += drag[:, i]
                h[s + "_N"] = np.linalg.norm(
                    [h[s + "_" + a + "_N"] for a in "ENU"], axis=0
                )
            self.air += self.dt * np.trapezoid(
                [drag.sum(1), -(drag * v).sum(1)], axis=1
            )
        return result


def prepare(
    n=32, us=5, empty=False, rubber=4400.0, drag=1.0, seed=11, variant="D", changes=None
):
    if not np.isfinite([drag, rubber]).all() or min(drag, rubber) < 0:
        raise ValueError("Check air and rubber coefficients")
    cfg = configurations()[variant][0]
    for key, patch in (changes or {}).items():
        cfg[key].update(patch)
    c = defaults() | {
        "walker_kg": 74.0,
        "leash_m": 1.25,
        "elements": n,
        "step_us": us,
        "rubber_K": rubber,
        "web_K": 120000.0,
        "leg_start": 1.08,
        "stroke": 0.0,
    }
    towers, ref = install(c, config=cfg, empty=empty)
    cut = ref.c["installation"]["cut_m"]
    sides = layout(seed, cut=cut)
    prior = [t.history for t in towers]
    for _ in range(16):
        ends = np.array([t.X[0] + t.u[0] + t.y0[-3:] for t in towers])
        m = Line(c | {"installation": {"ends_m": ends.tolist(), "cut_m": cut}})
        attach(m, sides, cut, unloaded=empty)
        m.empty = empty
        m.command = None
        if not empty:
            m.c["foot_shear_N_m"] = 3000.0
            m.mount = Mount(rebound=0)
            m.command = [3.5, 0.55, 2600.0, 0.01, 100.0, 0.1, 0.0]
        coef = 0.6 * drag * areas(m).sum(0)
        m.terminal = coef[-3:-1].copy()
        coef[-3:-1] = 0.0
        m.rate = np.divide(coef, m.mass, out=np.zeros_like(coef), where=m.mass > 0)
        h = clone(m).advance(0)[0]
        loads = np.array([[h[s + "_" + a + "_N"][0] for a in "ENU"] for s in "AB"])
        error = abs(loads - [t.force for t in towers]).max()
        if error < 2e-6:
            return towers, m
        for t, soil, f in zip(towers, prior, loads):
            t.history = soil
            t.prepare(f)
    raise ArithmeticError(("Taped equilibrium", error))
