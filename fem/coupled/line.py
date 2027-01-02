"""One rollback-safe multirate line trial. All interface wrenches act on the plates."""

import ctypes as ct
import subprocess
import tempfile
from copy import copy
from functools import lru_cache
from pathlib import Path

import numpy as np

from ..bounce.model import Run
from ..dynamics.model import Tower, installations


@lru_cache(None)
def kernel():
    with tempfile.TemporaryDirectory() as d:
        so = Path(d) / "port.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-shared",
                "-fPIC",
                Path(__file__).with_name("port.cpp"),
                "-o",
                so,
            ],
            check=True,
        )
        lib = ct.CDLL(str(so))
    lib.trajectory.argtypes = [ct.c_int, ct.c_double] + [ct.c_void_p] * 4
    lib.dual.argtypes = [ct.c_int] + [ct.c_void_p] * 3
    lib.trajectory.restype = lib.dual.restype = None
    return lib


def install(c, layout="D", hardware=0.10, *, config=None, empty=False):
    """Lock the original LC2 cut before fitting ring and changing line mesh."""
    if layout not in ("D", "B") or c["installation"] or c["elements"] % 2:
        raise ValueError("Expected B or D with standard inventory and even line mesh")
    for stage, m, state in installations(layout, custom=config):
        if stage == 2:
            break
    if c["gravity_m_s2"] != m.g:
        raise ValueError("Gravity mismatch")
    m.rig.n = c["elements"]
    for kg in [0] if c["incoming"] or empty else [0, c["walker_kg"] / 2, c["walker_kg"]]:
        m.rig.c["walker_kg"] = kg + c["ring_kg"]
        state, _ = m.solve(3)
    towers = [Tower(m, state, s, hardware) for s in "AB"]
    # Re-equilibrate the 3.2 splice allowance against the actual chain.
    # All iterates start with the same committed soil history.
    old = [t.history for t in towers]
    load = state["line"]["pulls_N"]
    for _ in range(12):
        for t, h, f in zip(towers, old, load):
            t.history = h
            t.equilibrate(f)
        ends = np.array([t.X[0] + t.u[0] + t.y0[-3:] for t in towers])
        new = m.rig.solve(ends, m.cut)[0]["pulls_N"]
        if abs(new - load).max() < 2e-6:
            break
        load = new
    else:
        raise ArithmeticError("Common installation did not converge")
    line = Run(c | {"installation": {"ends_m": ends.tolist(), "cut_m": m.cut}})
    for t, f in zip(towers, new):
        t.prepare(f)
    return towers, line


def clone(line):
    trial = copy(line)
    for k in ("q", "v", "memory", "off"):
        setattr(trial, k, getattr(line, k).copy())
    if hasattr(line, "tapes"):
        trial.tapes = line.tapes.copy()
    if hasattr(line, "mount"):
        trial.mount = copy(line.mount)
        trial.mount.state = line.mount.state.copy()
    return trial


def trajectory(line, heads, steps):
    data = np.ascontiguousarray(heads, dtype=float)
    if data.shape != (2, 8, 3) or steps < 1:
        raise ValueError("Need origin, arm and six head coordinates, rates and accelerations")
    motion = np.empty((steps + 1, 2, 4, 3))
    boundary = np.empty((steps + 1, 3, 2, 3))
    kernel().trajectory(
        steps,
        line.dt,
        line.basis.ctypes.data,
        data.ctypes.data,
        boundary.ctypes.data,
        motion.ctypes.data,
    )
    return boundary, motion


def dual(force, motion):
    f = np.ascontiguousarray(force, float)
    m = np.ascontiguousarray(motion, float)
    if f.shape != m.shape[:-2] + (3,) or m.shape[-2:] != (4, 3):
        raise ValueError("Mismatched motion and traction")
    out = np.empty((*f.shape[:-1], 10))
    kernel().dual(f.size // 3, f.ctypes.data, m.ctypes.data, out.ctypes.data)
    return out


def advance(line, heads, steps, rigid=False):
    boundary, motion = trajectory(line, heads, steps)
    h = line.advance(steps, heads=None if rigid else boundary)[0]
    f = np.stack([h[s + "_" + axis + "_N"] for s in "AB" for axis in "ENU"], 1).reshape(-1, 2, 3)
    wrench = dual(f, motion)
    # Independent quadrature of support power in the local line frame.
    support = -np.einsum("ijk,ijk->ij", f @ line.basis.T, boundary[:, 1])
    if rigid:
        support.fill(0.0)
    mean = (wrench[1:-1, :, :6].sum(0) + 0.5 * (wrench[0, :, :6] + wrench[-1, :, :6])) / steps
    return mean, (h, wrench, support, boundary)
