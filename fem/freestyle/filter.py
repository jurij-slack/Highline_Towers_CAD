"""Nonlinear open-loop replays of the same installed traction with selected bands removed."""

import multiprocessing as mp

import numpy as np
from scipy.signal import butter, sosfiltfilt

from ..beam import rotate
from ..coupled.line import dual, kernel
from ..coupled.solver import Block, Options
from ..dynamics.model import kernel as structural
from ..dynamics.results import norm, trace
from .results import history, save


def replay(job):
    label, j, hz = job
    towers, _, d, _ = history(label)
    t = towers[j]
    clock = d["forces"][:, 0]
    dt = 0.00025
    np.testing.assert_allclose(np.diff(np.r_[0, clock]), dt, atol=1.0e-10)
    forces = d["forces"][:, 1:].reshape(-1, 2, 3)[:, j]
    if hz:
        sos = butter(4, hz, fs=1 / dt, output="sos")
        forces = sosfiltfilt(sos, forces, axis=0, padlen=4000, padtype="constant")
    b = Block(t, 0.0, Options(step_us=250))
    s = b.start()
    start = s.y[-6] + s.y[-5]
    history_m = []
    error = work = diss = 0.0
    peak = acc = travel = 0.0
    A, I, J, r = t.props
    motion = np.zeros((1, 4, 3))
    for f in forces:
        theta = s.q[3:6] + dt * 0.5 * s.v[3:6] + dt**2 / 8 * s.acc[3:6]
        motion[0, :2] = rotate(theta) @ t.R[0] @ t.arm, theta
        load = dual(f[None], motion)[0, :6]
        p = s
        s, _ = b.solve(p, dt, load, p.acc)
        work += load @ (s.q - p.q)[:6]
        v = 0.5 * (s.v + p.v)
        diss += dt * v @ (b.C @ v) + s.y[-4]
        error = max(
            error,
            abs(s.y[-6] + s.y[-5] - start + 0.5 * s.v @ (t.M @ s.v) + diss - work),
        )
        m = t.unpack(s.y)[0]
        peak = max(
            peak,
            np.hypot(
                abs(m[:, 0, None]) / A[:, None] + m[:, [4, 8]] * (r / I)[:, None],
                np.sqrt(3) * m[:, [3, 7]] * (r / J)[:, None],
            ).max()
            / 1e6,
        )
        acc = max(acc, norm(s.acc[:3]))
        travel = max(travel, abs(t.axis @ (s.q[:3] - t.q0[:3])))
        history_m.append(m)
    i = next(i for i, e in enumerate(t.elements) if e.endswith("H34V_4000_2_End_F1_2"))
    sigma = trace(t, np.array(history_m), i, 0, 4)
    return {
        "run": label,
        "tower": t.side,
        "cutoff_Hz": hz or "raw",
        "vm_MPa": peak,
        "head_mm": 1000 * travel,
        "acc_m_s2": acc,
        "amplitude_MPa": np.ptp(sigma) / 2,
        "work_J": work,
        "error_J": error,
    }


if __name__ == "__main__":
    structural(), kernel()
    jobs = [
        (label, j, hz)
        for label in ("Cstand", "ABstand")
        for j in range(2)
        for hz in (0, 6, 40, 100)
    ]
    with mp.get_context("fork").Pool(4) as pool:
        rows = []
        for row in pool.imap(replay, jobs):
            print(row, flush=True)
            rows.append(row)
        save("filtered", rows)
