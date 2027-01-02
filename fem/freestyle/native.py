"""Full-rate stress recovery from the accepted force impulse records."""

import multiprocessing as mp
import pickle
import sys

import numpy as np

from ..beam import rotate
from ..coupled.line import dual, kernel
from ..coupled.solver import Block, Options
from ..dynamics.model import kernel as structural
from ..dynamics.results import norm, trace
from .results import CASES, RUNS, history, save
from .run import Monitor  # noqa: F401  historic __main__ checkpoints


def recover(label):
    towers, _, d, _ = history(label)
    name = label.removeprefix("AB").removeprefix("C")
    method = label[: -len(name)]
    parent = CASES.get(name, CASES["stand"])[0]
    if name == "hang":
        parent = "coast"
    if parent:
        with (RUNS / (method + parent) / "checkpoint").open("rb") as f:
            solver, _ = pickle.load(f)
        initial = solver.states
        start = solver.line.dt * solver.line.start
    else:
        initial = [Block(t, 0.0, Options()).start() for t in towers]
        start = 0.0
    dt = 0.000125 if name == "half" else 0.00025
    mask = (d["forces"][:, 0] > start + 1.0e-7) & (
        d["forces"][:, 0] <= start + 2.5000001
    )
    forces = d["forces"][mask]
    np.testing.assert_allclose(np.diff(np.r_[start, forces[:, 0]]), dt, atol=1.0e-10)
    rows = []
    for j, (t, s) in enumerate(zip(towers, initial)):
        b = Block(t, 0.0, Options(step_us=dt * 1.0e6))
        motion = np.zeros((1, 4, 3))
        history_m = [t.unpack(s.y)[0].astype("f4")]
        pos = []
        work = diss = error = 0.0
        zero = s.y[-6] + s.y[-5] + 0.5 * s.v @ (t.M @ s.v)
        for k, f in enumerate(forces[:, 1:].reshape(-1, 2, 3)[:, j]):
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
                abs(s.y[-6] + s.y[-5] - zero + 0.5 * s.v @ (t.M @ s.v) + diss - work),
            )
            history_m.append(t.unpack(s.y)[0].astype("f4"))
            if (k + 1) % round(0.002 / dt) == 0:
                pos.append(s.q[:3])
        first = round(start * 500) + 1
        delta = norm(pos - d["head"][first : first + len(pos), j, :3]).max()
        m = np.array(history_m)
        del history_m
        A, I, J, r = t.props
        peak = 0.0
        best = -1.0
        for block in np.array_split(np.arange(t.nb), 16):
            n = m[:, block, 0] / A[block] / 1e6
            for end in (0, 1):
                u, v, torque, bend = [m[:, block, 1 + 4 * end + i] for i in range(4)]
                scale = r[block] / I[block] / 1e6
                peak = max(
                    peak,
                    np.hypot(
                        abs(n) + bend * scale,
                        np.sqrt(3) * torque * (r[block] / J[block] / 1e6),
                    ).max(),
                )
                for k, phi in enumerate(np.arange(16) * np.pi / 8):
                    stress = (
                        n + (1 - 2 * end) * (v * np.cos(phi) - u * np.sin(phi)) * scale
                    )
                    amp = np.ptp(stress, axis=0) * 0.5
                    if amp.max() > best:
                        best = amp.max()
                        point = block[amp.argmax()], end, k
        x = trace(t, m, *point)
        ix = (d["time"] >= start - 1e-8) & (d["time"] <= forces[-1, 0] + 1e-8)
        row = {
            "run": label,
            "tower": t.side,
            "start_s": start,
            "end_s": forces[-1, 0],
            "peak_MPa": peak,
            "observed_MPa": d["stress"][ix, j].max(),
            "error_J": error,
            "max_difference_mm": delta * 1000,
            "fibre": t.elements[point[0]],
            "end": point[1],
            "deg": 22.5 * point[2],
            "min_MPa": x.min(),
            "max_MPa": x.max(),
            "amplitude_MPa": best,
            "decimated_MPa": np.ptp(x[:: round(0.01 / dt)]) / 2,
        }
        print(row, flush=True)
        rows.append(row)
        np.savez(
            RUNS / label / ("native" + t.side),
            time=np.r_[start, forces[:, 0]],
            stress=x,
        )
    return rows


if __name__ == "__main__":
    structural(), kernel()
    with mp.get_context("fork").Pool(3) as pool:
        rows = pool.map(
            recover,
            sys.argv[1:]
            or [
                "Cstand",
                "ABstand",
                "Cascent",
                "ABascent",
                "Chalf",
                "Cmesh",
                "Cmicro",
                "Chang",
                "ABhang",
            ],
        )
    save("native", [r for pair in rows for r in pair])
