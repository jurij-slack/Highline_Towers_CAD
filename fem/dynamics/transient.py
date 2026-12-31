"""Average-acceleration Newmark, with trial/commit foundation state."""

import argparse
import time
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import splu

from .loads import NAMES, RUNS, condition, source
from .model import Tower, installations, kernel


def rayleigh(zeta, f1=5, f2=80):
    a, b = 2 * np.pi * np.array([f1, f2])
    return 2 * zeta * a * b / (a + b), 2 * zeta / (a + b)


def integrate(t, forces, rate, damping=0.01):
    """Absolute forces at resting state followed by each accepted end time."""
    if damping < 0 or rate <= 0 or not np.allclose(t.force, forces[0]):
        raise ValueError("Check preload, damping and clock")
    dt = 1 / rate
    alpha, beta = rayleigh(damping)
    C = alpha * t.M + beta * t.K
    A = 4 * rate**2 * t.M + 2 * rate * C
    lu = splu((A + t.K).tocsc())
    q, v, a = t.q0.copy(), t.zero.copy(), t.zero.copy()
    history = t.history.copy()
    _, _, y = t.evaluate(q, forces[0], history)
    yield q, v, a, y, history, 0, 0.0
    for step, force in enumerate(forces[1:], 1):
        dv = v * dt
        pred = q + dv + (0.25 * dt**2) * a
        x = pred + (0.25 * dt**2) * a
        force = np.ascontiguousarray(force)
        # Reuse the effective tangent while it remains a good preconditioner.
        # Each iteration evaluates the full nonlinear equations at the new time.
        rhs = C @ (v + 0.5 * dt * a)
        for iteration in range(32):
            r, h, y = t.evaluate(x, force, history)
            r += A @ (x - pred) + rhs
            err = np.max(abs(r))
            if err < 0.002:
                break
            if iteration in (9, 18, 26):
                lu = splu(A + t.tangent(x, force, history, False, 3e-8))
            x -= lu.solve(r)
        else:
            raise ArithmeticError(("Newmark", step, err))
        a = (x - pred) * (4 * rate**2)
        v = (x - q) * (2 * rate) - v
        q, history = x, h
        yield q, v, a, y, history, iteration, err


def solve(t, forces, rate, damping, path):
    start = time.monotonic()
    size = len(forces)
    alpha, beta = rayleigh(damping)
    C = alpha * t.M + beta * t.K
    state = np.empty((size, 3, t.nd))
    outputs = np.empty((size, t.outsize), np.float32)
    soil = np.empty(((size - 1) // max(1, rate // 100) + 1, t.nc, 4))
    ledger = np.zeros((size, 10))
    last = t.y0[-3:]
    for k, (q, v, a, y, h, it, err) in enumerate(integrate(t, forces, rate, damping)):
        state[k] = q, v, a
        outputs[k] = y
        if k % max(1, rate // 100) == 0:
            soil[k // max(1, rate // 100)] = h
        row = ledger[k]
        row[0:3] = [0.5 * v @ (t.M @ v), y[-6], y[-5]]
        if k:
            mid = (v + state[k - 1, 1]) / 2
            row[3:6] = ledger[k - 1, 3:6] + np.array(
                [mid @ (C @ mid) / rate, y[-4], 0.5 * (forces[k] + forces[k - 1]) @ (y[-3:] - last)]
            )
            row[6] = row[:5].sum() - ledger[0, :3].sum() - row[5]
        row[7:] = it, err, np.max(h[:, 3] - t.history[:, 3])
        last = y[-3:].copy()
    print(
        path.name,
        round(time.monotonic() - start, 1),
        ledger[:, 7].mean(),
        np.abs(ledger[:, 6]).max(),
        ledger[-1, :7],
        flush=True,
    )
    np.savez(
        path,
        state=state,
        output=outputs,
        soil=soil,
        energy=ledger,
        force=forces,
        rate=rate,
        zeta=damping,
        initial=t.history,
    )


def replay(t, raw, hz, rate, band, damping, path):
    x = condition(raw, hz, rate, band)
    x[0] = raw[0]
    t = deepcopy(t)
    t.prepare(x[0, "AB".index(t.side)])
    solve(t, np.ascontiguousarray(x[:, "AB".index(t.side)]), rate, damping, path)


def models(config, refinement=1, hardware=0.10):
    return {
        (stage, side): Tower(m, state, side, hardware)
        for stage, m, state in installations(config, refinement)
        for side in "AB"
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("names", nargs="*")
    p.add_argument("--config", default="BD")
    p.add_argument("--side", default="AB")
    p.add_argument("--rate", type=int, default=2000)
    p.add_argument("--band", type=float, default=400)
    p.add_argument("--damping", type=float, default=0.01)
    p.add_argument("--hardware", type=float, default=0.10)
    p.add_argument("--mesh", type=int, default=1)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--output", type=Path, default=RUNS)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    kernel()
    towers = {c: models(c, args.mesh, args.hardware) for c in args.config}

    def run(job):
        name, c, s = job
        raw, hz, stage = source(name)
        path = args.output / (c + s + "_" + Path(name).stem + ".npz")
        replay(towers[c][stage, s], raw, hz, args.rate, args.band, args.damping, path)

    with ThreadPoolExecutor(args.jobs) as pool:
        list(
            pool.map(
                run,
                [(n, c, s) for n in args.names or NAMES for c in args.config for s in args.side],
            )
        )


if __name__ == "__main__":
    main()
