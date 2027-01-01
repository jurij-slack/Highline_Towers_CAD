"""Conservative two-mass verification using the production structural step."""

import csv
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

from .solver import Block, Options

OUT = Path(__file__).resolve().parents[1] / "results33a"


def oscillator(mass=1.0, stiffness=1.0, resolution=100, sub=8):
    # Unit line mass and spring, flexible support with ground spring,
    # and a 0.1 terminal lump constrained to the support.
    M = np.diag([1.0, mass + 0.1])
    K = np.array([[1.0, -1.0], [-1.0, 1 + stiffness]])
    w2, U = eigh(K, M)
    t = np.arange(2 * resolution + 1) * (2 * np.pi / np.sqrt(w2[-1]) / resolution)
    dt = t[1]
    exact = (np.cos(t[:, None] * np.sqrt(w2)) * U[0]) @ U.T

    def rhs(_, z):
        return np.r_[z[2:], -(K @ z[:2]) / M.diagonal()]

    ref = solve_ivp(
        rhs, (0, t[-1]), [1.0, 0.0, 0.0, 0.0], method="DOP853", t_eval=t, rtol=2e-12, atol=1e-14
    )
    zero = np.zeros(6)
    tower = SimpleNamespace(
        q0=zero,
        zero=zero,
        history=None,
        nd=6,
        force=np.zeros(3),
        M=sparse.eye(6) * mass,
        K=sparse.eye(6) * stiffness,
        port=np.eye(3, 6),
    )
    tower.evaluate = lambda q, f, h, parts: (stiffness * q, h, None)
    block = Block(tower, 0.1, Options(damping=0, newton=1e-11))
    s = block.start()
    x, v = 1.0, 0.0
    err = energy = transfer = defect = 0.0
    for i in range(1, len(t)):
        trial = s
        for it in range(20):
            a = trial.acc[0]
            y, u = x, v
            h = dt / sub
            forces = [x - s.q[0] - 0.1 * a]
            for j in range(1, sub + 1):
                u -= 0.5 * h * (forces[-1] + 0.1 * a)
                y += h * u
                f = y - (s.q[0] + j * h * s.v[0] + 0.5 * (j * h) ** 2 * a)
                u -= 0.5 * h * f
                forces.append(f - 0.1 * a)
            F = np.trapezoid(forces) / sub
            if it and abs(F - trial.applied[0]) < 1e-10:
                break
            trial, _ = block.solve(s, dt, np.r_[F, np.zeros(5)], trial.acc)
        else:
            raise ArithmeticError("Partition did not converge")
        defect += (
            F * (trial.q[0] - s.q[0])
            - np.trapezoid(forces * (s.v[0] + a * h * np.arange(sub + 1))) * h
        )
        x, v, s = y, u, trial
        q = np.array([x, s.q[0]])
        p = np.array([v, s.v[0]])
        err = max(err, abs(q - exact[i]).max())
        energy = max(energy, abs(q @ K @ q + p @ M @ p - 1))
        transfer = max(transfer, mass * p[1] ** 2 + stiffness * q[1] ** 2)
    return {
        "mass": mass,
        "stiffness": stiffness,
        "resolution": resolution,
        "sub": sub,
        "monolithic": abs(ref.y[:2].T - exact).max(),
        "position": err,
        "energy": energy,
        "support_fraction": transfer,
        "work_defect": defect,
    }


def table(name, rows, root=OUT):
    root.mkdir(exist_ok=True)
    with (root / (name + ".csv")).open("w") as file:
        w = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    k: f"{v:.9g}" if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


if __name__ == "__main__":
    table(
        "oscillator",
        [
            oscillator(m, k, n)
            for m in (0.01, 1.0, 100.0)
            for k in (0.01, 1.0, 100.0)
            for n in (50, 100, 200)
        ],
    )
