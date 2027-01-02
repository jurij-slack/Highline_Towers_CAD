"""Prestressed modes, tangent stiffness decomposition and measured modal coordinates."""

from copy import copy

import numpy as np
from scipy.signal import periodogram
from scipy.sparse.linalg import spsolve

from ..dynamics.modal import characteristics, modes
from ..dynamics.transient import rayleigh
from .results import NOMINAL, history, save


def stiffness(t):
    # Unit longitudinal exit displacement in the relaxed static tangent.
    load = t.port.T @ t.axis
    v = spsolve(t.K, load)
    v /= load @ v
    parts = {"total_N_m": v @ t.K @ v}

    # Row subsets retain the original coordinate numbering by differencing
    # individual contributions of the frame and the entire guy family.
    def energy(x):
        sub = copy(t)
        sub.inputs = list(t.inputs)
        sub.inputs[0] = t.inputs[0].copy()
        sub.inputs[0][2] = 0
        sub.nd = t.nn * 6
        sub.zero = t.zero[: sub.nd]
        a = t.evaluate(x, t.force, t.history, True, False)[0]
        b = sub.evaluate(x[: sub.nd], t.force, t.history, True, False)[0]
        a[: sub.nd] -= b
        return v @ a

    h = 1e-6
    parts["guys_N_m"] = (energy(t.q0 + h * v) - energy(t.q0 - h * v)) / (2 * h)
    return parts


def band(x, rate, lo, hi):
    f, p = periodogram(x, fs=rate, window="hann", axis=0, scaling="density")
    ix = (f >= lo) & (f < hi)
    return np.sqrt(p[ix].sum() * (f[1] - f[0])), f[ix][p[ix].sum(axis=1).argmax()]


def main():
    towers, _line, _, _ = history("Cstand")
    modal, shapes, bands, response, frf, stiff = [], [], [], [], [], []
    basis = []
    for t in towers:
        w, P = modes(t)
        _gamma, B, support, _tilt, twist, tags = characteristics(t, P, w)
        hz = w / (2 * np.pi)
        a, b = rayleigh(0.01)
        for k in np.flatnonzero(hz <= 160):
            modal.append(
                {
                    "tower": t.side,
                    "index": k,
                    "hz": hz[k],
                    "mode": tags[k],
                    "guy_fraction": support[k],
                    "twist": twist[k],
                    "inward": B[0, k],
                    "side": B[1, k],
                    "up": B[2, k],
                }
            )
        for tag in ("guy", "bending", "twist", "rocking", "vertical"):
            ii = np.flatnonzero((tags == tag) & (hz <= 160))
            if not len(ii):
                continue
            k = ii[np.argmax(np.linalg.norm(B[:, ii], axis=0) / w[ii])]
            for node, u in enumerate(P[: 6 * t.nn, k].reshape(-1, 6)):
                shapes.append(
                    dict(
                        tower=t.side,
                        mode=tag,
                        index=k,
                        hz=hz[k],
                        node=node,
                        **dict(zip(("u", "v", "w", "rx", "ry", "rz"), u)),
                    )
                )
        for f in np.arange(0, 100, 0.1):
            s = 2j * np.pi * f
            H = (B / (w**2 + s * (a + b * w**2) + s * s)) @ B.T
            frf.append(
                dict(
                    tower=t.side,
                    hz=f,
                    **dict(
                        zip(("inward", "lateral", "vertical"), abs(H.diagonal()) * 1e6)
                    ),
                )
            )
        basis.append((hz, tags, (t.M @ P)[:, hz < 45]))
    for key in ("base", "soft", "stiff", "upper", "pre", "poly"):
        for t in history("C" + key)[0]:
            stiff.append(dict(run="C" + key, tower=t.side, **stiffness(t)))
    for label in ("C" + c for c in NOMINAL if c not in ("hold", "empty")):
        ts, _, d, _ = history(label)
        np.testing.assert_allclose(np.diff(d["forces"][:, 0]), 0.00025, atol=1.0e-10)
        for j, t in enumerate(ts):
            force = d["forces"][:, 1:].reshape(-1, 2, 3)[:, j] @ t.axes.T
            for lo, hi in zip(
                (0.05, 1, 6, 18, 40, 100, 400), (1, 6, 18, 40, 100, 400, 2000)
            ):
                rms, f = band(force, 4000, lo, hi)
                bands.append(
                    {
                        "run": label,
                        "tower": t.side,
                        "lo_Hz": lo,
                        "hi_Hz": hi,
                        "rms_N": rms,
                        "peak_Hz": f,
                    }
                )
            hz, tags, MP = basis[j]
            coord = (d["q"][:, j] - t.q0) @ MP
            # Initial tangent modal potential proxy including forced deflection.
            for k, y in enumerate(coord.T):
                E = 0.5 * (2 * np.pi * hz[k] * y) ** 2
                response.append(
                    {
                        "run": label,
                        "tower": t.side,
                        "index": k,
                        "mode": tags[k],
                        "hz": hz[k],
                        "peak_J": E.max(),
                        "time_s": d["frames"][E.argmax()],
                        "mean_J": E.mean(),
                    }
                )
    for key, rows in zip(
        ("modes", "shapes", "bands", "participation", "frf", "stiffness"),
        (modal, shapes, bands, response, frf, stiff),
    ):
        save(key, rows)


if __name__ == "__main__":
    main()
