"""Linear controls. Same initial vectors and Newmark discretisation as replay."""

from copy import deepcopy

import numpy as np
from scipy.signal import lfilter

from .loads import NAMES, RUNS, condition, source
from .modal import modes, response_map, table
from .transient import models, rayleigh


def linear(t, force):
    t.prepare(force)
    w, P = modes(t)
    C = response_map(t, P)
    keep = ["uL", "uT", "uU", "c3_1", "c3_2_above", "c1_12", "c3_12", t.names[1], "FU"]
    return w, t.axes @ t.port @ P, np.array([C[k] for k in keep])


def response(system, x, rate, zeta=None, limit=np.inf):
    """Bilinear transfer for zero initial increments. Return all retained channels."""
    w, B, L = system
    a, b = rayleigh(0.01)
    c = a + b * w * w if zeta is None else 2 * zeta * w
    h = 2 * rate
    y = np.zeros((len(x), len(L)))
    acc = np.zeros((len(x), 3))
    # Chunk the modal summation, retaining only projected histories.
    for i in range(0, np.searchsorted(w, 2 * np.pi * limit), 48):
        sl = slice(i, min(i + 48, np.searchsorted(w, 2 * np.pi * limit)))
        f = B[:, sl].T @ x.T
        q = np.empty_like(f)
        for j, k in enumerate(w[sl] ** 2):
            d = h * c[i + j]
            den = [h * h + d + k, 2 * (k - h * h), h * h - d + k]
            q[j] = lfilter([1, 2, 1], den, f[j])
            f[j] -= k * q[j] + c[i + j] * lfilter([h, 0, -h], den, f[j])
        y += q.T @ L[:, sl].T
        acc += f.T @ L[:3, sl].T
    return y, acc


def metrics(y):
    return {
        "u_mm": np.max(abs(y[:, 0])) * 1e3,
        "up_mm": np.max(abs(y[:, 2])) * 1e3,
        "c3_MPa": np.max(abs(y[:, 3])),
        "amp_MPa": np.ptp(y[:, 3]) / 2,
        "upper_MPa": np.ptp(y[:, 6]) / 2,
        "guy_N": np.max(abs(y[:, 7])),
        "normal_N": np.max(abs(y[:, 8])),
    }


def spectrum(name, raw, hz):
    z = condition(raw, hz, 10000, 3000)
    hann = np.hanning(len(z) - 1)
    f = np.fft.rfftfreq(len(hann), 0.0001)
    a = 2 * abs(np.fft.rfft((z[:-1] - z[:-1].mean(0)) * hann[:, None, None], axis=0)) / hann.sum()
    np.savez(RUNS / (name + "_spectrum.npz"), f=f, N=a)
    for j, k in enumerate("AB"):
        mag = np.linalg.norm(a[:, j], axis=1)
        row = {"case": name, "tower": k, "rms_N": np.linalg.norm(raw[:, j].std(0))}
        for low, high in [(0, 2), (2, 10), (10, 30), (30, 100), (100, 400), (400, 3000)]:
            active = (f > low) & (f <= high)
            i = np.argmax(active * mag)
            row[f"peak{low}_Hz"] = f[i]
            row[f"amp{low}_N"] = mag[i]
            row[f"power{low}_pct"] = 100 * (mag[active] ** 2).sum() / (mag**2).sum()
        yield row


def main():
    towers = {c: models(c) for c in "BD"}
    systems = {}
    sweep, ref, energy = [], [], []
    for name in NAMES:
        raw, hz, stage = source(name)
        energy.extend(spectrum(name, raw, hz))
        print(name, flush=True)
        for rate, band in (
            [
                (2000, 400),
                (4000, 400),
                (10000, 400),
                (10000, 1200),
                (10000, 3000),
                (10000, 100),
                (10000, 30),
            ]
            if name in NAMES[:3]
            else [(2000, 400)]
        ):
            z = condition(raw, hz, rate, band)
            z[0] = raw[0]
            for c, s in ("BA", "BB", "DA", "DB"):
                j = "AB".index(s)
                t = towers[c][stage, s]
                key = c, s, tuple(z[0, j])
                if key not in systems:
                    systems[key] = linear(deepcopy(t), z[0, j])
                system = systems[key]
                w, B, L = system
                x = (z[:, j] - z[0, j]) @ t.axes.T
                meta = {"case": name, "config": c, "side": s}
                if rate == 2000:
                    qs = x @ ((B / w**2) @ L.T)
                    sweep.append(dict(**meta, law="static", **metrics(qs), a=0.0))
                    for damping in (None, 0, 0.005, 0.01, 0.02, 0.05):
                        y, a = response(system, x, rate, damping)
                        sweep.append(
                            dict(
                                **meta,
                                law="Rayleigh" if damping is None else damping,
                                **metrics(y),
                                a=np.linalg.norm(a, axis=1).max(),
                            )
                        )
                        if damping is None:
                            np.savez(RUNS / (c + s + "_" + name + "_linear.npz"), qs=qs, y=y, a=a)
                if c + s == "DA" and name in NAMES[:3]:
                    for cut in (
                        [30, 80, 200, 600, 1500, np.inf]
                        if (rate, band) == (10000, 400)
                        else [np.inf]
                    ):
                        y, a = response(system, x, rate, limit=cut)
                        ref.append(
                            dict(
                                **meta,
                                Hz=rate,
                                band=band,
                                cut=cut,
                                modes=(w < 2 * np.pi * cut).sum(),
                                **metrics(y),
                                a=np.linalg.norm(a, axis=1).max(),
                            )
                        )
    table("linear", sweep)
    table("spectra", energy)
    table("bandwidth", ref)


if __name__ == "__main__":
    main()
