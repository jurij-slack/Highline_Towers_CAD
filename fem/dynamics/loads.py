"""Simultaneous absolute ENU pulls ON the two plates, including terminal weights."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.signal import resample_poly

from ..bounce.study import OUT as SOURCE
from ..bounce.study import Run, cases

OUT = Path(__file__).resolve().parents[1] / "results32"
RUNS = OUT / "runs"
NAMES = [
    "standing",
    "b150",
    "b300",
    "coarse",
    "rubber",
    "web",
    "both",
    "b150rubber",
    "b150web",
    "b150both",
    "fine",
    "b150fine",
    "b300fine",
]


def regenerate(name):
    c = cases()[name]
    model = Run(c)
    steps = round(c["seconds"] / model.dt)
    raw = np.lib.format.open_memmap(
        RUNS / (name + ".npy"), mode="w+", dtype="f8", shape=(steps + 1, 2, 3)
    )
    for start in range(0, steps, 20000):
        n = min(20000, steps - start)
        h = model.advance(n)[0]
        for j, side in enumerate("AB"):
            for k, axis in enumerate("ENU"):
                raw[start : start + n + 1, j, k] = h[f"{side}_{axis}_N"]
    with np.load(SOURCE / "runs" / name / "history.npz") as data:
        for j, side in enumerate("AB"):
            for k, axis in enumerate("ENU"):
                np.testing.assert_allclose(
                    raw[:: round(0.001 / model.dt), j, k],
                    data[f"{side}_{axis}_N"],
                    atol=1e-7,
                    rtol=0,
                )
    print(name, steps, raw[0].ravel(), flush=True)


def condition(raw, rate, target=2000, band=400):
    """Integer rate conversion. Cosine shoulder from band to 1.25 band."""
    if (
        target <= 0
        or rate <= 0
        or raw.ndim != 3
        or raw.shape[1:] != (2, 3)
        or rate % target
        or not 0 < band < 0.39 * target
        or (len(raw) - 1) % (rate // target)
        or len(raw) < 2
        or not np.isfinite(raw).all()
    ):
        raise ValueError("Check simultaneous ENU shape, sample rates, duration and bandwidth")
    # Cascaded symmetric FIR decimation. Keep at least 2x final rate for finishing FFT.
    x = raw
    for d in (10, 5, 2):
        while rate % (d * target) == 0 and rate >= 2 * d * target:
            x = resample_poly(x, 1, d, axis=0, window=("kaiser", 10.0), padtype="edge")
            rate //= d
    pad = rate // 2
    xp = np.pad(x, ((pad, pad), (0, 0), (0, 0)), mode="edge")
    f = np.fft.rfftfreq(len(xp), 1 / rate)
    w = 0.5 + 0.5 * np.cos(np.pi * np.clip(4 * (f / band - 1), 0, 1))
    y = np.fft.irfft(w[:, None, None] * np.fft.rfft(xp, axis=0), len(xp), axis=0)
    return y[pad : pad + len(x) : rate // target].copy()


def source(name):
    if name in NAMES:
        c = cases()[name]
        return (
            np.load(RUNS / (name + ".npy"), mmap_mode="r"),
            round(1e6 / c["step_us"]),
            2 if c["incoming"] else 3,
        )
    with np.load(name) as a:
        stage = int(a["stage"])
        if stage not in (2, 3):
            raise ValueError("Expected LC2 or LC3")
        return np.require(a["force_N"], float, ["C", "A"]), int(a["rate_Hz"]), stage


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("names", nargs="*")
    p.add_argument("--jobs", type=int, default=3)
    args = p.parse_args()
    RUNS.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(regenerate, args.names or NAMES))
