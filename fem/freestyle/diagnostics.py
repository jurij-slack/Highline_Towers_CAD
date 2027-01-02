"""Instantaneous static checks at native stress extrema, and ringing in time windows."""

import csv
from copy import deepcopy

import numpy as np
from scipy.signal import butter, sosfiltfilt

from ..dynamics.results import norm, trace
from ..dynamics.statics import ramp
from .results import OUT, RUNS, history, save


def peaks():
    rows = []
    with (OUT / "native.csv").open() as f:
        for record in csv.DictReader(f):
            label, side = record["run"], record["tower"]
            j = "AB".index(side)
            ts, _, d, _ = history(label)
            t = ts[j]
            point = (
                t.elements.index(record["fibre"]),
                int(record["end"]),
                float(record["deg"]) / 22.5,
            )

            def signed(tower, point=point):
                return trace(tower, tower.unpack(tower.y0)[0][None], *point)[0]

            pre = signed(t)
            with np.load(RUNS / label / ("native" + side + ".npz")) as file:
                x, time = file["stress"], file["time"]
            for k in (x.argmin(), x.argmax()):
                i = np.argmin(abs(d["forces"][:, 0] - time[k]))
                assert abs(d["forces"][i, 0] - time[k]) < 1.0e-7
                load = d["forces"][i, 1:].reshape(2, 3)[j]
                s = deepcopy(t)
                ramp(s, load)
                ref = signed(s) - pre
                dyn = x[k] - pre
                rows.append(
                    {
                        "run": label,
                        "tower": side,
                        "time_s": time[k],
                        "force_N": norm(load),
                        "pre_MPa": pre,
                        "delta_MPa": dyn,
                        "static_MPa": ref,
                        "excess_MPa": dyn - ref,
                        "ratio": dyn / ref if abs(ref) > 1.0 else "",
                    }
                )
    save("extrema", rows)


def ringing():
    rows = []
    for label, release in [
        ("Cstand", 0.0),
        ("ABstand", 0.0),
        ("Cascent", 9.8),
        ("Chang", 10.82),
        ("Cseat", 10.82),
        ("Cnoair", 0.0),
        ("Cnoair125", 0.0),
    ]:
        ts, _, d, _ = history(label)
        clock = d["time"]
        for j, t in enumerate(ts):
            pos = (d["head"][:, j, :3] - t.q0[:3]) @ t.axis
            sos = butter(4, [5, 80], fs=500, btype="bandpass", output="sos")
            fast = sosfiltfilt(sos, pos)
            slack = d["guys"][:, j, 1].min(1) <= 1e-6
            windows = [
                (str(i), release + i * 0.5, release + (i + 1) * 0.5) for i in range(12)
            ]
            for k in np.flatnonzero(slack[:-1] & ~slack[1:]) + 1:
                windows.extend(
                    [
                        ("before", clock[k] - 0.05, clock[k]),
                        ("after", clock[k], clock[k] + 0.05),
                    ]
                )
            for event, a, b in windows:
                if b > clock[-1] + 1.0e-6 or a < 0:
                    continue
                mask = (clock >= a) & (clock < b)
                rows.append(
                    {
                        "run": label,
                        "tower": t.side,
                        "event": event,
                        "start_s": a,
                        "end_s": b,
                        "rms_mm": 1000 * np.sqrt(np.mean(fast[mask] ** 2)),
                        "max_N": norm(d["load"][mask, j]).max(),
                        "peak_MPa": d["stress"][mask, j].max(),
                    }
                )
    save("ringing", rows)


if __name__ == "__main__":
    peaks()
    ringing()
