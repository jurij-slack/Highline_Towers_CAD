"""Reduce accepted states, with the same signed generators as FEM 3.2."""

import csv
import json
from functools import lru_cache

import numpy as np
from scipy.sparse.linalg import splu

from ..beam import rotate
from ..bounce.model import Run
from ..bounce.study import cases
from ..dynamics.loads import OUT as OLD
from ..dynamics.modal import response_map
from ..dynamics.results import norm, rainflow, stresses, trace
from .line import install
from .study import CONFIG, RUNS, energy_status
from .verify import table


@lru_cache(5)
def geometry(layout, n, entry, hardware, ring, walker):
    # Only parameters affecting the installed structural reference belong
    # in this cache key. Recreate the actual line settings per recording.
    c = cases()["b150" if entry else "standing"] | {
        "elements": n,
        "ring_kg": ring,
        "walker_kg": walker,
    }
    return install(c, layout, hardware)[0]


def read(name, root=RUNS):
    folder = root / name
    info = json.loads((folder / "run.json").read_text())
    c = info["settings"]
    ts = geometry(
        info["layout"],
        c["elements"],
        bool(c["incoming"]),
        info["case"].get("hardware", 0.1),
        c["ring_kg"],
        c["walker_kg"],
    )
    l = Run(c)
    if info["case"].get("hold"):
        l.control[0] = 1e15
    with np.load(folder / "ledger.npz") as data:
        x = dict(data)
    for k, m in (("q", 2 * ts[0].nd), ("output", 2 * ts[0].outsize), ("position", 3 * len(l.q))):
        x[k] = np.memmap(folder / k, np.float32, "r").reshape(
            len(x["time"]), 2 if k != "position" else -1, m // 2 if k != "position" else 3
        )
    return ts, l, info, x


def spectral(load, dt):
    # Interpolate interval means only if recovery subdivided a step.
    step = dt.max()
    t = np.cumsum(dt) - 0.5 * dt
    clock = (np.arange(round(dt.sum() / step)) + 0.5) * step
    z = np.array([np.interp(clock, t, c) for c in load.T]).T
    h = np.hanning(len(z))
    f = np.fft.rfftfreq(len(z), step)
    a = 2 * norm(np.fft.rfft((z - z.mean(0)) * h[:, None], axis=0)) / h.sum()
    return f, a


def frequency(load, dt):
    f, a = spectral(load, dt)
    result = {"near_sway_N": norm(a[(f > 10) & (f <= 12.5)])}
    for lo, hi in ((2, 10), (10, 30), (30, 100), (100, 400)):
        active = (f > lo) & (f <= hi)
        i = np.argmax(active * a)
        result[f"peak{lo}_Hz"] = f[i]
        result[f"amp{lo}_N"] = a[i]
    return result


def structure(t, j, x, meta, probes, tables):
    q = x["q"][:, j].astype(float)
    m, g, p, _ = t.unpack(x["output"][:, j])
    vm, amp, _, _ = stresses(t, m)
    u = 1000 * (t.u[0] + q[:, :3]) @ t.axes.T
    i = t.foot * 6
    base = t.u[t.foot] + q[:, i : i + 3]
    R = rotate(q[:, i + 3 : i + 6]) @ t.R[t.foot]
    tilt = np.arccos(np.clip(R[:, 2, 2], -1, 1))
    lift = np.maximum(
        0,
        base[:, 2] + t.thickness * (1 - R[:, 2, 2]) + t.width / 2 * abs((R @ t.Q)[:, 2, :2]).sum(1),
    )
    probes = probes | {"critical": np.unravel_index(amp.argmax(), amp.shape)}
    curves = {}
    for key, (idx, end, k) in probes.items():
        sig = curves[key] = trace(t, m, idx, end, k)
        cycles = sum(count for span, _, count in rainflow(sig) if span >= 5)
        tables["fibres"].append(
            dict(
                **meta,
                probe=key,
                element=t.elements[idx],
                end=end,
                deg=k * 22.5,
                minimum=sig.min(),
                maximum=sig.max(),
                amplitude=np.ptp(sig) / 2,
                over5=cycles,
            )
        )
    for k, guy in enumerate(t.names):
        force = g[:, k, 0]
        tables["guys"].append(
            dict(
                **meta,
                guy=guy,
                min_N=force.min(),
                max_N=force.max(),
                slack_s=x["dt"] @ (force == 0),
                any_slack_s=x["dt"] @ (g[:, k, : t.ns] == 0).any(1),
            )
        )
    # Static incremental reference per ENU unit force at the common start.
    modes = splu(t.K).solve(t.port.T)
    brace = response_map(t, modes)["c3_1"]
    delta = x["mean"][:, j] - t.force

    def factor(y, gradient):
        ref = abs(delta @ gradient).max()
        return abs(y - y[0]).max() / ref if ref > 1e-6 else ""

    tables["response"].append(
        dict(
            **meta,
            peak_N=x["peak"][:, j].max(),
            L_mm=abs(u[:, 0]).max(),
            T_mm=abs(u[:, 1]).max(),
            acc=norm(x["acc"][:, j]).max(),
            vm=vm.max(),
            amp=amp.max(),
            brace_amp=np.ptp(curves["brace"]) / 2,
            L_DAF=factor(u[:, 0], 1000 * t.axis @ modes[:3]),
            brace_DAF=factor(curves["brace"], brace),
            slack_s=x["dt"] @ (g[:, :, 0] == 0).any(1),
            tilt_mrad=tilt.max() * 1000,
            lift_mm=lift.max() * 1000,
            drift_mm=1000 * norm(base[:, :2]).max(),
            slip_mm=x["slip"][:, j].max() * 1000,
            contact=(p > 0).mean(1).min(),
            kPa=p.max() / 1000,
        )
    )
    np.savez(
        RUNS / meta["case"] / (t.side + ".npz"),
        **curves,
        head=u,
        lift=lift,
        guys=g[:, :, 0],
        tilt=tilt,
    )
    if meta["case"] != "hold":
        tables["spectra"].append(dict(**meta, **frequency(x["mean"][1:, j], x["dt"][1:])))
    tables["transfer"].append(
        dict(
            **meta,
            **{
                k: x[k][-1, j]
                for k in (
                    "received",
                    "returned",
                    "to_plate",
                    "to_line",
                    "discrete",
                    "damping",
                    "friction",
                )
            },
            projection=abs(x["projection"][:, j]).max(),
            error=abs(x["tower_error"][:, j]).max(),
        )
    )


def reduce(name, tables, locations):
    ts, l, info, x = read(name)
    perf = info["performance"]
    tables["performance"].append(dict(case=name, **perf))
    tables["balance"].append(
        dict(
            case=name,
            **{
                k: abs(x[k]).max()
                for k in (
                    "global_error",
                    "line_error",
                    "tower_error",
                    "projection",
                    "momentum_error",
                    "power_error",
                    "impulse_error",
                    "mismatch",
                    "speed_error",
                    "newton_error",
                )
            },
            work_residual=abs(x["to_plate"] + x["to_line"]).max(),
            signed=x["global_error"][-1],
            muscle=x["muscle"][-1],
            rubber=x["rubber"][-1],
            web=x["web"][-1],
            loss=x["damping"][-1].sum() + x["friction"][-1].sum() + x["web"][-1] + x["rubber"][-1],
        )
    )
    events = [e for e in info["events"] if e["kind"] == "engage"]
    off = info["off"]
    first = events[0] if events else {}
    z = x["z"][:, 0]
    tables["motion"].append(
        {
            "case": name,
            "n": l.n,
            "us": info["settings"]["step_us"],
            "H_us": info["options"]["step_us"],
            "window": info["options"]["window"],
            "A_N": info["initial_N"][0],
            "B_N": info["initial_N"][1],
            "sag_m": info["sag"],
            "tower_N": max(info["tower_residual"]),
            "line_N": info["residual"],
            "off_s": off if off >= 0 and not info["case"].get("hold") else "",
            "engage_s": first.get("time_s", ""),
            "ring_v": first.get("ring_v_m_s", ""),
            "count": len(events),
            "peak_ring": x["peak_ring"].max(),
            "leash_N": x["peak_leash"].max(),
            "drop_m": np.interp(off, x["time"], z) - z.min(),
            "travel_m": np.ptp(z),
        }
    )
    for j, t in enumerate(ts):
        # Use the same two 3.2 standing probes even on entry.
        probes = {
            key: (t.elements.index(row["element"]), int(row["end"]), float(row["deg"]) / 22.5)
            for key, row in locations[info["layout"], t.side].items()
        }
        structure(t, j, x, {"case": name, "side": t.side}, probes, tables)
    print(name, round(abs(x["global_error"]).max(), 4), flush=True)


def main():
    tables = {
        k: []
        for k in (
            "performance",
            "motion",
            "balance",
            "response",
            "transfer",
            "spectra",
            "guys",
            "fibres",
        )
    }
    locations = {}
    with (OLD / "fibres.csv").open() as f:
        for r in csv.DictReader(f):
            if r["case"] == "standing" and r["probe"] in ("brace", "range"):
                locations.setdefault((r["config"], r["side"]), {})[r["probe"]] = r
    for name in json.loads(CONFIG.read_text())["cases"]:
        reduce(name, tables, locations)
    # Carry the energy verdict with every physical result, including
    # diagnostic controls whose run completed but whose energy test failed.
    status = {}
    for row in tables["balance"]:
        name = row["case"]
        options = json.loads((RUNS / name / "run.json").read_text())["options"]
        status[name] = energy_status(row["global_error"], options)
    for k, rows in tables.items():
        table(k, [r | {"energy_check": status[r["case"]]} for r in rows])


if __name__ == "__main__":
    main()
