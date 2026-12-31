"""Blockwise full-step audit, peak extraction and portable state exports."""

import argparse
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np

from .model import HERE, OUT, SOURCE, Model, settings

FORCES = ("leash_N", "A_N", "B_N")
REACTIONS = [side+"_"+axis+"_N" for side in "AB" for axis in "ENU"]


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False, default=float)+"\n")


def integer(x):
    if not np.isclose(x, round(x), rtol=0, atol=1e-7) or x < 1:
        raise ValueError(f"Expected a positive whole number of steps, got {x}")
    return round(x)


def balance(m, h, impulse):
    """Trapezoid of external forces at the integration rate (Verlet kicks)."""
    h["total_J"] = sum(x for k, x in h.items() if k.endswith("_J"))
    for j, axis in enumerate("ENU"):
        external = -h[f"A_{axis}_N"] - h[f"B_{axis}_N"]
        external += h[f"guide_{axis}_N"] if j<2 else -m.mass.sum()*m.rig.g
        increments = .5*m.c["step_us"]*1e-6*(external[:-1]+external[1:])
        integral = np.r_[0., increments.cumsum()] + impulse[j]
        impulse[j] = integral[-1]
        h[f"residual_{axis}_Ns"] = h[f"P_{axis}_Ns"] - integral


def update_extrema(stats, h, dt, start):
    for k, a in h.items():
        field = stats.setdefault(k, {})
        for label, i in [("min", a.argmin()), ("max", a.argmax())]:
            old = field.get(label)
            if old is None or (a[i] < old[0] if label=="min" else a[i] > old[0]):
                field[label] = [a[i], (start+i)*dt]


def crossings(events, h, c, dt, start):
    for signal, up, down in [(h["distance_m"]-c["leash_m"], "engage", "slack"),
                             (h["com_v_m_s"], "bottom", "apex")]:
        for i in np.flatnonzero(np.diff(signal>0)):
            fraction = -signal[i]/(signal[i+1]-signal[i])
            event = dict(kind=up if signal[i+1]>0 else down, time_s=(start+i+fraction)*dt)
            for k in ("com_z_m", "com_v_m_s", "ring_z_m", "ring_v_m_s", "leash_N"):
                event[k] = h[k][i] + fraction*(h[k][i+1]-h[k][i])
            if up=="engage":
                event["leash_N"] = 0.
            events.append(event)


def simulate(c, output=None):
    m = Model(c)
    dt = c["step_us"]*1e-6
    stride = integer(c["sample_us"]/c["step_us"])
    total = integer(c["seconds"]/(dt*stride))*stride
    one_ms = integer(.001/dt)
    block = min(total, integer(.05/(dt*stride))*stride)
    if block%one_ms or total%one_ms or total < 20*one_ms:
        raise ValueError("Require whole ms blocks and at least 20 ms")
    q, v = m.q.copy(), np.zeros_like(m.q)
    impulse = np.zeros(3)
    extrema, events, windows, sampled = {}, [], {}, {}
    ranges = {name: dict(above_s=0., below_first_s=0., first_above_s=None, slack_s=0.)
              for name in m.names}
    early = {}
    loads = []
    export_step = integer(np.gcd(one_ms, max(1, round(10e-6/dt))))
    for start in range(0, total, block):
        size = min(block, total-start)
        h, states, tension = m.integrate(q, v, size, stride if output else None)
        balance(m, h, impulse)
        if not start:
            initial = h["total_J"][0]
        h["error_J"] = h["total_J"]-initial
        update_extrema(extrema, h, dt, start)
        if start*dt < .13:
            end = round(.13/dt)-start+1
            update_extrema(early, {k: h[k][:end] for k in FORCES}, dt, start)
        crossings(events, h, c, dt, start)
        for name, curve in zip(m.names, m.curves):
            lo, hi = h[name+"_min_N"][:-1], h[name+"_max_N"][:-1]
            r = ranges[name]
            r["above_s"] += dt*np.count_nonzero(hi > curve.y[-1])
            r["below_first_s"] += dt*h[name+"_below"][:-1].sum()
            if r["above_s"] and r["first_above_s"] is None:
                r["first_above_s"] = dt*(start+np.argmax(hi > curve.y[-1]))
            r["slack_s"] += dt*np.count_nonzero(lo == 0)
        for k in FORCES:
            bins = h[k][:-1].reshape(-1, one_ms)
            for label, a in (("mean", bins.mean(1)), ("peak", bins.max(1))):
                windows.setdefault(k+"_"+label, []).append(a)
        if output:
            keep = slice(None if start+size==total else -1)
            loads.append(np.column_stack([h[k][::export_step][keep] for k in REACTIONS]))
            for k, a in h.items():
                sampled.setdefault(k, []).append(a[::stride][keep].copy())
            sampled.setdefault("states", []).append(states[keep])
            sampled.setdefault("tension_N", []).append(tension[keep])
    events.sort(key=lambda e: e["time_s"])
    windows = {k: np.concatenate(v) for k, v in windows.items()}
    for k in FORCES:
        mean = np.convolve(windows[k+"_mean"], np.ones(20)/20, mode="valid")
        extrema[k+"_20ms"] = {"max": [mean.max(), (mean.argmax()+10)*.001]}
    summary = dict(config=c, extrema=extrema, first_130ms=early, events=events,
                   regimes=ranges, total_mass_kg=m.mass.sum())
    if output:
        output.mkdir(exist_ok=True, parents=True)
        summary["sha256"] = {p.name: sha256(p.read_bytes()).hexdigest() for p in
                             (SOURCE, HERE/"model.py", HERE/"step.cpp", HERE/"study.py")}
        for key in ("unloaded", "standing"):
            summary[key] = {k: np.asarray(v).tolist() for k,v in vars(m)[key].items() if k!="sections"}
        write_json(output/"summary.json", summary)
        save(m, output, sampled, windows, dt*stride)
        forces = np.concatenate(loads)
        np.savez_compressed(output/"loads.npz", time_s=np.arange(len(forces))*dt*export_step,
                            tower_N=forces.reshape(-1, 2, 3))
    return summary


def save(m, output, sampled, windows, interval):
    data = {k: np.concatenate(v) for k,v in sampled.items()}
    state = data.pop("states")
    pos = state[:, 0] @ m.basis + m.origin
    data.update(time_s=np.arange(len(pos))*interval, position_m=pos,
                velocity_m_s=state[:, 1] @ m.basis, ring_m=pos[:, m.ring],
                harness_m=pos[:, -1]+[0., 0., m.c["harness_m"]-m.c["com_m"]],
                extension_m=np.maximum(0., data["distance_m"]-m.c["leash_m"]),
                unloaded_m=m.q0[:-1] @ m.basis + m.origin, ring_index=m.ring,
                node_kg=m.mass, paths=m.names, path_nodes=m.nodes,
                element_rest_m=m.laws["f2"], bin_start_s=np.arange(len(windows["A_N_mean"]))*1e-3)
    for i, name in enumerate(m.names):
        if name.endswith(("internal", "external")):
            data[name+"_active"] = data["tension_N"][:, i] > 0.
    np.savez_compressed(output/"history.npz", **data, **windows)
    header = ["time_s", *REACTIONS, "A_N", "B_N"]
    np.savetxt(output/"tower_loads.csv", np.array([data[k] for k in header]).T,
               fmt="%.10g", header=",".join(header), delimiter=",", comments="")


def refinement(c):
    s = simulate(c)
    x = s["extrema"]
    row = dict(n=c["elements"], step_us=c["step_us"],
               engagement_s=s["events"][0]["time_s"], drop_m=x["com_z_m"]["max"][0]-x["com_z_m"]["min"][0],
               error_J=max(abs(v[0]) for v in x["error_J"].values()))
    for k in FORCES:
        row["early_"+k] = s["first_130ms"][k]["max"][0]
        row[k], row[k+"_time_s"] = x[k]["max"]
        row[k+"_20ms"] = x[k+"_20ms"]["max"][0]
    for k in ("outer_A_main", "loop_A_backup", "centre_backup", "end_A_rubber"):
        row[k+"_N"] = x[k+"_max_N"]["max"][0]
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=HERE/"default.json")
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--convergence", action="store_true")
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    c = settings(args.config)
    if args.convergence:
        args.output.mkdir(exist_ok=True, parents=True)
        cases = [(64, .5), (32, .25), (64, 1), (32, .5), (32, 1), (32, 2), (32, 4), (16, 1), (8, 1)]
        with ThreadPoolExecutor(args.jobs) as pool:
            rows = list(pool.map(refinement, [c | dict(elements=n, step_us=h) for n,h in cases]))
        with (args.output/"convergence.csv").open("w") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(sorted(rows, key=lambda x:(x["n"], -x["step_us"])))
    else:
        simulate(c, args.output)


if __name__=="__main__":
    main()
