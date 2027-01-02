"""Small tables from native audit extrema and sampled histories, SI unless labelled."""

import csv
import json
import pickle
import sys
from collections import defaultdict
from copy import deepcopy

import numpy as np
from scipy.signal import find_peaks

from ..dynamics.results import norm, rainflow, stresses, trace
from ..dynamics.statics import ramp
from .run import CASES, CHECK, EXTRA, OUT, RUNS

NOMINAL = [k for k in CASES if k not in CHECK]
LABELS = [method + c for c in NOMINAL for method in ("AB", "C")] + [
    "C" + k for k in EXTRA
]


def save(key, rows):
    with (OUT / (key + ".csv")).open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=dict.fromkeys(k for row in rows for k in row),
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: format(v, ".8g") if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def history(label):
    method = "AB" if label.startswith("AB") else "C"
    path = RUNS / label
    parts, audits = [], []
    while True:
        audits.append(json.loads((path / "audit.json").read_text()))
        with np.load(path / "data.npz") as data:
            parts.append(dict(data))
        name = path.name[len(method) :]
        parent = CASES[EXTRA.get(name, {}).get("source", name)][0]
        if not parent:
            break
        path = RUNS / (method + parent)
    with (path / "start").open("rb") as f:
        towers, line = pickle.load(f)
    d = parts[0].copy()
    for k in d.keys() - {"slack", "counts", "low", "bearing", "vm", "when"}:
        d[k] = np.concatenate([p[k] for p in reversed(parts)])
    assert np.all(np.diff(d["time"]) > 0)
    return towers, line, d, audits


def sections(t, q):
    # Beam and pressure recoveries depend only on current geometry.
    return t.unpack(
        np.array([t.evaluate(x.astype(float), t.force, t.history)[2] for x in q])
    )


def material(t, m):
    A, I, J, r = t.props
    axial = m[:, :, 0] / A / 1e6
    bend = m[:, :, [4, 8]] * (r / I / 1e6)[:, None]
    shear = m[:, :, [3, 7]] * (r / J / 1e6)[:, None]
    high = 0.5 * (axial[:, :, None] + bend)
    low = 0.5 * (axial[:, :, None] - bend)
    return {
        "p1_MPa": (high + np.hypot(high, shear)).max(),
        "p3_MPa": (low - np.hypot(low, shear)).min(),
        "compress_N": m[:, :, 0].min(),
        "tensile_N": m[:, :, 0].max(),
        "bend_Nm": m[:, :, [4, 8]].max(),
        "torsion_Nm": abs(m[:, :, [3, 7]]).max(),
    }


def reference(t, j, d, fibre, sig, meta, rows):
    # Independent monotone loading from installed history at each selected time.
    f = d["load"][::5, j].astype(float)
    head = (d["q"][:, j, :3] - t.q0[:3]) @ t.axis * 1000
    assert len(f) == len(head)
    for reason, k in [
        ("traction", norm(f).argmax()),
        ("fibre", abs(sig - sig[0]).argmax()),
        ("head", abs(head).argmax()),
    ]:
        static = deepcopy(t)
        row = dict(
            **meta,
            state=reason,
            time_s=d["frames"][k],
            element=t.elements[fibre[0]],
            end=fibre[1],
            deg=fibre[2] * 22.5,
            force_N=norm(f[k]),
            pre_MPa=sig[0],
            dynamic_MPa=sig[k] - sig[0],
            dynamic_mm=head[k],
        )
        rows.append(row)
        try:
            ramp(static, f[k])
        except (ArithmeticError, ValueError):
            row["status"] = "unresolved"
            continue
        r = static.evaluate(static.q0, f[k], static.history)[0]
        m = static.unpack(static.y0)[0]
        stress = trace(t, m[None], *fibre)[0] - sig[0]
        displacement = (static.q0[:3] - t.q0[:3]) @ t.axis * 1000
        row.update(
            status="solved",
            residual=abs(r).max(),
            static_MPa=stress,
            static_mm=displacement,
            excess_MPa=row["dynamic_MPa"] - stress,
            excess_mm=head[k] - displacement,
        )
        if abs(stress) > 1:
            row["stress_ratio"] = row["dynamic_MPa"] / stress
        if abs(displacement) > 1:
            row["head_ratio"] = head[k] / displacement


def tower(t, j, d, a, label, tables):
    meta = {"run": label, "tower": t.side}
    pk = a["peak"]
    m, _, _, _ = sections(t, d["q"][:, j])
    vm, amp, _, _ = stresses(t, m)
    probe = np.unravel_index(amp.argmax(), amp.shape)
    sigma = trace(t, m, *probe)
    top = d["vm"][j].argmax()
    chord = np.array(["Chord" in e for e in t.elements])
    if label[1:] not in EXTRA:
        for i, e in enumerate(t.elements):
            tables["members"].append(
                dict(
                    **meta,
                    element=e,
                    vm_MPa=d["vm"][j, i],
                    time_s=d["when"][j, i],
                    amplitude_MPa=amp[i].max(),
                )
            )
    head = (d["head"][:, j, :3] - t.q0[:3]) @ t.axes.T * 1000
    rot = d["head"][:, j, 3:] - t.q0[3:6]
    base = d["foot"][:, j] - d["foot"][0, j]
    soil = d["soil"][:, j]
    f = d["load"][:, j] @ t.axes.T
    tables["response"].append(
        dict(
            **meta,
            anchor_N=pk["peak"][j],
            inward_N=f[:, 0].max(),
            side_N=abs(f[:, 1]).max(),
            down_N=-f[:, 2].min(),
            moment_Nm=norm(d["moment"][:, j]).max(),
            extension_m=d["bungee"][:, j].max(),
            vm_MPa=d["vm"][j, top],
            time_s=d["when"][j, top],
            member=t.elements[top],
            chord_MPa=d["vm"][j, chord].max(),
            secondary_MPa=d["vm"][j, ~chord].max(),
            **material(t, m),
            fibre=t.elements[probe[0]],
            end=probe[1],
            deg=probe[2] * 22.5,
            pre_MPa=sigma[0],
            mean_MPa=sigma.mean(),
            range_MPa=np.ptp(sigma),
            amplitude_MPa=amp.max(),
            cycles5=sum(n for span, _, n in rainflow(sigma) if span >= 5),
            inward_mm=head[:, 0].max(),
            outward_mm=-head[:, 0].min(),
            side_mm=abs(head[:, 1]).max(),
            vertical_mm=abs(head[:, 2]).max(),
            rotation_mrad=norm(rot).max() * 1000,
            twist_mrad=abs(rot[:, 2]).max() * 1000,
            velocity_m_s=norm(d["velocity"][:, j, :3]).max(),
            acc_m_s2=norm(d["acc"][:, j]).max(),
            min_contact=d["bearing"][j],
            peak_kPa=soil[:, 3].max() / 1000,
            horizontal_N=norm(soil[:, :2]).max(),
            vertical_N=soil[:, 2].max(),
            rotation_base_mrad=1000 * norm(base[:, 3:]).max(),
            drift_mm=1000 * norm(base[:, :2]).max(),
            slide_mm=1000 * pk["slip"][j],
            friction_J=d["friction"][-1, j],
            plate_J=d["to_plate"][-1, j],
            received_J=d["received"][-1, j],
            returned_J=d["returned"][-1, j],
            damp_J=d["damping"][-1, j],
            sample_vm_MPa=vm.max(),
        )
    )
    g = d["guys"][:, j, 0]
    for i, name in enumerate(t.names):
        tables["guys"].append(
            dict(
                **meta,
                guy=name,
                installed_N=g[0, i],
                min_N=d["low"][j, 0, i],
                max_N=pk["guys"][j][0][i],
                head_slack_s=d["slack"][j, 0, i],
                any_slack_s=d["slack"][j, 1, i],
                returns=d["counts"][j, 1, i],
            )
        )
    if label[1:] not in EXTRA and label not in ("Chold", "Cempty", "ABhold", "ABempty"):
        reference(t, j, d, probe, sigma, meta, tables["static"])
        for k in range(0, len(sigma), 5):
            tables["fibres"].append(
                dict(**meta, time_s=d["frames"][k], stress_MPa=sigma[k])
            )
    for k in (0.0, 3.5, 7.0, 10.5, 14.0):
        ix = (d["frames"] >= k) & (d["frames"] < k + 3.5)
        if ix.sum() > 1:
            tables["cycles"].append(
                dict(
                    **meta,
                    start_s=k,
                    peak_MPa=d["stress"][::5, j][ix].max(),
                    amplitude_MPa=np.ptp(sigma[ix]) / 2,
                    head_range_mm=np.ptp(head[::5, 0][ix]),
                    upper_sum_N=g[::5, :6][ix].sum(1).max(),
                    middle_sum_N=g[::5, 6:][ix].sum(1).max(),
                )
            )


def reduce(label, tables):
    ts, line, d, audits = history(label)
    a = audits[0]
    pk = a["peak"]
    span = norm(
        (d["exit"][:, 1] - d["exit"][:, 0])
        + ts[1].X[0]
        + ts[1].u[0]
        - ts[0].X[0]
        - ts[0].u[0]
    )
    z = d["walker"][:, 2]
    time = d["time"]
    peaks = find_peaks(z, distance=1250, prominence=0.1)[0]
    name = label.removeprefix("AB").removeprefix("C")
    rel = CASES[EXTRA.get(name, {}).get("source", name)][3]
    k = np.searchsorted(time, rel - 1.0e-6)
    tables["cases"].append(
        dict(
            run=label,
            passed=a["passed"],
            duration_s=time[-1],
            cut_m=line.cut,
            span_m=span[0],
            closure_mm=1000 * (span[0] - span.min()),
            lengthen_mm=1000 * (span.max() - span[0]),
            relative_mm=1000
            * norm(np.diff(d["head"][:, :, :3] - d["head"][0, :, :3], axis=1)).max(),
            descent_m=z[0] - z.min() if not line.empty else "",
            minimum_s=time[z.argmin()] if not line.empty else "",
            lateral_m=abs(d["walker"][:, 1]).max(),
            release_v=d["speed"][k, 0] if k < len(time) else "",
            release_z=z[k] if k < len(time) else "",
            period_s=np.diff(time[peaks]).mean() if len(peaks) > 1 else "",
            rise_m=z.max() - z[0],
            leash_N=pk["peak_leash"],
            **{
                key: a["mount"].get(key)
                for key in ("engage", "first", "grab", "seated")
            },
            peak_N=max(pk["peak"]),
            vm_MPa=max(pk["stress"]),
            **{
                key: d[key][-1]
                for key in (
                    "muscle",
                    "pull",
                    "rubber",
                    "web",
                    "release",
                    "slide",
                    "grip",
                    "cushion",
                    "lateral",
                )
            },
            air_J=d["air"][-1, 1],
            error_J=pk["error"],
            line_J=pk["line_error"],
            tower_J=max(pk["tower_error"]),
            projection_J=max(pk["projection"]),
            shear_J=max(pk["shear"]),
            tape_J=pk["tape_error"],
            cancellation_J=max(pk["cancel"]) if label.startswith("C") else "",
            momentum_Ns=max(pk["momentum_error"]),
            retries=a["retries"],
            runtime_s=sum(i["seconds"] for i in audits),
            segment_wall_s=a["wall"],
            rss_MiB=a["rss"] / 1024,
        )
    )
    for j, t in enumerate(ts):
        tower(t, j, d, a, label, tables)
    for key, names in [
        (
            "line_J",
            "walkerK walkerG lineK lineG ringK ringG web rubber webBranch rubberBranch leash leg tape seat",
        ),
        ("structure_J", "frameK guyK beam beamG guy guyG contact"),
    ]:
        for i, name in enumerate(names.split()):
            x = d[key][..., i].reshape(len(time), -1)
            for j, y in enumerate(x.T):
                tables["storage"].append(
                    {
                        "run": label,
                        "system": "AB"[j] if key == "structure_J" else "line",
                        "term": name,
                        "initial_J": y[0],
                        "min_change_J": y.min() - y[0],
                        "max_change_J": y.max() - y[0],
                        "change_J": y[-1] - y[0],
                    }
                )


if __name__ == "__main__":
    tables = defaultdict(list)
    for label in sys.argv[1:] or LABELS:
        print(label, flush=True)
        reduce(label, tables)
    for name, rows in tables.items():
        save(name, rows)
