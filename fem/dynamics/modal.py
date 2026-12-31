"""Full-block prestressed eigensystems and point-force transfer functions."""

import csv

import numpy as np
from scipy.linalg import eigh
from scipy.signal import find_peaks
from scipy.sparse.linalg import eigsh

from ..beam import rotate
from .loads import OUT, RUNS
from .transient import models

DIR = "LTU"


def table(name, rows):
    with (OUT / (name + ".csv")).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: f"{v:.8g}" if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def modes(t, limit=None):
    if limit is None:
        lam, P = eigh(t.K.toarray(), t.M.toarray(), driver="gvd")
    else:
        lam, P = eigsh(t.K, limit, t.M, sigma=0)
    if lam.min() <= 0:
        raise ArithmeticError(("Unstable tangent", lam[:6]))
    # Fix signs by the largest translational component.
    u = P[: 6 * t.nn].reshape(t.nn, 6, -1)[:, :3].reshape(3 * t.nn, -1)
    P *= np.sign(u[abs(u).argmax(0), np.arange(P.shape[1])])
    return np.sqrt(lam), P


def characteristics(t, P, w):
    MP = t.M @ P
    n = 6 * t.nn
    rigid = np.zeros((t.nd, 3))
    rigid[:n].reshape(-1, 6, 3)[:, :3] = t.axes.T
    rigid[n:].reshape(-1, 3, 3)[:] = t.axes.T
    gamma = rigid.T @ MP
    load = t.axes @ t.port @ P
    support = (P[n:] * MP[n:]).sum(0)
    nodal = (P[:n] * MP[:n]).reshape(t.nn, 6, -1).sum(1)
    # Diagnostic labels only. Mixed modes retain the underlying continuous measures.
    frame = P[:n].reshape(t.nn, 6, -1)
    tilt = np.linalg.norm(frame[t.foot, 3:5], axis=0)
    twist = np.abs(frame[0, 5])
    lateral = np.linalg.norm(frame[0, :2], axis=0)
    tags = np.select(
        [
            support > 0.5,
            (w > 2 * np.pi * 150) & (nodal[0] < 0.05),
            twist * 0.17 > lateral,
            abs(frame[0, 2]) > lateral,
            12 * tilt > lateral * 0.65,
        ],
        ["guy", "local", "twist", "vertical", "rocking"],
        "bending",
    )
    return gamma, load, support, tilt, twist, tags


def response_map(t, P):
    # Derivative in modal directions, including transported fibre axes.
    out = []
    for p in P.T:
        h = 2.0e-6 / np.max(abs(p))
        a, b = (t.evaluate(t.q0 + s * h * p, t.force, t.history, True)[2] for s in (1, -1))
        out.append((a - b) / (2 * h))
    member, guys, _, soil = t.unpack(np.array(out))
    area, I, _J, r = t.props
    normal = member[:, :, 0] / area
    # Positive generator u at upper end of first X34V chord 3 segment and
    # lower end above its loop. Also the plate end of upper chords 1 and 3.
    probes = {}
    for chord, seg, end in ((3, "1", 1), (3, "2_above", 0), (1, "12", 1), (3, "12", 1)):
        i = next(
            i
            for i, e in enumerate(t.elements)
            if e.endswith(f"X34V_5000_3_Chord_{chord}_seg_{seg}")
        )
        probes[f"c{chord}_{seg}"] = (
            normal[:, i] + (1 - 2 * end) * member[:, i, 2 + 4 * end] * r[i] / I[i]
        ) / 1e6
    base = t.foot * 6
    return dict(
        **{f"u{d}": a for d, a in zip(DIR, t.axes @ P[:3])},
        **{f"r{d}": a for d, a in zip(DIR, t.axes @ P[3:6])},
        **probes,
        **{k: g for k, g in zip(t.names, guys[:, :, 0].T)},
        **{f"F{d}": a for d, a in zip(DIR, t.axes @ soil[:, :3].T)},
        **{f"M{d}": a for d, a in zip(DIR, t.axes @ soil[:, 3:6].T)},
        **{f"base{d}": a for d, a in zip(DIR, t.axes @ P[base + 3 : base + 6])},
    )


def frf(t, w, P, zeta=0.01):
    outputs = response_map(t, P)
    B = t.axes @ t.port @ P
    f = np.unique(
        np.r_[
            np.arange(0, 600.01, 0.2),
            np.arange(0.01, 30, 0.02),
            w[w < 2 * np.pi * 600] / (2 * np.pi),
        ]
    )
    H = np.empty((len(f), 3, len(outputs)), complex)
    L = np.array(list(outputs.values()))
    for i in range(0, len(f), 250):
        omega = 2 * np.pi * f[i : i + 250, None]
        dyn = 1 / (w**2 - omega**2 + 2j * zeta * w * omega)
        for j in range(3):
            H[i : i + 250, j] = (dyn * B[j]) @ L.T
    return f, list(outputs), H, L


def analyse(t, key, limit=None):
    t.prepare(t.stage_force)
    w, P = modes(t, limit)
    gamma, B, support, tilt, twist, tags = characteristics(t, P, w)
    MP, KP = t.M @ P, t.K @ P
    err = np.linalg.norm(KP - MP * w**2, axis=0) / np.linalg.norm(KP, axis=0)
    gram = np.max(abs(P.T @ MP - np.eye(len(w))))
    kerr = np.max(abs((P / w).T @ (KP / w) - np.eye(len(w))))
    _m, g, p, _ = t.unpack(t.y0)
    base = t.q0.reshape(-1, 3)[2 * t.foot : 2 * t.foot + 2]
    d = t.u[t.foot] + base[0] + t.inputs[6] @ (rotate(base[1]) @ t.R[t.foot] - np.eye(3)).T
    shear = np.linalg.norm(d[:, :2] - t.history[:, :2], axis=1) * t.inputs[1][2]
    data = {
        "block": key,
        "dofs": t.nd,
        "first_Hz": w[0] / (2 * np.pi),
        "modes600": (w < 1200 * np.pi).sum(),
        "contact": (p > 0).sum(),
        "at_limit": ((p > 0) & np.isclose(shear, 0.4 * p)).sum(),
        "min_N": g[:, : t.ns].min(),
        "legacy_error": t.static_error,
        "asym": t.asymmetry,
        "gram": gram,
        "stiffness": kerr,
        "residual": err.max(),
    }
    for i, d in enumerate(DIR):
        j = np.argmax(abs(B[i]) / w)
        data["dominant_" + d] = w[j] / (2 * np.pi)
        data["mass_" + d] = (gamma[i] ** 2).sum()
    print(data, flush=True)
    return data, w, P, (gamma, B, support, tilt, twist, tags)


def main():
    checks, selected, resonances = [], [], []
    for config in "BD":
        for (stage, side), t in models(config).items():
            key = f"{config}{side}{stage}"
            data, w, P, measures = analyse(t, key)
            checks.append(data)
            gamma, B, support, tilt, twist, tags = measures
            # Select by receptance residue, plus strongest spin and base tilt.
            pick = {0, *np.argmax(abs(B) / w, axis=1), np.argmax(tilt / w), np.argmax(twist / w)}
            local = tags == "local"
            nodal = (P[: 6 * t.nn] * (t.M @ P)[: 6 * t.nn]).reshape(t.nn, 6, -1).sum(1)
            pick.add(np.argmax(local * nodal.max(0) / w))
            for i in sorted(pick):
                row = {
                    "block": key,
                    "mode": i + 1,
                    "Hz": w[i] / (2 * np.pi),
                    "period_s": 2 * np.pi / w[i],
                    "label": tags[i],
                    "guy_share": support[i],
                    "tilt": tilt[i],
                    "twist": twist[i],
                }
                for j, d in enumerate(DIR):
                    row.update(
                        {
                            f"Gamma_{d}": gamma[j, i],
                            f"kg_{d}": gamma[j, i] ** 2,
                            f"load_{d}": B[j, i],
                        }
                    )
                selected.append(row)
            f, names, H, L = frf(t, w, P)
            for j, d in enumerate(DIR):
                for i, label in enumerate(names):
                    curve = abs(H[:, j, i])
                    peaks = find_peaks(curve)[0]
                    if len(peaks):
                        k = peaks[curve[peaks].argmax()]
                        resonances.append(
                            {
                                "block": key,
                                "input": d,
                                "output": label,
                                "static": curve[0],
                                "Hz": f[k],
                                "gain": curve[k],
                            }
                        )
            np.savez(
                RUNS / (key + ".npz"),
                w=w,
                P=P,
                gamma=gamma,
                B=B,
                share=support,
                tilt=tilt,
                twist=twist,
                label=tags,
                f=f,
                names=names,
                H=H,
                L=L,
                q0=t.q0,
                y0=t.y0,
                K=t.K.toarray(),
                M=t.M.toarray(),
            )
    table("eigen", checks)
    table("modes", selected)
    table("resonance", resonances)


if __name__ == "__main__":
    main()
