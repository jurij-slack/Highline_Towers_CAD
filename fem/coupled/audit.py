"""Regression checks on the full local archives. Run separately from unit tests."""

import json

import numpy as np

from ..beam import rotate
from .results import energy_status, read
from .study import CONFIG
from .verify import table


def check(name):
    ts, _, meta, x = read(name)
    opts = meta["options"]
    replay = opts.get("rigid_replay", False)
    t = x["time"]
    dt = x["dt"]
    np.testing.assert_allclose(np.diff(t), dt[1:], atol=2e-15)
    np.testing.assert_allclose(t[-1], meta["case"].get("seconds", 6))
    for k in ("rubber", "web", "friction", "damping", "received", "returned"):
        assert np.diff(x[k], axis=0).min() >= -1e-10, (name, k)
    np.testing.assert_allclose(x["received"] - x["returned"], x["to_plate"], atol=1e-9)
    total = x["line_error"] + (
        x["tower_error"] + x["projection"] + x["to_plate"] + x["to_line"]
    ).sum(1)
    np.testing.assert_allclose(total, x["global_error"], atol=1e-9)
    assert abs(x["newton_error"]).max() < opts["newton"]
    assert abs(x["mismatch"]).max() < opts["force"]
    assert abs(x["speed_error"]).max() < opts["velocity"]
    assert abs(x["impulse_error"]).max() < 0.001
    assert abs(x["momentum_error"]).max() < 0.001
    if replay:
        assert np.all(x["to_line"] == 0) and abs(x["global_error"]).max() > 100
    else:
        assert abs(x["power_error"]).max() < 1e-8
        assert abs(x["to_line"] + x["to_plate"]).max() < 1e-8
    if name == "hold":
        assert abs(x["speed"]).max() < 1e-7 and not np.any(x["velocity"])
    if name == "bounce":
        assert 2.45 < meta["off"] < 2.55 and 120 < x["muscle"][-1] < 200
    if name == "standing":
        assert 0.096 < meta["events"][0]["time_s"] < 0.098
        assert np.all((x["to_plate"][-1] > 40) & (x["to_plate"][-1] < 200))
    status = energy_status(abs(x["global_error"]).max(), opts)
    errors = []
    for j, tower in enumerate(ts):
        q = x["q"][:, j, :6].astype(float)
        v = x["velocity"][:, j]
        delta = dt[1:, None] * (v[1:] + v[:-1]) * 0.5
        assert abs(np.diff(q, axis=0) - delta).max() < 2e-8
        work = abs(np.sum(x["mismatch"][1:, j] * delta, axis=1))
        assert work.max() < opts["work"]
        arm = rotate(q[:, 3:]) @ (tower.R[0] @ tower.arm)
        exit_point = tower.X[0] + tower.u[0] + q[:, :3] + arm
        gap = abs(exit_point - x["position"][:, j - 3]).max()
        torque = abs(np.cross(arm, x["load"][:, j]) - x["moment"][:, j]).max()
        if not replay:
            assert gap < 5e-6
        assert torque < 2e-5
        errors.append((gap, torque, work.max(), abs(work).sum()))
    gap, moment, work, accumulated = np.max(errors, axis=0)
    return {
        "case": name,
        "energy_check": status,
        "max_structural_step_J": abs(np.diff(x["tower_error"], axis=0)).max(),
        "smallest_step_us": dt[1:].min() * 1e6,
        "gap_m": gap,
        "moment_Nm": moment,
        "max_iteration_J": work,
        "sum_abs_iteration_J": accumulated,
    }


def compare(a, b):
    # Compare interval mean vectors on common 1 ms bins by integrating impulse.
    _, _, _, x = read(a)
    _, _, _, y = read(b)
    clock = np.arange(6001) * 0.001

    def samples(data):
        t = data["time"]
        z = np.interp(clock, t, data["z"][:, 0])
        impulse = data["impulse"][:, 0].cumsum(0)
        forces = np.diff(np.array([np.interp(clock, t, u) for u in impulse.T]), axis=1).T * 1000
        return z - z[0], forces

    za, fa = samples(x)
    zb, fb = samples(y)
    rms = lambda d: np.sqrt(np.mean(d * d))
    diff = np.linalg.norm(fa - fb, axis=1)
    return {
        "first": a,
        "second": b,
        "COM_rms_m": rms(za - zb),
        "first_100ms_A_rms_N": rms(diff[:100]),
        "early_A_rms_N": rms(diff[:300]),
        "full_A_rms_N": rms(diff),
        "A_net_difference_J": x["to_plate"][-1, 0] - y["to_plate"][-1, 0],
    }


def guy_defect(name):
    """Independent trapezoid error of each upper EA guy, including slack changes."""
    ts, _, _, x = read(name)
    for j, t in enumerate(ts):
        q = x["q"][:, j].astype(float)
        for i, row in enumerate(t.inputs[4]):
            L, EA = row[4:6]
            if not EA:
                continue
            k = int(row[0])
            p = np.zeros((len(q), t.ns + 1, 3))
            p[:, 0] = q[:, 6 * k : 6 * k + 3] + rotate(q[:, 6 * k + 3 : 6 * k + 6]) @ (
                t.R[k] @ row[1:4]
            )
            p[:, 1:-1] = q[:, 6 * t.nn :].reshape(len(q), t.ng, t.ns - 1, 3)[:, i]
            d = row[7:].reshape(-1, 3) + np.diff(p, axis=1)
            length = np.linalg.norm(d, axis=2)
            strain = np.maximum(length / L - 1, 0.0)
            f = (EA * strain / length)[:, :, None] * d
            defect = np.diff(0.5 * EA * L * strain**2, axis=0) - np.sum(
                0.5 * (f[1:] + f[:-1]) * np.diff(d, axis=0), axis=2
            )
            switched = np.diff(strain > 0, axis=0)
            yield {
                "case": name,
                "side": t.side,
                "name": t.names[i],
                "error_J": defect.sum(),
                "crossing_J": defect[switched].sum(),
                "peak_N": EA * strain.max(),
            }


if __name__ == "__main__":
    cases = json.loads(CONFIG.read_text())["cases"]
    entries = [check(name) for name in cases]
    table("audit", entries)
    table(
        "guy_error",
        [
            row
            for case in ("standing", "coarse", "undamped", "undamped250", "undamped100", "adaptive")
            for row in guy_defect(case)
        ],
    )
    for entry in entries:
        if entry["energy_check"] == "FAIL":
            print("REJECTED for physical comparison", entry["case"])
    table(
        "sensitivity",
        [
            compare(a, b)
            for a, b in (
                ("coarse", "micro"),
                ("coarse", "group"),
                ("window", "coarse"),
                ("group", "half"),
                ("coarse", "half"),
                ("standing", "fine"),
                ("micro", "standing"),
                ("standing", "replay"),
                ("bounce", "entry_replay"),
            )
        ],
    )

    unexpected = [
        e["case"]
        for e in entries
        if e["energy_check"] == "FAIL" and not cases[e["case"]].get("diagnostic")
    ]
    if unexpected:
        raise ArithmeticError(("Global energy error", unexpected))
