"""Run an installation. Stream bulky fields, retain scalar ledgers in memory."""

import argparse
import json
import resource
from dataclasses import asdict
from pathlib import Path
from time import perf_counter

import numpy as np

from ..bounce.study import cases
from ..bounce.study import kernel as bounce_kernel
from ..fall.study import crossings, integer, write_json
from .line import clone, install, kernel
from .solver import Options, Solver
from .verify import OUT

RUNS = OUT / "runs"
CONFIG = Path(__file__).with_name("cases.json")


class Account:
    """Full momentum includes the eliminated anchor rows of consistent M."""

    def __init__(self, block):
        t = self.t = block.t
        self.C = block.C
        self.guy_mass = t.M - t.mass(frame_only=True)
        self.m = t.inputs[4][:, 6]
        self.weight = -t.inputs[1][0] * (
            t.inputs[2][:, 9].sum() + t.inputs[3][:, 21].sum() + self.m.sum() * t.ns
        )
        T = np.zeros((t.nd, 3))
        T[: 6 * t.nn].reshape(-1, 6, 3)[:, :3] = np.eye(3)
        T[6 * t.nn :].reshape(-1, 3, 3)[:] = np.eye(3)
        self.T = T
        self.last = block.start()

    def reactions(self, s):
        _, g, _, soil = self.t.unpack(s.y)
        return soil[:3], g[:, -3:].sum(0)

    def record(self, s, dt):
        t = self.t
        p = self.last
        v = (s.v + p.v) * 0.5
        cv = self.C @ v

        def eliminated(x):
            return self.m @ x[t.nn * 6 :].reshape(t.ng, -1, 3)[:, -1] / 6

        ground, anchor = (np.array(self.reactions(s)) + self.reactions(p)) * 0.5
        if s.anchor_change is not None:
            anchor += s.anchor_change
        anchor += eliminated(s.acc)
        drag = -self.T.T @ cv
        mv = t.M @ s.v
        momentum = self.T.T @ mv + eliminated(s.v)
        guy = 0.5 * s.v @ (self.guy_mass @ s.v)
        energy = [0.5 * s.v @ mv - guy, guy, *s.parts, s.y[-6] - s.parts[0] - s.parts[2]]
        self.last = s
        return {
            "structure_J": energy,
            "damping": dt * (v @ cv),
            "friction": s.y[-4] if dt else 0.0,
            "discrete": s.applied @ (s.q - p.q)[:6],
            "ground": ground,
            "anchor": anchor,
            "drag": drag,
            "momentum": momentum,
            "gravity": self.weight,
            "acc": s.acc[:3],
            "velocity": s.v[:6],
            "newton_error": s.error,
            "slip": np.max(s.soil[:, 3] - t.history[:, 3]),
        }


def collect(line, states, accounts, files, events, result=None):
    if result:
        h, w, power, _boundary = result.data
        dt = line.dt * (len(w) - 1)
        crossings(events, h, line.c, line.dt, line.start - len(w) + 1)
        mismatch = result.mismatch
    else:
        h = clone(line).advance(0)[0]
        w = np.zeros((1, 2, 10))
        w[0, :, :6] = [s.applied for s in states]
        w[0, :, 6:9] = [np.cross(s.y[-3:] - s.q[:3], s.applied[:3]) for s in states]
        dt = 0.0
        power = np.zeros((1, 2))
        mismatch = np.zeros((2, 6))

    def integral(a):
        return (0.5 * (a[0] + a[-1]) + a[1:-1].sum(axis=0)) * line.dt if dt else np.zeros_like(a[0])

    records = [a.record(s, dt) for a, s in zip(accounts, states)]
    row = {k: np.asarray([r[k] for r in records]) for k in records[0]}
    ring = line.ring
    ring_K = 0.5 * line.c["ring_kg"] * (line.v[ring] @ line.v[ring])
    ring_G = line.c["ring_kg"] * line.rig.g * line.q[ring, 2]
    rubber = sum(h[k + "_J"][-1] for k in ("end_A_rubber", "end_B_rubber"))
    web = sum(h[k + "_J"][-1] for k in line.names) - rubber
    E = [
        h["walker_K_J"][-1],
        h["walker_G_J"][-1],
        h["line_K_J"][-1] - ring_K,
        h["line_G_J"][-1] - ring_G,
        ring_K,
        ring_G,
        web,
        rubber,
        h["web_branch_J"][-1],
        h["rubber_branch_J"][-1],
        h["leash_J"][-1],
        h["leg_J"][-1],
    ]
    guide = np.array(
        [integral(h["guide_" + k + "_N"]) for k in "EN"] + [-dt * line.mass.sum() * line.rig.g]
    )
    row.update(
        time=line.dt * line.start,
        dt=dt,
        line_J=E,
        line_momentum=[h["P_" + axis + "_Ns"][-1] for axis in "ENU"],
        guide=guide,
        load=w[-1, :, :3],
        moment=w[-1, :, 6:9],
        mean=np.array([s.applied for s in states])[:, :3],
        peak=[h["A_N"].max(), h["B_N"].max()],
        leash=h["leash_N"][-1],
        peak_leash=h["leash_N"].max(),
        z=[h["com_z_m"][-1], h["ring_z_m"][-1]],
        speed=[h["com_v_m_s"][-1], h["ring_v_m_s"][-1]],
        peak_ring=abs(h["ring_v_m_s"]).max(),
        power=w[-1, :, 9],
        support=power[-1],
        power_error=abs(power + w[:, :, 9]).max(0),
        to_line=integral(power),
        to_plate=integral(w[:, :, 9]),
        received=integral(np.maximum(0, w[:, :, 9])),
        returned=integral(np.maximum(0, -w[:, :, 9])),
        mismatch=mismatch,
        speed_error=result.speed_error if result else 0,
        iterations=result.iterations if result else 0,
        impulse=integral(w[:, :, :3]),
        muscle=integral(h["muscle_W"]),
        rubber=integral(h["rubber_W"]),
        web=integral(h["web_W"]),
    )
    for file, data in zip(
        files, ([s.q for s in states], [s.y for s in states], line.origin + line.q @ line.basis)
    ):
        file.write(np.asarray(data, dtype=np.float32).tobytes())
    if len(files) == 4:
        files[3].write(np.asarray([s.q for s in states], dtype=np.float64).tobytes())
    # Do not keep views into entire microstep histories.
    return {
        k: v.copy() if isinstance(v, np.ndarray) and v.base is not None else v
        for k, v in row.items()
    }


def balance(rows):
    x = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    dt = x["dt"]
    P = x["momentum"].sum(1) + x["line_momentum"]
    external = (x["ground"] + x["anchor"] + x["drag"]).sum(1)
    external[:, 2] += x["gravity"].sum(1)
    x["momentum_error"] = P - P[0] - np.cumsum(x["guide"] + dt[:, None] * external, axis=0)
    x["impulse_error"] = np.cumsum(x["mean"] * dt[:, None, None] - x["impulse"], axis=0)
    for k in (
        "to_line",
        "to_plate",
        "received",
        "returned",
        "discrete",
        "damping",
        "friction",
        "rubber",
        "web",
        "muscle",
    ):
        x[k] = x[k].cumsum(0)
    line = x["line_J"].sum(1)
    towers = x["structure_J"].sum(2)
    L = line - line[0] + x["rubber"] + x["web"] - x["muscle"]
    S = towers - towers[0] + x["damping"] + x["friction"]
    x["line_error"] = L - x["to_line"].sum(1)
    x["tower_error"] = S - x["discrete"]
    x["projection"] = x["discrete"] - x["to_plate"]
    x["global_error"] = L + S.sum(1)
    return x


def energy_status(error, options):
    if options.get("rigid_replay"):
        return "one-way"
    limit = 2.5 if options["damping"] else 5.0
    return "pass" if error < limit else "FAIL"


def run(name, spec, root=RUNS, seconds=None):
    case = spec["cases"][name]
    c = cases()[case["source"]] | case.get("line", {})
    opt = Options(**(spec["base"] | case.get("solver", {})))
    layout = case.get("layout", "D")
    towers, l = install(c, layout, case.get("hardware", 0.10))
    if case.get("hold"):
        l.control[0] = 1e15
    solver = Solver(towers, l, opt)
    accounts = [Account(b) for b in solver.blocks]
    duration = seconds or case.get("seconds", 6)
    count = integer(duration / (l.dt * solver.n * opt.window))
    dest = root / name
    dest.mkdir(exist_ok=True, parents=True)
    kernel()
    bounce_kernel()
    rows = []
    events = []
    start = perf_counter()
    files = [(dest / k).open("wb") for k in ("q", "output", "position")]
    if spec.get("audit_coordinates"):
        files.append((dest / "q64").open("wb"))
    try:
        rows.append(collect(l, solver.states, accounts, files, events))
        for i in range(count):
            for r in solver.step():
                rows.append(collect(r.line, r.states, accounts, files, events, r))
            if (i + 1) % 1000 == 0:
                print(
                    name,
                    i + 1,
                    count,
                    round(perf_counter() - start, 1),
                    solver.rejected,
                    flush=True,
                )
    finally:
        for f in files:
            f.close()
    wall = perf_counter() - start
    perf = {
        "seconds": duration,
        "wall": wall,
        "rate": duration / wall,
        "line": solver.line_time,
        "structure": solver.structure_time,
        "other": wall - solver.line_time - solver.structure_time,
        "rss_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
        "solves": solver.solves,
        "newton": solver.newton / solver.solves,
        "max_newton": solver.max_newton,
        "rejects": solver.rejected,
    }
    x = balance(rows)
    perf.update(iterations=x["iterations"][1:].mean(), maximum=x["iterations"].max())
    status = energy_status(abs(x["global_error"]).max(), asdict(opt))
    if status == "FAIL":
        print(name, "REJECTED for physical comparison due to global energy imbalance", flush=True)
    np.savez(dest / "ledger.npz", **x)
    eq = l.unloaded if c["incoming"] else l.standing
    info = {
        "layout": layout,
        "energy_check": status,
        "options": asdict(opt),
        "case": case,
        "settings": l.c,
        "performance": perf,
        "initial_N": eq["axial_N"],
        "sag": eq["sag_m"],
        "residual": eq["nodal_residual_N"],
        "tower_residual": [abs(t.evaluate(t.q0, t.force, t.history)[0]).max() for t in towers],
        "off": solver.line.off[0],
        "events": events,
    }
    write_json(dest / "run.json", info)
    print(
        name,
        perf,
        {
            k: float(abs(x[k]).max())
            for k in ("line_error", "tower_error", "projection", "global_error", "momentum_error")
        },
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("names", nargs="+")
    p.add_argument("--config", type=Path, default=CONFIG)
    p.add_argument("--output", type=Path, default=RUNS)
    p.add_argument("--seconds", type=float)
    a = p.parse_args()
    for name in a.names:
        run(name, json.loads(a.config.read_text()), a.output, a.seconds)
