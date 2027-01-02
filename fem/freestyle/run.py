"""Isolated branches. AB runs the fixed line and one-way receiver together."""

import argparse
import multiprocessing as mp
import pickle
import resource
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import numpy as np

from ..coupled.audit331 import isolate
from ..coupled.line import clone, kernel
from ..coupled.solver import Options, Solver
from ..coupled.study import Account, collect
from ..fall.study import write_json
from .model import prepare

OUT = Path(__file__).parents[1] / "results34"
RUNS = OUT / "runs"
# parent, end, stroke, release, choose first rebound
CASES = {
    "empty": (None, 0.25, 0, 100, 0),
    "hold": (None, 0.25, 0, 100, 0),
    "stand": (None, 5.0, 0, 0, 0),
    "moderate": (None, 14.0, 0.20, 100, 0),
    "train": (None, 9.8, 0.35, 100, 0),
    "strong": ("train", 14.0, 0.35, 100, 0),
    "ascent": ("train", 15.0, 0.35, 9.8, 0),
    "coast": ("train", 10.5, 0.35, 100, 0),
    "turn": ("coast", 12.0, 0, 10.82, 0),
    "hang": ("turn", 17.0, 0, 10.82, 0),
    "seat": ("turn", 17.0, 0, 10.82, 1),
    "side": (None, 14.0, 0.35, 100, 0),
}
CHECK = {a for a, *_ in CASES.values() if a}
SUM = [
    "muscle",
    "rubber",
    "web",
    "friction",
    "damping",
    "discrete",
    "to_line",
    "to_plate",
    "received",
    "returned",
    "guide",
    "impulse",
    "pull",
    "release",
    "grip",
    "cushion",
    "lateral",
    "air",
    "slide",
    "pair",
    "shear",
]


def soil_blocks(t):
    full = isolate(t)
    full.inputs[0][5] = 0
    return full, isolate(t, normal=True)


def soil_state(blocks, s):
    # Re-evaluation at committed displacement and references gives physical
    # endpoint forces. The difference removes normal springs and wall terms.
    a, b = [t.evaluate(s.q[: t.nd], np.zeros(3), s.soil) for t in blocks]
    return a[0] - b[0], a[2][-6] - b[2][-6]


class Monitor:
    def __init__(self, solver):
        self.rigid = solver.opt.rigid_replay
        self.accounts = [Account(b) for b in solver.blocks]
        self.blocks = [soil_blocks(b.t) for b in solver.blocks]
        self.soil = [soil_state(b, s) for b, s in zip(self.blocks, solver.states)]
        self.previous = solver.states
        self.sums = {}
        self.worst = {}
        self.initial = None
        self.slack = 0.0
        self.count = 0
        self.old = None

    def record(self, line, states, result=None):
        d = collect(line, states, self.accounts, (), [], result)
        h = result.data[0] if result else clone(line).advance(0)[0]
        dt = d["dt"]

        def work(k):
            a = h[k + "_W"]
            return line.dt * (a[1:-1].sum() + 0.5 * (a[0] + a[-1])) if dt else 0.0

        for k in ("pull", "release", "grip", "cushion", "lateral"):
            d[k] = work(k) if not line.empty else 0.0
        d["air"] = line.air if result else np.zeros(2)
        d["slide"] = h["slip_loss"].sum()
        d["pair"] = h["main_work"].sum() + h["backup_work"].sum()
        d["line_J"] = np.r_[
            d["line_J"], h["tape_J"][-1], 0 if line.empty else h["seat_J"][-1]
        ]
        d["guide"][2] += d["air"][0]
        external = (d["ground"] + d["anchor"] + d["drag"]).sum(0)
        external[2] += d["gravity"].sum()
        d["guide"] += dt * external
        new = [soil_state(b, s) for b, s in zip(self.blocks, states)]
        shear = []
        for (f, u), (g, v), p, s in zip(self.soil, new, self.previous, states):
            shear.append(v - u - 0.5 * (f + g) @ (s.q - p.q)[: len(f)])
        d["shear"] = np.array(shear) + d["friction"]
        self.soil, self.previous = new, states
        for k in SUM:
            d[k] = self.sums[k] = self.sums.get(k, 0.0) + d[k]
        L = d["line_J"].sum()
        S = d["structure_J"].sum(1)
        P = d["momentum"].sum(0) + d["line_momentum"]
        if self.initial is None:
            self.initial = L, S, P, d["line_J"][-2]
        l, s, p, tape = self.initial
        L += (
            d["air"][1]
            + d["slide"]
            + sum(
                d[k] for k in ("rubber", "web", "release", "grip", "cushion", "lateral")
            )
            - d["muscle"]
            - d["pull"]
            - l
        )
        S = S - s + d["damping"] + d["friction"]
        # The one-way receiver has an independent external work supply.
        rigid = self.rigid
        d["error"] = L + S.sum() - (d["to_plate"].sum() if rigid else 0.0)
        d["line_error"] = L - d["to_line"].sum()
        d["tower_error"] = S - d["discrete"]
        d["momentum_error"] = P - p - d["guide"]
        d["projection"] = d["discrete"] - d["to_plate"]
        d["tape_error"] = d["pair"] + d["slide"] + d["line_J"][-2] - tape
        d["cancel"] = d["to_line"] + d["to_plate"]
        d["head"] = np.array([s.q[:6] for s in states])
        d["exit"] = np.array([s.y[-3:] for s in states])
        d["walker"] = line.q[-1].copy()
        d["bungee"] = (
            np.array([h["end_" + a + "_rubber_m"][-1] for a in "AB"])
            - line.rig.bungee.rest_m
        )
        d["grip_load"] = (
            [h[k][-1] for k in ("hand_N", "seat_N")] if not line.empty else [0.0, 0.0]
        )
        guys, soil, feet, vm = [], [], [], []
        for account, state in zip(self.accounts, states):
            t = account.t
            m, g, pressure, base = t.unpack(state.y)
            guys.append(np.stack([g[:, 0], g[:, : t.ns].min(1)]))
            soil.append([*base[:3], pressure.max(), (pressure > 0).mean()])
            feet.append(state.q[6 * t.foot : 6 * t.foot + 6])
            A, I, J, r = t.props
            vm.append(
                np.sqrt(
                    (
                        (
                            abs(m[:, 0, None]) / A[:, None]
                            + m[:, [4, 8]] * (r / I)[:, None]
                        )
                        ** 2
                        + 3 * (m[:, [3, 7]] * (r / J)[:, None]) ** 2
                    ).max(1)
                )
                / 1e6
            )
        d["guys"], d["soil"], d["foot"] = map(np.array, (guys, soil, feet))
        slack = d["guys"] <= 1.0e-6
        if self.old is None:
            self.old = slack
            self.count = np.zeros_like(slack, int)
            self.lo = d["guys"]
            self.bearing = d["soil"][:, -1]
            self.max_vm = np.zeros_like(vm)
            self.when = np.zeros_like(vm)
        self.lo = np.minimum(self.lo, d["guys"])
        self.bearing = np.minimum(self.bearing, d["soil"][:, -1])
        self.slack += slack * dt
        self.count += self.old & ~slack
        self.old = slack
        self.when = np.where(vm > self.max_vm, d["time"], self.when)
        self.max_vm = np.maximum(vm, self.max_vm)
        d["stress"] = np.max(vm, axis=1)
        for k in (
            "error",
            "line_error",
            "momentum_error",
            "tower_error",
            "projection",
            "shear",
            "cancel",
            "tape_error",
            "peak_leash",
            "peak",
            "stress",
            "guys",
            "acc",
            "mismatch",
            "speed_error",
            "slip",
        ):
            self.worst[k] = np.maximum(self.worst.get(k, 0.0), np.abs(d[k]))
        return {
            k: d[k]
            for k in [
                "time",
                "z",
                "speed",
                "load",
                "moment",
                "head",
                "exit",
                "velocity",
                "acc",
                "leash",
                "walker",
                "bungee",
                "grip_load",
                "guys",
                "soil",
                "foot",
                "stress",
                "slip",
                "error",
                "line_error",
                "tower_error",
                "projection",
                "structure_J",
                "line_J",
            ]
            + SUM
            if k not in ("guide", "impulse")
        }


def task(name, method, *, model=None, options=None, source=None, end=None):
    parent, seconds, stroke, release, mount = CASES[source or name]
    dest = RUNS / (method + name)
    dest.mkdir(parents=True, exist_ok=True)
    opt = Options(
        **({"step_us": 250, "rigid_replay": method == "AB"} | (options or {}))
    )
    begin = perf_counter()
    if parent:
        with (RUNS / (method + parent) / "checkpoint").open("rb") as f:
            solver, monitor = pickle.load(f)
        if name in ("turn125", "turnMicro", "turnBase"):
            # Change one clock at the quiescent end of the last command.
            # History variables and mounting clocks are in physical units.
            if solver.opt != replace(opt, step_us=250):
                raise ValueError("Only timestep refinement at this checkpoint")
            if name == "turnMicro":
                solver.line.dt *= 0.5
                solver.line.c["step_us"] *= 0.5
                solver.line.start *= 2
            solver.opt = opt
            solver.n = round(opt.step_us / solver.line.c["step_us"])
            for b in solver.blocks:
                b.opt = opt
        elif solver.opt != opt:
            raise ValueError("Checkpoint options mismatch")
    else:
        towers, line = prepare(empty=name == "empty", **(model or {}))
        if name == "side":
            line.v[-1, 1] = 0.15
        solver = Solver(towers, line, opt)
        monitor = Monitor(solver)
        with (dest / "start").open("wb") as f:
            pickle.dump((towers, line), f)
    line = solver.line
    if not line.empty:
        line.command = [3.5, 0.55, 2600.0, 0.01, release, 0.1, stroke]
        line.mount.state[0] = mount
    records, frames, loads = [], [], []
    if not parent:
        records.append(monitor.record(line, solver.states))

    def frame():
        frames.append(
            (
                solver.line.start * solver.line.dt,
                np.array([s.q for s in solver.states], dtype="f4"),
                solver.line.q.astype("f4"),
            )
        )

    if not parent:
        frame()
    wall = perf_counter()
    step = round(opt.step_us * opt.window)
    start = round(line.start * line.dt * 1e6)
    stop = round((end or seconds) * 1e6)
    assert (stop - start) % step == 0 and 2000 % step == 0
    for tick in range(start + step, stop + 1, step):
        if tick - step == 10500000 and stroke:
            solver.line.command[-1] = 0.0
        for result in solver.step():
            d = monitor.record(result.line, result.states, result)
            loads.append(
                np.r_[
                    d["time"], np.array([s.applied[:3] for s in result.states]).ravel()
                ]
            )
        if not tick % 2000:
            records.append(d)
        if not tick % 10000:
            frame()
        if not tick % 1000000:
            print(
                dest.name,
                tick // 1000000,
                round(perf_counter() - wall, 2),
                monitor.worst["error"],
                monitor.worst["momentum_error"],
                flush=True,
            )
    elapsed = perf_counter() - wall
    if name in CHECK:
        with (dest / "checkpoint").open("wb") as f:
            pickle.dump((solver, monitor), f)
    t, q, x = zip(*frames)
    np.savez_compressed(
        dest / "data",
        **{
            k: np.asarray([d[k] for d in records], dtype="f4" if k != "time" else float)
            for k in records[0]
        },
        frames=t,
        q=q,
        x=x,
        forces=loads,
        vm=monitor.max_vm,
        when=monitor.when,
        slack=monitor.slack,
        counts=monitor.count,
        low=monitor.lo,
        bearing=monitor.bearing,
    )
    w = monitor.worst
    passed = (
        max(w["error"], w["line_error"], *w["tower_error"]) < 2.5
        and max(w["momentum_error"]) < 0.001
        and (monitor.rigid or max(w["cancel"]) < 1e-8)
    )
    write_json(
        dest / "audit.json",
        {
            "passed": bool(passed),
            "peak": {k: v.tolist() for k, v in w.items()},
            "seconds": elapsed,
            "wall": perf_counter() - begin,
            "rss": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "cut": line.cut,
            "retries": solver.rejected,
            "line_time": solver.line_time,
            "tower_time": solver.structure_time,
            "mount": {} if line.empty else solver.line.mount.info(),
        },
    )
    print("done", dest.name, passed, elapsed, flush=True)


def run(label):
    method = "AB" if label.startswith("AB") else "C"
    name = label[len(method) :]
    task(name, method, **EXTRA.get(name, {}))


EXTRA = {
    key: dict(source="stand", end=2.5, **kwargs)
    for key, kwargs in {
        "base": {},
        "half": {"options": {"step_us": 125}},
        "micro": {"model": {"us": 2.5}},
        "mesh": {"model": {"n": 48}},
        "frame": {"model": {"variant": "fine"}},
        "wave": {"options": {"window": 2}},
        "tight": {
            "options": {
                "force": 0.0005,
                "velocity": 5e-7,
                "work": 5e-7,
                "newton": 0.00025,
            }
        },
        "pre": {"model": {"variant": "u1000_m1000"}},
        "soft": {"model": {"changes": {"guy": {"EA_N": 200000}}}},
        "stiff": {"model": {"changes": {"guy": {"EA_N": 800000}}}},
        "poly": {"model": {"changes": {"guy": {"webbing_id": 65}}}},
        "upper": {"model": {"variant": "B"}},
        "soil": {
            "model": {
                "changes": {
                    "foundation": {"normal_N_m3": 75000000, "tangent_N_m3": 25000000}
                }
            }
        },
        "mu": {"model": {"changes": {"foundation": {"mu": 0.2}}}},
        "damp": {"options": {"damping": 0.02}},
        "rubber": {"model": {"rubber": 2200.0}},
        "noair": {"model": {"drag": 0.0}},
        "drag75": {"model": {"drag": 0.75}},
        "upper125": {"model": {"variant": "B"}, "options": {"step_us": 125}},
        "noair125": {"model": {"drag": 0.0}, "options": {"step_us": 125}},
    }.items()
}


for key in ("turn125", "turnMicro", "turnBase"):
    EXTRA[key] = {
        "source": "turn",
        "end": 13.0,
        "options": {"step_us": 125 if key == "turn125" else 250},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("cases", nargs="+")
    parser.add_argument("-j", type=int, default=3)
    args = parser.parse_args()
    from ..bounce.model import kernel as line_kernel
    from ..dynamics.model import kernel as structural

    structural(), line_kernel(), kernel()
    with mp.get_context("fork").Pool(args.j) as pool:
        if args.cases == ["all"]:
            for group in (
                ("train", "stand", "hold", "empty", "moderate", "side"),
                ("coast", "ascent", "strong"),
                ("turn",),
                ("hang", "seat"),
            ):
                pool.map(run, [m + k for k in group for m in ("C", "AB")], chunksize=1)
            pool.map(run, ["C" + k for k in EXTRA], chunksize=1)
        else:
            list(pool.imap_unordered(run, args.cases))
