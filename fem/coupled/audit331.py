"""Re-evaluate accepted increments only. No rounded movie coordinates in new balances."""
import argparse
import json
from copy import copy
from pathlib import Path

import numpy as np

from ..beam import rotate
from ..dynamics.results import norm, stresses
from .results import geometry, read
from .study import energy_status
from .verify import table

OUT = Path(__file__).resolve().parents[1] / "results33a1"
RUNS = OUT / "runs"
SPEC = json.loads(Path(__file__).with_name("cases331.json").read_text())
NAMES = ["archive"] + list(SPEC["cases"])


def isolate(t, frame=False, normal=False, walls=False):
    """Reuse the actual contact return map or frame law in isolation."""
    m = copy(t)
    m.inputs = list(t.inputs)
    size, cfg, node = m.inputs[:3] = [a.copy() for a in t.inputs[:3]]
    size[2] = 0  # no guy rows
    if frame:
        size[4:6] = 0
    else:
        size[1] = 0
        node[:, 9] = 0
        if walls:
            size[4] = 0
        if normal:
            cfg[3] = 0
            size[5] = 0
    m.nd = m.nn * 6
    m.zero = np.zeros(m.nd)
    m.outsize = size[1]*9 + size[4] + 13
    return m


def defects(t, q, frame=False, normal=False, walls=False):
    m = isolate(t, frame, normal, walls)
    last = None
    h = t.history
    zero = np.zeros(3)
    result = np.zeros(len(q))
    for k, x in enumerate(q[:, :m.nd]):
        r, h, y = m.evaluate(x, zero, h)
        U = y[-6] + y[-5]
        if last is not None:
            result[k] = U - prev + y[-4] - .5*(r+last)@(x-q[k-1, :m.nd])
        last, prev = r, U
    return result


def signed(d):
    return dict(net_J=d.sum(), gain_J=d[d>0].sum(), loss_J=d[d<0].sum())


def guy_audit(t, q, gradient, meta, tables):
    data = np.empty((len(q)-1, t.ng, t.ns, 5))
    for k in range(len(data)):
        change, _, data[k] = t.guy_step(q[k], q[k+1], True)
        # Compare actual generalized work correction against the sum of
        # individual interval work replacements, including eccentric gravity.
        delta = (data[k, :, :, 0]-data[k, :, :, 1]).sum()
        assert abs(.5*change@(q[k+1]-q[k])-delta) < 1e-9
    old, dg, axial, switch, tension = data.transpose(3, 0, 1, 2)
    assert abs(dg).max() < 1e-9 and tension.min() >= 0
    err = dg if gradient else old
    for i, name in enumerate(t.names):
        for j in range(t.ns):
            d = err[:, i, j]
            w = switch[:, i, j]
            tables["intervals"].append(dict(
                **meta, guy=name, segment=j+1, **signed(d), loading=np.count_nonzero(w>0),
                unloading=np.count_nonzero(w<0), on_J=d[w>0].sum(), off_J=d[w<0].sum(),
                peak_J=abs(d).max()
            ))
        w = switch[:, i]
        d = err[:, i]
        a = axial[:, i]
        tables["work"].append(dict(
            **meta, guy=name, **signed(d), on_J=d[w>0].sum(), off_J=d[w<0].sum(),
            switches=np.count_nonzero(w), trap_on_J=a[w>0].sum(), trap_off_J=a[w<0].sum(),
            trap_smooth_J=a[w==0].sum(), trap_geometry_J=(old[:, i]-a).sum(),
            max_algorithmic_N=tension[:, i].max()
        ))
    return np.vstack([np.zeros(t.ng), err.sum(2)])


def response(t, j, x, q, meta, tables):
    m, g, p, _ = t.unpack(x["output"][:, j])
    vm, amp, *_ = stresses(t, m)
    head = (t.u[0]+q[:, :3])@t.axes.T*1000
    k = t.foot*6
    base = t.u[t.foot]+q[:, k:k+3]
    R = rotate(q[:, k+3:k+6])@t.R[t.foot]
    lift = np.maximum(0, base[:, 2]+t.thickness*(1-R[:, 2, 2])
                      + t.width/2*abs((R@t.Q)[:, 2, :2]).sum(1))
    tables["response"].append(dict(
        **meta, VM_MPa=vm.max(), amplitude_MPa=amp.max(), inward_mm=abs(head[:, 0]).max(),
        transverse_mm=abs(head[:, 1]).max(), travel_mm=norm(head-head[0]).max(),
        acc_m_s2=norm(x["acc"][:, j]).max(), lift_mm=lift.max()*1000,
        slip_mm=x["slip"][:, j].max()*1000, drift_mm=1000*norm(base[:, :2]).max(),
        min_contact_fraction=(p>0).mean(1).min(), peak_kPa=p.max()/1000,
        net_plate_J=x["to_plate"][-1, j], peak_pull_N=x["peak"][:, j].max()
    ))
    for i, guy in enumerate(t.names):
        f = g[:, i, :t.ns]
        tables["guys"].append(dict(
            **meta, guy=guy, min_N=f[:, 0].min(), max_N=f[:, 0].max(), any_max_N=f.max(),
            slack_s=x["dt"]@(f[:, 0]==0), any_slack_s=x["dt"]@(f==0).any(1)
        ))
    area, I, J, r = t.props
    peak = np.zeros(len(q))
    for end in (1, 5):
        sig = abs(m[:, :, 0])/area + m[:, :, end+3]*(r/I)
        tau = m[:, :, end+2]*(r/J)
        peak = np.maximum(peak, np.sqrt(np.max(sig**2+3*tau**2, axis=1))/1e6)
    return dict(head=head, vm=peak, force=g[:, :, 0], lift=lift)


def check(name):
    archive = name == "archive"
    if archive:
        ts, _, info, x = read("undamped")
    else:
        ts, _, info, x = read(name, RUNS)
    opt = info["options"]
    gradient = opt.get("guy_rule", "trapezoid") == "gradient"
    verdict = energy_status(abs(x["global_error"]).max(), opt)
    meta = dict(case=name, screen=verdict)
    tables = {k: [] for k in ("balance", "work", "intervals", "sources", "response",
                              "guys", "cost", "motion")}
    t = x["time"]
    dt = x["dt"]
    np.testing.assert_allclose(np.diff(t), dt[1:], atol=2e-15)
    assert t[-1] == 6 and abs(x["newton_error"]).max() < opt["newton"]
    assert abs(x["mismatch"]).max() < opt["force"]
    assert abs(x["speed_error"]).max() < opt["velocity"]
    # Rebuild from mechanical fields, independently of stored residuals.
    energy = x["line_J"].sum(1)+x["structure_J"].sum((1, 2))
    losses = x["friction"].sum(1)+x["damping"].sum(1)+x["web"]+x["rubber"]
    global_error = energy-energy[0]+losses-x["muscle"]
    np.testing.assert_allclose(global_error, x["global_error"], atol=1e-9)
    interface = abs(x["to_plate"]+x["to_line"]).max()
    assert interface < 1e-8 and abs(x["power_error"]).max() < 1e-8
    for key in ("impulse_error", "momentum_error"):
        assert abs(x[key]).max() < .001
    if archive:
        np.testing.assert_allclose(abs(global_error).max(), 220.35, atol=.005)
    else:
        assert opt["structural_work_J"] == .05
        q64 = np.memmap(RUNS/name/"q64", float, "r").reshape(x["q"].shape)
    tables["balance"].append(dict(
        **meta, rule="gradient" if gradient else "trapezoid", n=info["settings"]["elements"],
        tick_us=info["settings"]["step_us"], H_us=opt["step_us"], min_us=dt[1:].min()*1e6,
        max_J=abs(global_error).max(), final_J=global_error[-1],
        line_J=abs(x["line_error"]).max(), tower_J=abs(x["tower_error"]).max(),
        projection_J=abs(x["projection"]).max(), interface_J=interface,
        impulse_Ns=abs(x["impulse_error"]).max(), momentum_Ns=abs(x["momentum_error"]).max(),
        damping_J=x["damping"][-1].sum(), friction_J=x["friction"][-1].sum(),
        rubber_J=x["rubber"][-1], web_J=x["web"][-1], active_J=x["muscle"][-1]
    ))
    tables["cost"].append(dict(**meta, steps=len(t)-1, **info["performance"]))
    z = x["z"][:, 0]
    events = [e for e in info["events"] if e["kind"]=="engage"]
    tables["motion"].append(dict(
        **meta, first_s=events[0]["time_s"] if events else "", engagements=len(events),
        leash_N=x["peak_leash"].max(), fall_m=z[0]-z.min(), rise_m=z.max()-z[0],
        max_speed_m_s=abs(x["speed"][:, 0]).max(), off_s=info["off"]
    ))
    dest = RUNS/name
    dest.mkdir(exist_ok=True)
    for j, tower in enumerate(ts):
        q = x["q"][:, j].astype(float) if archive else q64[:, j]
        side = dict(**meta, side=tower.side)
        work = guy_audit(tower, q, gradient, side, tables)
        if archive and j == 0:
            row = next(r for r in tables["work"] if r["guy"] == "Guy_A3")
            np.testing.assert_allclose(row["on_J"]+row["off_J"], 202.22, atol=.005)
        trace = response(tower, j, x, q, side, tables)
        total = np.diff(x["tower_error"][:, j], prepend=0)
        if not archive:
            ground = defects(tower, q)
            normal = defects(tower, q, normal=True)
            frame = defects(tower, q, frame=True)
            remainder = total-ground-frame-work.sum(1)
            assert abs(total-remainder).max() <= opt["structural_work_J"]+1e-6
            assert abs(remainder).max() < 1e-4
            for key, d in (("normal", normal), ("shear_wall", ground-normal),
                           ("frame", frame), ("iteration", remainder)):
                tables["sources"].append(dict(**side, term=key, **signed(d), peak_J=abs(d).max()))
        for key, d in (("guys", work), ("structure", total)):
            tables["sources"].append(dict(**side, term=key, **signed(d), peak_J=abs(d).max()))
        np.savez(dest/(tower.side+".npz"), time=t, global_error=global_error, z=z,
                 names=tower.names, guy_work=work.cumsum(0), **trace)
    (dest/"audit.json").write_text(json.dumps(tables, default=float))
    print(name, verdict, abs(global_error).max(), flush=True)


def wall_check(name, rows):
    """Split the signed underside shear defect from unilateral lateral work."""
    folder = RUNS/name
    n = rows["cost"][0]["steps"] + 1
    packed = np.memmap(folder/"output", np.float32, "r").reshape(n, 2, -1)
    for j, side in enumerate("AB"):
        gap = packed[:, j, -7].min()
        wall = np.zeros(n)
        if gap <= 0:
            info = json.loads((folder/"run.json").read_text())
            c = info["settings"]
            t = geometry(info["layout"], c["elements"], bool(c["incoming"]),
                         info["case"].get("hardware", .1), c["ring_kg"], c["walker_kg"])[j]
            q = np.memmap(folder/"q64", float, "r").reshape(n, 2, -1)
            wall = defects(t, q[:, j], walls=True)
        row = next(r for r in rows["sources"] if r["side"]==side and r["term"]=="shear_wall")
        yield dict(case=name, screen=row["screen"], side=side, gap_mm=1000*gap,
                   shear_J=row["net_J"]-wall.sum(), wall_J=wall.sum(),
                   wall_gain_J=wall[wall>0].sum(), wall_loss_J=wall[wall<0].sum())


def compare(a, b, status):
    clock = .001*np.arange(6001)
    def sample(name):
        with np.load(RUNS/name/"ledger.npz") as x:
            t = x["time"]
            z = np.interp(clock, t, x["z"][:, 0])
            impulse = x["impulse"][:, 0].cumsum(0)
            f = np.diff([np.interp(clock, t, v) for v in impulse.T], axis=1)*1000
        return z, f
    za, fa = sample(a)
    zb, fb = sample(b)
    square = ((fa-fb)**2).sum(0)
    return dict(first=a, second=b, screen_first=status[a], screen_second=status[b],
                com_rms_mm=1000*np.sqrt(np.mean((za-zb)**2)),
                early_A_rms_N=np.sqrt(square[:300].mean()), full_A_rms_N=np.sqrt(square.mean()))


def combine():
    rows = [json.loads((RUNS/name/"audit.json").read_text()) for name in NAMES]
    status = {name: r["balance"][0]["screen"] for name, r in zip(NAMES, rows)}
    pairs = [(n, n[4:]) for n in NAMES if n.startswith("old_")]
    pairs += [("standing", "fine"), ("fine", "fine125"), ("micro500", "micro250"),
              ("micro250", "zero125"), ("B", "B250")]
    table("pairs", [compare(a, b, status) for a, b in pairs], OUT)
    wall_rows = []
    for name, r in zip(NAMES, rows):
        if name != "archive":
            wall_rows.extend(wall_check(name, r))
    table("walls", wall_rows, OUT)
    for key in rows[0]:
        table(key, [item for r in rows for item in r[key]], OUT)
    failed = [r["balance"][0]["case"] for r in rows if r["balance"][0]["screen"]=="FAIL"]
    print("Rejected for physical comparisons", failed)
    if set(failed) != set(SPEC["expected_failures"]):
        raise ArithmeticError("Review failed corrected histories")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*")
    parser.add_argument("--combine", action="store_true")
    args = parser.parse_args()
    for name in args.names or ([] if args.combine else NAMES):
        check(name)
    if args.combine or not args.names:
        combine()
