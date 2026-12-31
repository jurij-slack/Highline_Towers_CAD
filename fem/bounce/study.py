"""Full-rate ledgers and extrema, replay checkpoints and instrument input."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from ..fall.study import balance, crossings, integer, update_extrema, write_json
from .model import HERE, OUT, Run, defaults, kernel, settings

CASES = HERE/"cases.json"
LOCAL = ("outer_A_main", "outer_B_main", "centre_backup", "loop_A_backup", "loop_B_backup")
POWERS = ("muscle", "foot_com", "rubber", "web")


def cases(path=CASES):
    spec = settings(path)
    return {name: defaults() | spec["base"] | c for name,c in spec["cases"].items()}


def ledger(m, h, impulse, work, zero):
    balance(m, h, impulse)
    for name in POWERS:
        p = h[name+"_W"]
        x = np.r_[0., np.cumsum((p[1:]+p[:-1])*(.5*m.dt))]+work[name]
        h[name+"_work_J"] = x
        work[name] = x[-1]
    h["error_J"] = (h["total_J"]-zero-h["muscle_work_J"]
                    +h["web_work_J"]+h["rubber_work_J"])


def simulate(name, c, output=OUT):
    dest = output/"runs"/name
    dest.mkdir(parents=True, exist_ok=True)
    m = Run(c)
    dt = m.dt
    stride = integer(c["sample_us"]/c["step_us"])
    total = integer(c["seconds"]/(dt*stride))*stride
    block = integer(.020/(stride*dt))*stride
    # Initial momentum need not vanish for an incoming bounce.
    impulse = (m.mass @ m.v) @ m.basis
    work = dict.fromkeys(POWERS, 0.)
    ext, events, sampled, checkpoints = {}, [], {}, []
    takeoff = None
    gauges = dict.fromkeys(("A","B"),0.)
    raw = np.lib.format.open_memmap(dest/"cells.npy", mode="w+", dtype="f8", shape=(total+1,2))
    min_gap, contacts = np.inf, 0
    for start in range(0,total,block):
        size = min(block,total-start)
        last = start+size==total
        if name in ("standing","medium","fine"):
            checkpoints.append((m.q.copy(),m.v.copy()))
        h, states, tension = m.advance(size,stride)
        if not start:
            zero = sum(v[0] for k,v in h.items() if k.endswith("_J"))
        ledger(m,h,impulse,work,zero)
        update_extrema(ext, h, dt, start)
        crossings(events,h,c,dt,start)
        on = h["foot_N"]>0
        if on.any():
            min_gap = min(min_gap, (h["com_z_m"]-h["ring_z_m"])[on].min())
        contacts += np.count_nonzero(on[1:] & ~on[:-1]) + int(not start and on[0])
        if takeoff is None and m.off[0]>=0 and start<=round(m.off[0]/dt)<=start+size:
            k = round(m.off[0]/dt)-start
            takeoff = {key:v[k] for key,v in h.items()}
            takeoff["time_s"] = m.off[0]
        for j,side in enumerate("AB"):
            f = h[f"cell_{side}_N"]
            raw[start:start+size+1,j] = f
            gauges[side] += np.trapezoid(f,dx=dt)
        keep = slice(None if last else -1)
        for key,v in h.items():
            sampled.setdefault(key,[]).append(v[::stride][keep].copy())
        sampled.setdefault("states",[]).append(states[keep])
        sampled.setdefault("tension_N",[]).append(tension[keep])
        del h,states,tension
    if takeoff is None or min_gap<=0:
        raise ArithmeticError(f"{name} missing takeoff or contact outside leg range")
    events.sort(key=lambda e:e["time_s"])
    summary = dict(config=c, extrema=ext, takeoff=takeoff, events=events,
                   cell_impulse_Ns=gauges, min_gap_m=min(min_gap,c["com_m"]),
                   contacts=contacts, work_J=work, cut_m=m.standing["cut_m"],
                   rig=m.rig.c, ends_m=m.standing["ends_m"].tolist())
    write_json(dest/"summary.json",summary)
    if checkpoints:
        np.savez(dest/"checkpoints.npz", states=checkpoints, block=block)
    data = {k:np.concatenate(v) for k,v in sampled.items()}
    states = data.pop("states")
    np.savez(dest/"history.npz", **data, time_s=np.arange(len(states))*dt*stride,
             position_m=states[:,0] @ m.basis + m.origin, velocity_m_s=states[:,1] @ m.basis,
             ring_index=m.ring, node_kg=m.mass, paths=m.names, path_nodes=m.nodes,
             element_rest_m=m.laws["f2"])
    print(name, "takeoff",m.off[0],takeoff["com_v_m_s"],"residual",
          ext["error_J"],"peak A",ext["cell_A_N"]["max"],flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=CASES)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("names", nargs="*")
    args = parser.parse_args()
    spec = cases(args.config)
    kernel()
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(lambda name:simulate(name,spec[name],args.output),args.names or spec))


if __name__=="__main__":
    main()
