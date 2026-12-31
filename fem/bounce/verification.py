"""Compare complete time histories on common clocks without event registration."""
import argparse
from pathlib import Path

import numpy as np

from .measure import RATES, write_csv
from .study import OUT, cases, integer, settings


def audit(folder,c):
    s = settings(folder/"summary.json")
    if s["config"] != c:
        raise ValueError(f"Stale configuration in {folder}")
    data = np.load(folder/"cells.npy",mmap_mode="r")
    dt = c["step_us"]*1e-6
    stride = integer(c["sample_us"]/c["step_us"])
    with np.load(folder/"history.npz") as h:
        for i,key in enumerate(("cell_A_N","cell_B_N")):
            np.testing.assert_array_equal(data[::stride,i],h[key])
            np.testing.assert_allclose(s["extrema"][key]["max"][0],data[:,i].max())
            np.testing.assert_allclose(np.trapezoid(data[:,i],dx=dt),s["cell_impulse_Ns"]["AB"[i]])
        for key in ("web","rubber"):
            if (np.diff(h[key+"_work_J"])<0).any() or s["extrema"][key+"_W"]["min"][0]<0:
                raise ArithmeticError(f"Negative dissipation in {folder}")
        for rate in RATES:
            y = np.loadtxt(folder/f"{rate}Hz.csv",skiprows=1,delimiter=",")
            if y.shape != (integer(rate*c["seconds"]),7) or not np.isfinite(y).all():
                raise ValueError(f"Bad measurement export in {folder}")
            np.testing.assert_allclose(y[:,0],np.arange(1,len(y)+1)/rate)


def means(folder,side):
    data = np.load(folder/"cells.npy",mmap_mode="r")
    dt = settings(folder/"summary.json")["config"]["step_us"]*1e-6
    return data[:-1,"AB".index(side)].reshape(-1,integer(.020/dt)).mean(1)


def check(dest):
    for name,c in cases().items():
        audit(dest/"runs"/name,c)
    rows = []
    for ref, trials in [("standing", ["coarse","medium","half","fine"]),
                        ("b150fine",["b150","b150space","b150time"]),
                        ("b300fine",["b300"])]:
        with np.load(dest/"runs"/ref/"history.npz") as reference:
            for name in trials:
                folder = dest/"runs"/name
                s = settings(folder/"summary.json")
                e = s["extrema"]
                with np.load(folder/"history.npz") as h:
                    np.testing.assert_allclose(h["time_s"],reference["time_s"])
                    row = dict(case=name,reference=ref)
                    for key in ("com_z_m","com_v_m_s","ring_z_m","ring_v_m_s"):
                        delta = h[key]-reference[key]
                        row[key+"_rmse"] = np.sqrt(np.mean(delta**2))
                        row[key+"_max_abs"] = abs(delta).max()
                    for side in "AB":
                        # Compare non-overlapping 20 ms means formed at native resolution.
                        diff = means(folder,side)-means(dest/"runs"/ref,side)
                        row[side+"_20ms_rmse_N"] = np.sqrt(np.mean(diff**2))
                    row["error_J"] = max(abs(x[0]) for x in e["error_J"].values())
                    rows.append(row)
    write_csv(dest/"verification.csv",rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=OUT)
    check(parser.parse_args().output)
