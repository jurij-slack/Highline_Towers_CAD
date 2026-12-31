"""Point, integrate-and-dump and one-pole virtual load cells."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.signal import lfilter

from .study import CASES, OUT, POWERS, cases, integer, settings

RATES = (40,1280)
PHASES = 64
BOUNCES = ["b025","b050","b100","b150","b200","b300"]


def write_csv(path, rows):
    with open(path,"w") as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def interpolate(x, u):
    i = np.clip(u.astype(int),0,len(x)-2)
    return x[i]+(u-i)*(x[i+1]-x[i])


def integral(x, sums, u):
    i = np.clip(u.astype(int),0,len(x)-2)
    return sums[i]+(u-i)*.5*(x[i]+interpolate(x,u))


def samples(x, dt, bandwidth):
    """Yield phase × period arrays. Each stamp marks the end of a full bin."""
    pole = np.exp(-2*np.pi*bandwidth*dt)
    low = lfilter([1-pole],[1,-pole],x,zi=[pole*x[0]])[0]
    sums = np.empty_like(x)
    sums[0] = 0.
    np.cumsum(.5*(x[1:]+x[:-1]),out=sums[1:])
    for rate in RATES:
        span = 1/(dt*rate)
        count = int(np.floor((len(x)-1)/span+1e-8))
        offsets = np.arange(PHASES)[:,None]/PHASES
        u = (np.arange(1,count+1)+offsets)*span
        mask = u>len(x)-1+1e-6
        u[mask] = len(x)-1
        values = dict(point=interpolate(x,u),
                      mean=(integral(x,sums,u)-integral(x,sums,u-span))/span,
                      low=interpolate(low,u))
        for signal in values.values():
            signal[mask] = np.nan
        yield rate, u[0]*dt, values


def spectrum(x,dt):
    # Consecutive 0.1 ms bins before windowing. Diagnostics below 2 kHz.
    series = x[:-1].reshape(-1,integer(.0001/dt)).mean(axis=1)
    window = np.hanning(len(series))
    f = np.fft.rfftfreq(len(series),.0001)
    amp = 2*abs(np.fft.rfft(window*(series-series.mean())))/window.sum()
    return f,amp


def instruments(name,dest,c,rows,distributions):
    data = np.load(dest/"cells.npy",mmap_mode="r")
    dt = c["step_us"]*1e-6
    exports = {rate:{} for rate in RATES}
    freq = {}
    result = {}
    for j,side in enumerate("AB"):
        x = data[:,j]
        f,a = spectrum(x,dt)
        freq["Hz"],freq[side+"_N"] = f,a
        for lo,hi in [(0,10),(10,2000)]:
            k = np.argmax(a*((f>lo)&(f<=hi)))
            result[f"{side}_above{lo}_Hz"] = f[k]
        box = x[:-1].reshape(-1,integer(.001/dt)).mean(axis=1)
        result[side+"_20ms_N"] = np.convolve(box,np.ones(20)/20,"valid").max()
        for rate,t,values in samples(x,dt,c["bandwidth_Hz"]):
            exports[rate]["time_s"] = t
            for method,y in values.items():
                peaks = np.nanmax(y,axis=1)
                exports[rate][f"{side}_{method}_N"] = y[0]
                rows.append(dict(case=name,side=side,Hz=rate,model=method,full_N=x.max(),
                                 min_N=peaks.min(),p05_N=np.quantile(peaks,.05),
                                 median_N=np.median(peaks),p95_N=np.quantile(peaks,.95),
                                 max_N=peaks.max()))
                distributions[f"{name}_{side}_{method}_{rate}"] = peaks
    np.savez(dest/"spectrum.npz",**freq)
    for rate,cols in exports.items():
        np.savetxt(dest/f"{rate}Hz.csv",np.column_stack(list(cols.values())),
                   delimiter=",",header=",".join(cols),comments="",fmt="%.11g")
    return result


def metrics(name,s,h):
    c,t,e = s["config"],s["takeoff"],s["extrema"]
    g = c["gravity_m_s2"]
    to = t["time_s"]
    events = [a for a in s["events"] if a["time_s"]>=to]
    catches = [a for a in events if a["kind"]=="engage"]
    first = catches[0]
    bottom = next(a for a in events if a["kind"]=="bottom" and a["time_s"]>first["time_s"])
    apex = next((a for a in events if a["kind"]=="apex"),None)
    durations = np.diff([a["time_s"] for a in events if a["kind"] in ("engage","slack")]+[c["seconds"]])[::2]
    def peak(key):
        return e[key]["max"][0]
    def error(key):
        return max(abs(x[0]) for x in e[key].values())
    row = dict(case=name,n=c["elements"],us=c["step_us"],in_m_s=c["incoming"],
               leg_k_N_m=c["leg_k"],stroke_m=c["stroke"],duration_s=c["duration"],
               rubber_K_N=c["rubber_K"],web_K_N=c["web_K"],contacts=s["contacts"],leg_min_m=s["min_gap_m"],foot_N=peak("foot_N"),
               off_s=to,off_v=t["com_v_m_s"],ballistic_m=max(0,t["com_v_m_s"])**2/(2*g),
               rise_m=apex["com_z_m"]-t["com_z_m"] if c["incoming"] else 0.,
               engage_s=first["time_s"],walker_v=first["com_v_m_s"],ring_v=first["ring_v_m_s"],
               engages=len(catches),taut_under_1ms=int(sum(durations<.001)),
               arrest_s=bottom["time_s"],arrest_z_m=bottom["com_z_m"],
               drop_m=t["com_z_m"]-bottom["com_z_m"],leash_N=peak("leash_N"),
               A_N=peak("cell_A_N"),B_N=peak("cell_B_N"),
               A_Ns=s["cell_impulse_Ns"]["A"],B_Ns=s["cell_impulse_Ns"]["B"],
               error_J=error("error_J"),error_Ns=max(error("residual_"+a+"_Ns") for a in "ENU"))
    for stem,suffix in [("outer","_max_N"),("outer","_gauge_N"),("loop","_max_N")]:
        row[stem+suffix] = max(peak(f"{stem}_{a}_"+("main" if stem=="outer" else "backup")+suffix)
                               for a in "AB")
    for suffix in ("_max_N","_gauge_N"):
        row["centre"+suffix] = peak("centre_backup"+suffix)
    for key in POWERS:
        row[key+"_J"] = s["work_J"][key]
    row["elastic_off_J"] = sum(t[k+"_J"] for k in h["paths"])+t["rubber_branch_J"]+t["web_branch_J"]
    row["rubber_off_J"] = t["end_A_rubber_J"]+t["end_B_rubber_J"]+t["rubber_branch_J"]
    for k in ("walker_K_J","line_K_J","walker_G_J","line_G_J","leash_J","leg_J","total_J"):
        row["off_"+k] = t[k]
    return row


def full_csv(dest, dt):
    """Stream without allocating a second copy of the numerical trace."""
    raw = np.load(dest/"cells.npy", mmap_mode="r")
    with open(dest/"full.csv","w") as f:
        f.write("time_s,A_N,B_N\n")
        for i in range(0,len(raw),50000):
            chunk = raw[i:i+50000]
            t = (i+np.arange(len(chunk)))*dt
            np.savetxt(f,np.column_stack([t,chunk]),delimiter=",",fmt="%.15g")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=CASES)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--full-csv",nargs="*",default=[],metavar="CASE")
    args = parser.parse_args()
    rows,scales,dist = [],[],{}
    for name,c in cases(args.config).items():
        dest = args.output/"runs"/name
        s = settings(dest/"summary.json")
        if name in args.full_csv:
            full_csv(dest,c["step_us"]*1e-6)
        if s["config"]!=c:
            raise ValueError(f"Stale {name}")
        with np.load(dest/"history.npz") as h:
            row = metrics(name,s,h)
        rows.append(row | instruments(name,dest,c,scales,dist))
    write_csv(args.output/"summary.csv",rows)
    write_csv(args.output/"linescale.csv",scales)
    np.savez(args.output/"offsets.npz",**dist)


if __name__=="__main__":
    main()
