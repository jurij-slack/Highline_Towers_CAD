"""Full-step windows at the true interval maxima of the archived standing case."""
import argparse
from pathlib import Path

import numpy as np

from .measure import write_csv
from .study import LOCAL, OUT, Run, settings


def speeds(m):
    rows = []
    for key,section in m.standing["sections"].items():
        rest = next(iter(section["paths"].values()))["rest_m"]
        rho = section["mass_kg"]/rest
        tension = section["tension_N"][0]
        stretch = section["length_m"]/rest
        tangent = 0.
        for path,data in section["paths"].items():
            law = m.curves[m.names.index(key+"_"+path)]
            tangent += law.evaluate(data["strain"][0])[1]*rest/data["rest_m"]
        ct = np.sqrt(tension/stretch/rho)
        cl = np.sqrt(tangent/rho)
        rows.append(dict(section=key,kg_m=rho,T_N=tension,tangent_N=tangent,
                         transverse_m_s=ct,longitudinal_m_s=cl,
                         transverse_Ns_m=rho*ct,longitudinal_Ns_m=rho*cl,
                         transverse_ms=1000*rest/ct,longitudinal_ms=1000*rest/cl))
    return rows


def replay(m, checkpoints, start, steps, stride=1):
    block = int(checkpoints["block"])
    k = start//block
    m.q[:],m.v[:] = checkpoints["states"][k]
    m.start = k*block
    if start>m.start:
        m.advance(start-m.start)
    return m.advance(steps,stride)


def fields(m, j, states, tension):
    ids,rest = m.nodes[j],m.laws[j]["f2"]
    q,v = states[:,0][:,ids],states[:,1][:,ids]
    d = np.diff(q,axis=1)
    length = np.linalg.norm(d,axis=2)
    strain = length/rest-1
    rate = (np.diff(v,axis=1)*d).sum(axis=2)/length/rest
    law = m.laws[j]
    table = m.table[law["f0"]:law["f1"]+1]
    x,a,b,c,f,U = table[np.searchsorted(table[:,0],np.maximum(0,strain),"right")-1].transpose(2,0,1)
    y = np.maximum(0,strain)-x
    energy = U+y*(f+y*(c/2+y*(b/3+y*a/4)))
    velocity = .5*(v[:,1:]+v[:,:-1])
    return dict(tension_N=tension[:,j],strain=strain,rate_s=rate,
                energy_J_m=energy,vertical_m_s=velocity[:,:,2],
                axial_m_s=(velocity*d).sum(axis=2)/length)


def extent(x,k,limit):
    lo = hi = k
    while lo and x[lo-1]>=limit:
        lo -= 1
    while hi+1<len(x) and x[hi+1]>=limit:
        hi += 1
    return lo,hi


def pulse(m, dest, s, cp, path):
    peak,time = s["extrema"][path+"_max_N"]["max"]
    j = m.names.index(path)
    k = round(.003/m.dt)
    h,states,tension = replay(m,cp,round(time/m.dt)-k,2*k)
    rest = m.laws[j]["f2"]
    i = int(tension[k,j].argmax())
    section = fields(m,j,states,tension)
    x = tension[:,j,i]
    np.testing.assert_allclose(x[k],peak,rtol=1e-10)
    threshold = m.curves[j].y[-1]
    lo,hi = extent(x,k,threshold)
    a,b = extent(tension[k,j],i,threshold)
    if lo==0 or hi==2*k:
        raise ArithmeticError("Extend pulse window")
    slack = np.where(x[:k]==0)[0]
    energy = section["energy_J_m"][k]*rest
    # Retain simultaneous fields on neighbouring paths for travel-time checks.
    fields_all = {}
    for key in (*LOCAL,"centre_main"):
        data = fields(m,m.names.index(key),states,tension)
        fields_all.update({key+"_"+unit:v for unit,v in data.items()})
    np.savez(dest/(path+".npz"),relative_us=(np.arange(2*k+1)-k)*m.dt*1e6,
             peak_s=time,element=i,leash_N=h["leash_N"],**fields_all)
    return dict(n=m.n,path=path,peak_s=time,peak_N=peak,element=i,station_m=(i+.5)*rest,
                strain=section["strain"][k,i],width_m=(b-a+1)*rest,
                duration_us=(hi-lo+1)*m.dt*1e6,
                impulse_Ns=x[lo:hi+1].sum()*m.dt,
                excess_Ns=(x[lo:hi+1]-threshold).sum()*m.dt,
                patch_J=energy[a:b+1].sum(),path_J=energy.sum(),leash_N=h["leash_N"][k],
                slack_before_us=(k-slack[-1])*m.dt*1e6 if len(slack) else "",
                rising_rate_s=section["rate_s"][lo,i])


def run(output):
    pulses = []
    for name in ("medium","fine"):
        dest = output/"runs"/name
        s = settings(dest/"summary.json")
        m = Run(s["config"])
        with np.load(dest/"checkpoints.npz") as cp:
            pulses.extend(pulse(m,dest,s,cp,path) for path in LOCAL[:3])
    dest = output/"runs/standing"
    s = settings(dest/"summary.json")
    m = Run(s["config"])
    write_csv(output/"waves.csv", speeds(m))
    with np.load(dest/"checkpoints.npz") as cp:
        pulses.extend(pulse(m,dest,s,cp,path) for path in LOCAL)
        write_csv(output/"pulses.csv",sorted(pulses,key=lambda r:r["n"]))
        _,st,t = replay(m,cp,0,round(.13/m.dt),round(25e-6/m.dt))
        np.savez(dest/"release.npz",time_ms=np.arange(len(t))*.025,
                 **{path+"_"+key:v for path in LOCAL
                    for key,v in fields(m,m.names.index(path),st,t).items()})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=OUT)
    run(parser.parse_args().output)
