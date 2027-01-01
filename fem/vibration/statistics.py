"""Matched ratios, sample-size sensitivity and mesh-to-mesh modal assurance."""
import csv

import numpy as np
from scipy.interpolate import interp1d

from .model import CFG, OUT, Modes, build, save
from .response import LOADS, Response, loads


def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def distribution():
    data = {(r['case'],r['load']):r for r in read('response.csv')}
    rows = []
    for rig in ['loaded','empty']:
        for law in CFG['laws']:
            for n in ([60,120] if law=='low' else [60]):
                group = f'{rig}_0.025_{law}' if n==60 else ('grid120' if rig=='loaded' else 'empty120')
                for load in LOADS:
                    for key in ['peak_m_N','integral_m2Hz_N2','local_m_N','backup_m_N',
                                'peaks','loop1_Hz','split_Hz','max_bay','localized','Ax','Ay','Az','Bx','By','Bz']:
                        if load!='patch_y' and key in ('loop1_Hz','split_Hz','max_bay','localized'):
                            continue
                        ref,*x = [float(data[f'{group}_{s}',load][key]) for s in [0,*CFG['seeds']]]
                        if ref<1e-10:
                            continue
                        y = np.array(x)/ref
                        lo,med,hi = np.quantile(y,[.1,.5,.9])
                        rows.append(dict(group=group,load=load,metric=key,regular=ref,
                                         mean6=y[:6].mean(),mean12=y[:12].mean(),mean=y.mean(),
                                         se=y.std(ddof=1)/np.sqrt(len(y)),q10=lo,median=med,q90=hi,
                                         smaller=int((y<1).sum())))
    save('statistics.csv',rows)


def transfer(source,target):
    """Interpolate to common material labels, retaining shared masses once."""
    out = np.zeros((*target.q.shape,len(source.f)))
    m = source.m
    for j in (0,3,4,5,7,8,9):
        labels = np.r_[0.,m.rest[j].cumsum()]
        query = np.r_[0.,target.rest[j].cumsum()].clip(0,labels[-1])
        out[target.nodes[j]] = interp1d(labels,source.phi[m.nodes[j]],axis=0)(query)
    out[-1] = source.phi[-1]
    return out.reshape(target.q.size,-1)


def convergence():
    rows = []
    for seed in [0,11]:
        ref = Modes(build(seed,n=180),limit=5)
        p = ref.V.T@loads(ref.m)[:,0]
        selected = [0,1,2,np.argmax(abs(p)*((ref.f>3)&(ref.f<5)))]
        for n in [40,60,120,180]:
            d = Modes(build(seed,n=n),limit=5) if n!=180 else ref
            v = transfer(d,ref.m)
            M = np.repeat(ref.m.mass,3)
            mac = (ref.V[:,selected].T@(M[:,None]*v))**2/(M@(v*v))
            for i,a in zip(selected,mac):
                j = a.argmax()
                rows.append(dict(seed=seed,n=n,reference=i,index=j,Hz=d.f[j],
                                 target_Hz=ref.f[i],MAC=a[j],backup=d.loops[:,j].sum()))
    save('convergence.csv',rows)


def spectra():
    """Compact complex transfer samples at both supports for independent use."""
    rows = []
    for seed in [0,11]:
        d = Modes(build(seed))
        response = Response(d,CFG['damping'])
        f = np.unique(np.r_[np.arange(1,181)*.1,d.f[:2]])
        for name,H in zip(LOADS,response.evaluate(f)):
            for freq,line in zip(f,H):
                row = dict(seed=seed,load=name,Hz=freq,main_m_N=np.linalg.norm(line[:24])/np.sqrt(8),
                           backup_m_N=np.linalg.norm(line[24:48])/np.sqrt(8))
                for axis,value in zip(('Ax','Ay','Az','Bx','By','Bz'),line[48:]):
                    row[axis+'_real'] = value.real
                    row[axis+'_imag'] = value.imag
                rows.append(row)
    save('spectra.csv',rows)


if __name__=='__main__':
    convergence()
    distribution()
    spectra()
