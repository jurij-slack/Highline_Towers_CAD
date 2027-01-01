"""Re-audit every nonlinear ledger. Keep paired vector histories and modal diagnostics."""
import numpy as np
from scipy.signal import periodogram

from ..tapes.compare import audit, rms, pumping
from ..validation.records import records
from .model import RUNS, Modes, build, save
from .run import cases

COMP = ('Ax','Ay','Az','Bx','By','Bz')


def anchors(case,cell,hist,bands):
    f = cell[:,[3,2,4,5,6,7]]
    if case in ('ascent_0','ascent_11','upper_0','long_0','sweep_0'):
        for i,row in enumerate(f[:len(f)//10*10].reshape(-1,10,6).mean(1)):
            hist.append(dict(case=case,s=.005+i*.01,**dict(zip(COMP,row))))
    hz,p = periodogram(f,1000,axis=0,window='hann')
    for lo,hi in [(0.05,.5),(.5,3),(3,6),(6,18),(18,80),(80,200)]:
        use = (hz>=lo)&(hz<hi)
        row = dict(case=case,lo=lo,hi=hi)
        for j,key in enumerate(COMP):
            row[key+'_N'] = np.sqrt(p[use,j].sum()*hz[1])
            row[key+'_Hz'] = hz[use][p[use,j].argmax()] if row[key+'_N']>1e-8 else None
        bands.append(row)
    return dict(zip(COMP,abs(f).max(axis=0)))


def projection(r,d,q,v,t,energy):
    m = build(r['seed'],n=r['n'],law='free' if r['elastic'] else 'low')
    modes = Modes(m,limit=4 if r['kind']=='mode' else 25)
    if r['kind']=='mode':
        i = r['mode']
        y = np.einsum('tij,ij,i->t',v,modes.phi[:,:,i],m.mass)
        k = np.flatnonzero((y[:-1]<0)&(y[1:]>=0))
        crossing = t[k]-y[k]*(t[1]-t[0])/(y[k+1]-y[k])
        f = 1/np.polyfit(np.arange(len(k)),crossing,1)[0]
        return dict(measured_Hz=f,cycles=len(k)-1,relative_error=f/modes.f[i]-1,
                    initial_J=.5*y[0]**2)
    y = modes.parts[1]>.99
    phi = modes.phi[:,1,y]
    p = m.mass[:,None]*phi
    # Reference tangent energy of the lateral projection. Finite-strain
    # energy and sliding work remain in the independent nonlinear ledger.
    modal = .5*((v[:,:,1]@p)**2+(q[:,:,1]@p)**2*modes.w2[y])
    corr = v[:,:,1]@(m.mass*v[0,:,1])
    for i in range(0,len(t),25):
        e = modal[i]
        energy.append(dict(case=r['case'],s=t[i],projection_J=e.sum(),
                           low_J=e[modes.f[y]<3].sum(),
                           middle_J=e[(modes.f[y]>=3)&(modes.f[y]<6)].sum(),
                           high_J=e[modes.f[y]>=6].sum(),
                           effective=e.sum()**2/(e@e),return_fraction=corr[i]))
    k = np.flatnonzero(t>4)
    j = k[corr[k].argmax()]
    return dict(return_s=t[j],return_fraction=corr[j],initial_projected_J=modal[0].sum(),
                late_projected_J=modal[t>=32].sum(axis=1).mean())


def motion(r,d,cell,energy):
    frames = d['frames']
    q,v = frames[:,0],frames[:,1]
    t = np.arange(len(q))*r['sample']*.001
    ring = int(d['ring'])
    out = dict(walker_m=abs(q[:,-1,1]).max().item(),ring_m=abs(q[:,ring,1]).max().item(),
               offset_m=abs(q[:,-1,1]-q[:,ring,1]).max().item(),
               leash_N=cell[:,8].max(),foot_N=cell[:,9].max())
    if r['kind']=='pump':
        w = 2*np.pi*r['natural_Hz']
        a = np.hypot(q[:,-1,1],v[:,-1,1]/w)
        end = t>t[-1]-8
        out.update(gain=a[end].mean()/a[0],max_gain=a.max()/a[0],
                   slope_s=np.polyfit(t,np.log(a),1)[0],
                   tension_mod=2*abs(np.mean((cell[:,0]-cell[:,0].mean())*
                                    np.exp(-2j*np.pi*np.arange(len(cell))*.001/r['period'])))/cell[:,0].mean(),
                   foot_min_N=cell[:,9].min())
    elif r['kind']!='fall':
        nodes = d['nodes']
        main = nodes[[3,7],1:-1].ravel()
        backup = nodes[[4,8],1:-1].ravel()
        late = t>=r['seconds']-8
        out.update(main_y=rms(v[late][:,main,1]).item(),backup_y=rms(v[late][:,backup,1]).item(),
                   main_z=rms(v[late][:,main,2]).item(),
                   early_y=rms(v[(t>=8)&(t<16)][:,main,1]).item())
        if r['kind'] in ('mode','pulse'):
            out.update(projection(r,d,q,v,t,energy))
    return out


def main():
    hist,bands,energy,summary,falls,checks = [],[],[],[],[],[]
    rec = records()['B']
    for case in cases():
        with np.load(RUNS/(case+'.npz')) as d:
            r,air = audit(d)
            # Exclude unused driver defaults from the physical parameters table.
            fields = {
                'pump': {'period','stroke','speed','displaced'},
                'fall': {'period','stroke','speed','release'},
                'mode': {'mode','speed'},
                'pulse': set(),
                'sweep': {'force'}, 'noise': {'force'},
                'combined': {'force','hz'}, 'tone': {'force','hz'}
            }
            checks.append({k:v for k,v in r.items() if k in fields[r['kind']]
                           or k not in set.union(*fields.values())})
            cell = d['cell']
            row = anchors(case,cell,hist,bands)
            row.update(motion(r,d,cell,energy))
            summary.append(dict(case=case,**row))
            if r['kind']=='fall':
                falls.append(pumping(d,r,air,rec,{},[]))
    save('energy.csv',checks)
    save('motion.csv',summary)
    save('falls.csv',falls)
    save('anchors.csv',hist)
    save('bands.csv',bands)
    save('projection.csv',energy)


if __name__=='__main__':
    main()
