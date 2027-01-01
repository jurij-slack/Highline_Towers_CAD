"""Conservative modes, damped receptances and paired spacing comparisons."""
import argparse
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.signal import find_peaks

from .model import CFG, Modes, RUNS, build, save

LOADS = ['patch_y','patch_z','ring_y','ring_z','patch_yz','ring_yz']


def loads(m):
    F = np.zeros((*m.q.shape,4))
    s = np.arange(1,m.n)*m.cut/m.n
    p = np.exp(-.5*(s-6.2)**2)
    for i in [0,1]:
        F[m.nodes[3,1:-1],i+1,i] = p/p.sum()
        F[m.ring,i+1,i+2] = 1.
    return F.reshape(-1,4)


def observe(m,V):
    """Eight pairs of homologous rest stations and both support pulls."""
    q = V.reshape(len(m.mass),3,-1)
    groups = []
    for paths in [(3,7),(4,8)]:
        for j in paths:
            s = np.r_[0.,m.rest[j].cumsum()]
            labels = s[-1]*np.array([.15,.30,.55,.80])
            b = s.searchsorted(labels)
            u = ((labels-s[b-1])/(s[b]-s[b-1]))[:,None,None]
            groups.append((1-u)*q[m.nodes[j,b-1]]+u*q[m.nodes[j,b]])
    return np.concatenate(groups).reshape(48,-1)


class Response:
    def __init__(self,d,zeta):
        self.d,self.zeta = d,zeta
        F = loads(d.m)
        static = d.static(F)
        self.exc = d.V.T@F
        def outputs(q):
            return np.vstack([observe(d.m,q),-d.K[-9:-3]@q])
        self.static = outputs(static).T
        self.modal = outputs(d.V)
        self.tail = self.static-(self.modal@(self.exc/d.w2[:,None])).T

    def evaluate(self,f):
        w = 2*np.pi*np.asarray(f)[:,None]
        h = 1/(self.d.w2-w*w+2j*self.zeta*w*np.sqrt(self.d.w2))
        H = np.array([h@(self.modal*p).T+c for p,c in zip(self.exc.T,self.tail)])
        return np.concatenate([H,(H[::2]+H[1::2])/np.sqrt(2)])

    def scan(self):
        lo,hi = CFG['band_Hz']
        fn = self.d.f
        grid = fn[:,None]*(1+self.zeta*np.linspace(-1,1,7))
        background = np.geomspace(lo,hi,int(5*np.log(hi/lo)/self.zeta))
        f = np.unique(np.r_[background,np.arange(lo,hi,.025),grid.ravel().clip(lo,hi)])
        H = self.evaluate(f)
        # Re-evaluate the dominant lobes and connected half-power crossings.
        peak = f[np.linalg.norm(H[:,:,:24],axis=2).argmax(axis=1)]
        zoom = peak[:,None]*(1+self.zeta*np.linspace(-2,2,81))
        extra = np.setdiff1d(zoom.ravel().clip(lo,hi),f)
        order = np.argsort(np.r_[f,extra])
        return np.r_[f,extra][order],np.concatenate([H,self.evaluate(extra)],axis=1)[:,order]


def summary(f,H):
    a,b = H[:,:24],H[:,24:48]
    rms = np.linalg.norm(a,axis=1)/np.sqrt(8)
    i = rms.argmax()
    below = np.flatnonzero(rms<rms[i]/np.sqrt(2))
    def crossing(k,j):
        return f[k]+(f[j]-f[k])*(rms[i]/np.sqrt(2)-rms[k])/(rms[j]-rms[k])
    width = None
    if np.any(below<i) and np.any(below>i):
        l,r = below[below<i][-1],below[below>i][0]
        width = crossing(r,r-1)-crossing(l,l+1)
    z = np.vdot(a[i],b[i])
    aa,bb = np.linalg.norm(a[i]),np.linalg.norm(b[i])
    band = (f>=3)&(f<=5)
    peaks = find_peaks(rms,prominence=.05*rms[i])[0]
    anchors = {}
    for j,key in enumerate(['Ax','Ay','Az','Bx','By','Bz']):
        y = H[:,48+j]
        anchors[key] = abs(y).max()
        anchors[key+'_at_peak'] = abs(y[i])
        if abs(y[i])>1e-10:
            anchors[key+'_deg'] = np.angle(y[i],deg=True)
    return dict(peak_Hz=f[i],peak_m_N=rms[i],width_Hz=width,
                integral_m2Hz_N2=np.trapezoid(rms**2,f),peaks=len(peaks),
                local_m_N=rms[band].max(),local_Hz=f[band][rms[band].argmax()],
                backup_m_N=np.linalg.norm(b,axis=1).max()/np.sqrt(8),
                ratio=bb/aa,alignment=abs(z)/(aa*bb),phase_deg=np.angle(z,deg=True),**anchors)


def cases():
    cases = {}
    for empty in [False,True]:
        prefix = 'empty' if empty else 'loaded'
        for excess in CFG['excess']:
            base = dict(empty=empty,excess=excess)
            cases[f'{prefix}_{excess}_bare'] = dict(base,bays=1)
            for law in CFG['laws']:
                key = f'{prefix}_{excess}_{law}'
                for seed in [0]+(CFG['seeds'] if excess==.025 else [11,22,33]):
                    cases[f'{key}_{seed}'] = dict(base,law=law,seed=seed)
                for bays in [4,7]:
                    cases[f'{key}_b{bays}'] = dict(base,law=law,bays=bays)
    for seed in [0,11]:
        for p in [1200,1700]:
            cases[f'tension{p}_{seed}'] = dict(seed=seed,preload=p)
        for n in [40,120,180]:
            cases[f'grid{n}_{seed}'] = dict(seed=seed,n=n)
        for z in [.003,.03]:
            cases[f'damp{z}_{seed}'] = dict(seed=seed,zeta=z)
        cases[f'guide_{seed}'] = dict(seed=seed,shear=None)
        cases[f'tail_{seed}'] = dict(seed=seed,limit=40)
        for shear in [1000,9000]:
            cases[f'shear{shear}_{seed}'] = dict(seed=seed,shear=shear)
    for seed in CFG['seeds'][1:]:
        cases[f'grid120_{seed}'] = dict(seed=seed,n=120)
    for seed in [0,*CFG['seeds']]:
        cases[f'empty120_{seed}'] = dict(seed=seed,n=120,empty=True)
    return cases


def compute(item):
    case,options = item
    params = options.copy()
    zeta = params.pop('zeta',CFG['damping'])
    limit = params.pop('limit',25)
    m = build(**params)
    d = Modes(m,limit)
    response = Response(d,zeta)
    f,H = response.scan()
    meta = dict(case=case,seed=params.get('seed',0),n=m.n,cut_m=m.cut,
                A_N=m.rig.bungee.evaluate(np.linalg.norm(m.q[m.nodes[0,1]])/m.rest[0,0]-1)[0].item(),
                first_Hz=d.f[0],modes=len(d.f),zeta=zeta)
    low = np.flatnonzero((d.parts[1]>.99)&(d.loops.sum(axis=0)>.8))
    meta.update(loop1_Hz=d.f[low[0]],split_Hz=d.f[low[1]]-d.f[low[0]],
                max_bay=d.loops[:,low[0]].max(),
                localized=int(((d.loops.max(axis=0)>.8)&(d.f<5)).sum()))
    rows = []
    for name,y,static in zip(LOADS,H,response.evaluate([0])[:,0]):
        r = summary(f,y)
        rows.append(dict(meta,load=name,**r,DAF=r['peak_m_N']*np.sqrt(8)/np.linalg.norm(static[:24])))
    representative = case in ('loaded_0.025_low_0','loaded_0.025_low_11','loaded_0.025_bare')
    mode_rows = []
    if representative or (case.startswith(('grid','tension','guide')) and meta['seed'] in (0,11)):
        for i,hz in enumerate(d.f):
            if hz>18:
                break
            v = d.phi[:,:,i]
            main = sum(.5*m.rig.main.kg_m*m.rest[j]@
                       (v[m.nodes[j,:-1]]**2+v[m.nodes[j,1:]]**2).sum(axis=1) for j in (3,7))
            mode_rows.append(dict(case=case,index=i,Hz=hz,x=d.parts[0,i],y=d.parts[1,i],
                                  z=d.parts[2,i],main=main,backup=d.loops[:,i].sum(),
                                  bay=d.loops[:,i].argmax()+1,local=d.loops[:,i].max(),
                                  walker=m.mass[-1]*(v[-1]@v[-1]),ring=np.linalg.norm(v[m.ring]),
                                  **dict(zip(LOADS,response.exc[i])),
                                  **dict(zip(['Ax','Ay','Az','Bx','By','Bz'],d.reaction[:,i]))))
    if representative or case.startswith(('loaded_0.025_low_','empty_0.025_low_')):
        rms = np.linalg.norm(H[:,:,:24],axis=2)/np.sqrt(8)
        np.savez(RUNS/(case+'.npz'),f=f,rms=rms,anchor=H[:,:,48:] if representative else [])
    print(case,flush=True)
    return rows,mode_rows


def execute(item):
    try:
        return compute(item)
    except Exception as e:
        print(item,'ERROR',repr(e),flush=True)
        return [],[]


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=4)
    args = parser.parse_args()
    RUNS.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context('spawn')) as pool:
        results = list(pool.map(execute,cases().items()))
    save('response.csv',[r for rows,_ in results for r in rows])
    save('modes.csv',[r for _,modes in results for r in modes])
    if not all(rows for rows,_ in results):
        raise ArithmeticError('Incomplete study')
