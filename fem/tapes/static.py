"""Catenary limits, static installations and small-motion lateral modes."""
import csv
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq, root

from .model import CUT, EXTRA, OUT, install
from .modes import modes
from .run import CONFIG


def save(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/name).open('w',newline='') as f:
        writer = csv.DictWriter(f, fieldnames=dict.fromkeys(k for r in rows for k in r),
                                lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.10g') if isinstance(v,float) else v for k,v in row.items()})


def catenary(x,z,L,n):
    """Arc-length solution and independent polygon at the same material labels."""
    a = brentq(lambda a: 2*a*np.sinh(x/(2*a))-np.sqrt(L**2-z**2),x/100,x*1000)
    offset = x/2-a*np.arctanh(z/L)
    s = np.linspace(0,L,n+1)
    u = np.arcsinh(s/a-np.sinh(offset/a))
    exact = np.column_stack((offset+a*u,a*(np.cosh(u)-np.cosh(offset/a))))
    # Divide all forces by weight per rest metre.
    def polygon(p):
        vertical = p[1]+(s[1:]+s[:-1])/2
        tension = np.column_stack((np.full(n,p[0]),vertical))
        return np.vstack(([0.,0.],np.cumsum(tension*(L/n/np.linalg.norm(tension,axis=1))[:,None],axis=0)))
    r = root(lambda p: polygon(p)[-1]-[x,z],[a,-a*np.sinh(offset/a)],tol=1e-12)
    if abs(r.fun).max()>1e-10:
        raise ArithmeticError('Catenary closure')
    return exact, polygon(r.x), a, r.x[0]


def depth(q):
    return ((q[:,0]-q[0,0])*(q[-1,-1]-q[0,-1])/(q[-1,0]-q[0,0])+q[0,-1]-q[:,-1]).max()


def static():
    checks, loops, spectrum = [], [], []
    for angle in (0,10,20):
        theta = np.deg2rad(angle)
        for strain in (0,.0036,.008):
            x,z = CUT/5*(1+strain)*np.array([np.cos(theta),np.sin(theta)])
            for n in (4,8,16,32,64):
                exact,q,a,h = catenary(x,z,CUT*EXTRA/5,n)
                checks.append(dict(deg=angle,strain=strain,n=n,exact_m=depth(exact),
                                   depth_m=depth(q),max_mm=1000*np.linalg.norm(q-exact,axis=1).max(),
                                   H_over_weight_m=h,exact_H_over_weight_m=a))
    save('catenary.csv',checks)
    shifted = {}
    for key in ('regular','rough','free','locked'):
        for field in ('main','backup'):
            sides = CONFIG[key]
            shifted[key+'_'+field] = (tuple(replace(t,**{field:getattr(t,field)+.03})
                                             for t in sides[0]),sides[1])
    for key,sides in (CONFIG | shifted).items():
        m = install(sides)
        if key in CONFIG:
            f,v = modes(m)
            patch = np.exp(-.5*((np.linspace(0,CUT,m.n+1)-6.2))**2)
            patch[[0,-1]]=0
            strength = (patch @ v[m.nodes[3]]/patch.sum())**2
            for i in np.flatnonzero(f<45):
                spectrum.append(dict(case=key,mode=i+1,Hz=f[i],participation_kg_inv=strength[i],
                                     **{f'A{k}':v[j,i] for k,j in enumerate(m.nodes[3,::4])}))
        h = m.advance(10,pump=[3.3,.55,2600.,.01,100.,.1,0.])[0]
        if abs(m.v).max()>1e-6:
            raise ArithmeticError((key,abs(m.v).max()))
        for j,edges,side in zip((3,7),m.bays,sides):
            labels = m.tapes[m.tapes[:,0]==j,2]
            for k,(a,b) in enumerate(zip(edges,edges[1:])):
                q = m.q[m.nodes[j+1,a:b+1]]
                loops.append(dict(case=key,side='A' if j==3 else 'B',bay=k+1,n=b-a,
                                  rest_m=m.rest[j+1,a:b].sum(),depth_m=depth(q),
                                  chord_m=np.linalg.norm(q[-1]-q[0]),cell_N=h['cell_A_N'][0],
                                  installed_m=side[k].main if k<len(side) else CUT,
                                  settled_m=labels[k] if k<len(side) else CUT,
                                  backup_m=side[k].backup if k<len(side) else CUT*EXTRA))
    save('static.csv',loops)
    save('modes.csv',spectrum)
    refinement = []
    for n in (40,60,80,120,160,240):
        for key in ('regular','i11'):
            m = install(CONFIG[key],n=n)
            f,v = modes(m)
            patch = np.exp(-.5*(np.linspace(0,CUT,n+1)-6.2)**2)
            patch[[0,-1]]=0
            strength = (patch @ v[m.nodes[3]]/patch.sum())**2
            for lo,hi in ((1.7,2.1),(6.3,7.4),(7.4,8.6)):
                i = np.argmax(strength*((f>=lo)&(f<hi)))
                refinement.append(dict(case=key,n=n,low_Hz=lo,high_Hz=hi,
                                       Hz=f[i],participation_kg_inv=strength[i]))
    save('modal_grid.csv',refinement)


if __name__=='__main__':
    static()
