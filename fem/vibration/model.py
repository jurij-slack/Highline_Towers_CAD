"""Fixed tree installations and conservative small-motion operators in local xyz."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh, splu

from ..tapes.model import CUT, Tape, install
from ..pumping.run import SCALED
from ..validation.rig import ENDS, tree

OUT = Path(__file__).parents[1]/'results33e'
RUNS = OUT/'runs'
CFG = json.loads(Path(__file__).with_name('study.json').read_text())


def save(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=dict.fromkeys(k for r in rows for k in r),
                                lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.9g') if isinstance(v,float) else v for k,v in row.items()})


def build(seed=0, bays=5, law='low', excess=.025, preload=1460, empty=False,
          shear=CFG['shear_N_m'], n=CFG['intervals'], us=10, elastic=True, scale=SCALED):
    cut = CUT if preload==1460 and scale==SCALED else tree(scale=scale, preload=preload).solve(ENDS)[0]['cut_m']
    rng = np.random.default_rng(seed)
    if seed and not 3*bays < cut < 5*bays:
        raise ValueError('Infeasible random pitches')
    sides = []
    for _ in range(2):
        gaps = np.full(bays, cut/bays)
        if seed:
            while True:
                gaps[:-1] = rng.uniform(3,5,bays-1)
                gaps[-1] = cut-gaps[:-1].sum()
                if 3 <= gaps[-1] <= 5:
                    break
        props = dict(free=dict(mu=0.),low={},fixed=dict(fixed=True))[law]
        sides.append([Tape(s,s*(1+excess),**props) for s in gaps.cumsum()[:-1]])
    m = install(sides,n,us,elastic,cut=cut,excess=excess,unloaded=empty,scale=scale)
    if shear is not None:
        m.c['foot_shear_N_m'] = shear
    return m


def tangent(m):
    """Assemble full Hessian including restrained rows for support observations."""
    rows, cols, values = [], [], []
    def add(ids, block):
        ids = np.asarray(ids).reshape(-1, block.shape[-1])
        rows.append(np.broadcast_to(ids[:,:,None],block.shape).ravel())
        cols.append(np.broadcast_to(ids[:,None,:],block.shape).ravel())
        values.append(block.ravel())

    def xyz(ids):
        return 3*np.asarray(ids)[...,None]+np.arange(3)

    eye = np.eye(3)
    for ids, rest, curve in zip(m.nodes,m.rest,m.curves):
        d = np.diff(m.q[ids],axis=0)
        length = np.linalg.norm(d,axis=1)
        t = d/length[:,None]
        T,k,_ = curve.evaluate(length/rest-1)
        g = T/length
        H = g[:,None,None]*eye+(k/rest-g)[:,None,None]*t[:,:,None]*t[:,None,:]
        add(xyz(np.c_[ids[:-1],ids[1:]]), np.kron([[1,-1],[-1,1]],H))
    for j,b,s,k,c,mu,fixed,*_ in m.tapes:
        u = s/m.rest[int(j),0]
        i = min(int(u),m.n-1)
        a,h = m.nodes[int(j),i:i+2]
        ids = [a,h,int(b)]
        B = np.kron([u-i-1,i-u,1],eye)
        r = B@m.q[ids].ravel()
        d = np.linalg.norm(r)
        if d<=c:
            continue
        F = k*(1-c/d)*r
        H = k*((1-c/d)*eye+c/d**3*np.outer(r,r))
        block = B.T@H@B
        if not fixed and not mu:
            # Condense the frictionless interpolation fraction. dB/du matters.
            edge = m.q[h]-m.q[a]
            cross = np.r_[F,-F,np.zeros(3)]-B.T@H@edge
            block -= np.outer(cross,cross)/(edge@H@edge)
        add(xyz(ids),block[None])
    if m.mass[-1]:
        for axis,k in [(1,m.c.get('foot_shear_N_m',0)),(2,m.c['leg_k'])]:
            add(xyz([m.ring,len(m.mass)-1])[:,axis],k*np.array([[[1,-1],[-1,1]]]))
    K = coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),
                   shape=(m.q.size,)*2).tocsc()
    K.eliminate_zeros()
    free = np.ones_like(m.q,dtype=bool)
    free[-3:] = False
    if m.mass[-1]:
        free[-1,2] = True
        free[-1,1] = 'foot_shear_N_m' in m.c
    return K,np.flatnonzero(free)


class Modes:
    def __init__(self,m,limit=25):
        self.m = m
        self.K, free = tangent(m)
        self.free = free
        self.factor = splu(self.K[free,:][:,free])
        mass = np.repeat(m.mass,3)
        roots, shapes = [], []
        # Reflection separates y from the sagittal block even for unequal bays.
        for lateral in [True,False]:
            ix = free[(free%3==1)==lateral]
            W = diags(1/np.sqrt(mass[ix]))
            A = W@self.K[ix,:][:,ix]@W
            count = min(len(ix)-2, max(10,int(4*limit)))
            while True:
                val,vec = eigsh(A,k=count,sigma=0,v0=np.random.default_rng(42).normal(size=len(ix)))
                keep = val < (2*np.pi*limit)**2
                if not keep.all():
                    break
                if count==len(ix)-2:
                    raise ValueError('Raise mesh resolution')
                count = min(len(ix)-2,count*2)
            v = np.zeros((m.q.size,keep.sum()))
            v[ix] = W@vec[:,keep]
            v *= np.sign(v[abs(v).argmax(axis=0),np.arange(v.shape[1])])
            shapes.append(v)
            roots.extend(val[keep])
        order = np.argsort(roots)
        self.w2 = np.array(roots)[order]
        if self.w2.min()<=0:
            raise ArithmeticError('Nonpositive eigenvalue')
        self.f = np.sqrt(self.w2)/(2*np.pi)
        self.V = np.column_stack(shapes)[:,order]
        self.phi = self.V.reshape(len(m.mass),3,-1)
        self.reaction = -self.K[-9:-3]@self.V
        self.parts = (m.mass[:,None,None]*self.phi**2).sum(axis=0)
        self.loops = []
        for j,edges in zip((4,8),m.bays):
            for a,b in zip(edges,edges[1:]):
                v = self.phi[m.nodes[j,a:b+1]]
                self.loops.append(.5*m.rig.backup.kg_m*m.rest[j,a:b]@
                                  (v[:-1]**2+v[1:]**2).sum(axis=1))
        self.loops = np.array(self.loops)

    def static(self,F):
        q = np.zeros_like(F)
        q[self.free] = self.factor.solve(F[self.free])
        return q
