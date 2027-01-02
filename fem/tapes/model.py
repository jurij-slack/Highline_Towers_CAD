"""Rest-coordinate installations and force shooting for the occupied tree rig."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import root

from ..pumping.model import occupied, OUT as PRIOR
from ..pumping.run import SCALED
from ..rig import parallel

OUT = PRIOR.parent/'results33d'
RUNS = OUT/'runs'
CUT = 20.774129933404684  # 3.3c scaled, n=8 inverse before ring
EXTRA = 1.025


@dataclass(frozen=True)
class Tape:
    main: float
    backup: float
    mu: float = .05
    fixed: bool = False
    clearance: float = .005
    k: float = 2000.


def layout(seed=None, *, cut=CUT, **props):
    """Five bays per side, independently randomized conditional on total cut."""
    rng = np.random.default_rng(seed)
    sides = []
    for _ in range(2):
        if seed is not None and not 15 < cut < 25:
            raise ValueError("Infeasible tape pitch")
        gaps = np.full(5, cut/5)
        if seed is not None:
            while True:
                gaps[:4] = rng.uniform(3, 5, 4)
                gaps[4] = cut-gaps[:4].sum()
                if 3 <= gaps[4] <= 5:
                    break
        sides.append(tuple(Tape(s, s*EXTRA, **props) for s in gaps.cumsum()[:-1]))
    return tuple(sides)


def install(sides=((), ()), n=40, us=10, elastic=False, *,
            cut=CUT, excess=.025, unloaded=False, scale=SCALED):
    """Unloaded is a static-only state with a zero-mass walker placeholder."""
    K = dict(web_K=0., rubber_K=0.) if elastic else {}
    m = occupied(n=n, us=us, cut=cut, scale=scale, extra=excess, **K)
    return attach(m, sides, cut, excess, unloaded)


def attach(m, sides, cut, excess=.025, unloaded=False):
    """Conform an existing installation, keeping the locked cut."""
    n = m.n
    if unloaded:
        m.q[:] = m.q0
        m.mass[-1] = 0.
    m.cut = cut
    m.rest = np.repeat(m.laws['f2'], n).reshape(-1, n)
    m.bays = []
    contacts = []
    if len(sides) != 2:
        raise ValueError('Specify both outer pairs')
    for j, tapes in zip((3, 7), sides):
        lengths = np.diff([0., *(t.backup for t in tapes), cut*(1+excess)])
        if (not np.isfinite(lengths).all() or min(lengths) <= 0 or min(np.diff([0., *(t.main for t in tapes), cut])) <= 0
                or any(min(t.mu,t.clearance)<0 or t.k<=0 for t in tapes)):
            raise ValueError('Check labels and contact law')
        # Conform only the backup mesh. Preserve its exact cut, density and area.
        edges = np.rint(np.r_[0., lengths.cumsum()] * n/(cut*(1+excess))).astype(int)
        if np.diff(edges).min() < 4:
            raise ValueError('Refine the shortest bay')
        nodes = m.nodes[j+1]
        m.bays.append(edges)
        if not tapes:
            continue
        rest = m.rest[j+1]
        old = rest.copy()
        rest[:] = np.repeat(lengths/np.diff(edges), np.diff(edges))
        dm = (rest-old)*m.rig.backup.kg_m*.5
        m.mass[nodes[:-1]] += dm
        m.mass[nodes[1:]] += dm
        for i,t in zip(edges[1:-1], tapes):
            contacts.append([j,nodes[i],t.main,t.k,t.clearance,t.mu,t.fixed])
    # Extra slots hold distance, slip work, peak force and crossing count.
    m.tapes = np.zeros((len(contacts),11))
    if contacts:
        m.tapes[:,:7] = contacts
        if not np.isfinite(m.tapes).all():
            raise ValueError('Nonfinite tape')
        equilibrium(m)
    m.q[-1] = m.q[m.ring]+[0.,0.,m.c['leg_start']-m.mass[-1]*m.rig.g/m.c['leg_k']]
    return m


def equilibrium(m):
    """Unknown left pull, each bay's starting force and each mobile label.

    End forces include the half weights. At each tape the difference in
    adjacent pulls determines both the connector vector and the main load.
    """
    g, n, rig, cut = m.rig.g, m.n, m.rig, m.cut
    paths = [0,3,5,7,9]
    spine = np.r_[np.concatenate([m.nodes[j,:-1] for j in paths]),m.nodes[9,-1]]
    loads = np.zeros((len(spine),2))
    loads[:,1] = -g*m.mass[spine]
    loads[5*n//2,1] -= g*m.mass[-1]
    weight = g*rig.backup.kg_m
    bays, guess = [], []
    for j, edges, start in zip((3,7),m.bays,(n,3*n)):
        rests = m.rest[j+1]
        loads[[start,start+n],1] += weight*rests[[0,-1]]/2
        a,b = m.q[m.nodes[j,[0,-1]]][:,[0,2]]
        for i,k in zip(edges, edges[1:]):
            length = rests[i:k].sum()
            bays.append((m.nodes[j+1,i:k+1],rests[i:k]))
            h = weight*length/np.sqrt(24*.021)
            guess.extend((h,h*(b-a)[1]/(b-a)[0] - weight*length/2))
    path, node, initial, stiffness, gap, mu, fixed = m.tapes[:,:7].T.copy()
    start = np.where(path==3,n,3*n)
    left = np.arange(len(path))+(path==7)
    mobile = fixed==0
    lengths = np.array([r.sum() for _,r in bays])
    pitch = cut/n
    target_end = m.q[-2,[0,2]].copy()
    pull_b = (m.standing if m.mass[-1] else m.unloaded)['pulls_N'][1]
    zero = -(pull_b @ m.basis.T)[[0,2]]
    zero[1] -= g*m.mass.sum()
    # Forces increasing by the lumped weights give each bay's polygon.
    bay_index = np.repeat(np.arange(len(bays)), [len(r) for _,r in bays])
    mat = np.concatenate([r for _,r in bays])
    mid = np.concatenate([r.cumsum()-.5*r for _,r in bays])
    ends = np.cumsum([len(r) for _,r in bays])-1

    def residual(x, save=False, hold=False):
        first = x[2:2+2*len(bays)].reshape(-1,2)
        last = first.copy()
        last[:,1] += weight*lengths
        force = first[left+1]-last[left]
        s = initial.copy()
        s[mobile] = x[2+2*len(bays):]
        ix = np.clip(np.floor(s/pitch).astype(int),0,n-1)
        alpha = (s/pitch-ix)[:,None]
        i = start+ix
        load = loads.copy()
        split = len(m.bays[0])-1
        load[[n,3*n]] += first[[0,split]]
        load[[2*n,4*n]] -= last[[split-1,-1]]
        np.add.at(load,i,(1-alpha)*force)
        np.add.at(load,i+1,alpha*force)
        pull = x[:2]-load[:-1].cumsum(axis=0)
        norm = np.linalg.norm(pull,axis=1)
        rubber, main, centre, other, end = norm.reshape(5,n)
        outer = cut*(1+rig.main.strain(np.r_[main,other])[0])
        elastic = rig.bungee.rest_m*(1+rig.bungee.strain(np.r_[rubber,end])[0])
        size = np.r_[elastic[:n],outer[:n],parallel(centre,rig.centre)[0],
                     outer[n:],elastic[n:]]/n
        tangent = pull/norm[:,None]
        q = np.vstack(([0.,0.],(size[:,None]*tangent).cumsum(axis=0)))
        mag = np.linalg.norm(force,axis=1)
        eye = q[i]+alpha*(q[i+1]-q[i]) + force*(gap/mag+1/stiffness)[:,None]
        t = tangent[i]
        axial = (force*t).sum(axis=1)
        limit = mu*np.abs(force[:,0]*t[:,1]-force[:,1]*t[:,0])
        # Static Coulomb inclusion, loading monotonically from installed label.
        stick = axial-np.clip(axial+10*(s-initial),-limit,limit)
        points = np.vstack((q[n],eye[path==3],q[2*n],q[3*n],eye[path==7],q[4*n]))
        origin = np.delete(points, [split,len(points)-1],axis=0)
        target = np.delete(points, [0,split+1],axis=0)
        tension = first[bay_index].copy()
        tension[:,1] += weight*mid
        T = np.linalg.norm(tension,axis=1)
        delta = tension*((1+rig.backup.strain(T)[0])*mat/T)[:,None]
        closure = np.diff(np.vstack(([0.,0.],delta.cumsum(axis=0)[ends])),axis=0)
        if save:
            m.q[spine[:,None],[0,2]] = q
            m.tapes[:,2] = s
            for index, (ids,_) in enumerate(bays):
                m.q[ids[1:-1,None],[0,2]] = origin[index]+delta[bay_index==index].cumsum(axis=0)[:-1]
            m.q[node.astype(int)[:,None],[0,2]] = eye
        if hold:
            stick = s-initial
        return np.r_[q[-1]-target_end, (closure+origin-target).ravel(),stick[mobile]]

    seed = np.r_[zero,guess,initial[mobile]]
    seed = root(lambda x: residual(x,hold=True),seed,tol=1e-11).x
    result = root(residual,seed,tol=1e-11)
    if not np.isfinite(result.fun).all() or abs(result.fun).max()>1e-9:
        raise ArithmeticError((result.message,abs(result.fun).max()))
    residual(result.x,True)
    for j in (3,7):
        if min(np.diff(np.r_[0.,m.tapes[m.tapes[:,0]==j,2],cut]))<=0:
            raise ArithmeticError('Static solution outside ordered outer path')
