"""Controlled changes to the mass and centre ties for standing-release probes."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def split_centre(m):
    # Share the sleeve mass in proportion to the bare centre inventories.
    # Only the junctions and the ring are tied after this change.
    interior = np.delete(np.arange(1,m.n),m.n//2-1)
    old = m.nodes[6,interior]
    new = np.arange(len(old))+len(m.mass)-3
    frac = m.curves[6].kg_m/(m.curves[5].kg_m+m.curves[6].kg_m)
    dm = m.mass[old]*frac
    m.mass[old] -= dm
    m.mass = np.r_[m.mass[:-3],dm,m.mass[-3:]]
    m.nodes[m.nodes>=new[0]] += len(new)
    m.nodes[6,interior] = new
    for attr in ("q","q0"):
        q = getattr(m,attr)
        setattr(m,attr,np.vstack((q[:-3], q[old], q[-3:])))


def equilibrate(m, q, walker):
    """Newton closure in the span plane after altering ties or mass quadrature."""
    n = len(m.mass)-3
    a,b = (x.ravel() for x in (m.nodes[:,:-1],m.nodes[:,1:]))
    rest = np.repeat(m.laws["f2"],m.n)
    for _ in range(15):
        d = (q[b]-q[a])[:,[0,2]]
        length = np.linalg.norm(d,axis=1)
        u = d/length[:,None]
        e = (length/rest-1).reshape(len(m.names),m.n)
        laws = [law.evaluate(x) for law,x in zip(m.curves,e)]
        t,k = [np.concatenate([x[i] for x in laws]) for i in (0,1)]
        force = np.zeros((len(q),2))
        force[:,1] = -m.mass*m.rig.g
        force[m.ring,1] -= walker*m.rig.g
        np.add.at(force,a,t[:,None]*u)
        np.add.at(force,b,-t[:,None]*u)
        if abs(force[:n]).max()<1e-6:
            return
        axial = u[:,:,None]*u[:,None,:]
        h = axial*(k/rest)[:,None,None]+(np.eye(2)-axial)*(t/length)[:,None,None]
        i = 2*np.stack([a,a,b,b])[:,:,None,None]+np.arange(2)[:,None]
        j = 2*np.stack([a,b,a,b])[:,:,None,None]+np.arange(2)
        i,j = np.broadcast_arrays(i,j)
        H = coo_matrix((np.stack([h,-h,-h,h]).ravel(),(i.ravel(),j.ravel())),
                       shape=(2*len(q),)*2).tocsr()
        q[:n,[0,2]] += spsolve(H[:2*n,:2*n],force[:n].ravel()).reshape(n,2)
    raise ArithmeticError("Probe equilibrium failed")
