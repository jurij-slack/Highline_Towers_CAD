"""Lateral tangent about the gravity plane, including prestress."""
import numpy as np
from scipy.linalg import eigh


def modes(m):
    # A lateral perturbation has zero first variation of in-plane length and
    # slider projection. Only geometric stiffness contributes in this block.
    n = len(m.mass)-3
    K = np.zeros((len(m.mass),)*2)
    for ids, rest, curve in zip(m.nodes, m.rest, m.curves):
        length = np.linalg.norm(np.diff(m.q[ids],axis=0),axis=1)
        k = curve.evaluate(length/rest-1)[0]/length
        a,b = ids[:-1],ids[1:]
        K[a,a] += k
        K[b,b] += k
        K[a,b] -= k
        K[b,a] -= k
    for j,b,s,k,c,*_ in m.tapes:
        u = s/m.laws['f2'][int(j)]
        i = min(int(u),m.n-1)
        shape = np.zeros(len(K))
        shape[int(b)] = 1
        shape[m.nodes[int(j),i:i+2]] = [u-i-1,i-u]
        d = np.linalg.norm(shape @ m.q)
        if d>c:
            K += k*(1-c/d)*np.outer(shape,shape)
    w2, vec = eigh(K[:n,:n],np.diag(m.mass[:n]))
    return np.sqrt(w2)/(2*np.pi),np.pad(vec,((0,3),(0,0)))
