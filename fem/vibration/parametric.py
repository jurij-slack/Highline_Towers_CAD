"""One-mode cross-check using the first harmonic of horizontal tension."""
import json

import numpy as np

from .model import CFG, RUNS, build, save
from .run import cases


def exponent(f0,frequency,h,steps=400):
    """Spectral radius of the two fundamental solutions after one period.

    Exact rotations for piecewise constant midpoint stiffness. Unit determinant.
    """
    dt = 1/(frequency*steps)
    a,b,c,d = 1.,0.,0.,1.
    for i in range(steps):
        w = 2*np.pi*f0*np.sqrt(1+h*np.cos(2*np.pi*(i+.5)/steps))
        u,v = np.cos(w*dt),np.sin(w*dt)
        a,b,c,d = u*a+v/w*c,u*b+v/w*d,-v*w*a+u*c,-v*w*b+u*d
    return frequency*np.arccosh(np.maximum(1.,abs(a+d)/2))


def main():
    m = build(n=40)
    delta = m.q[m.nodes[0,1]]
    H0 = m.curves[0].evaluate(np.linalg.norm(delta)/m.rest[0,0]-1)[0]*delta[0]/np.linalg.norm(delta)
    ky = CFG['shear_N_m']
    def effective(H):
        return 1/(1/ky+50/(4*H))
    rows = []
    for case,options in cases().items():
        if options['kind']!='pump':
            continue
        with np.load(RUNS/(case+'.npz')) as d:
            r = json.loads(str(d['meta']))[0]
            cell = d['cell']
        freq = 1/r['period']
        k = effective((cell[:,3]-cell[:,5])/2)
        f0 = r['natural_Hz']*np.sqrt(k.mean()/effective(H0))
        h = 2*abs(np.mean((k/k.mean()-1)*np.exp(-2j*np.pi*freq*np.arange(len(k))*.001)))
        rows.append(dict(case=case,command_Hz=freq,mean_Hz=f0,modulation=h,
                         exponent_s=exponent(f0,freq,h)))
    save('parametric.csv',rows)


if __name__=='__main__':
    main()
