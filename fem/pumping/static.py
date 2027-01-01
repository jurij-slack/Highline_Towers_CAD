"""Static scenarios with one physical end law per side and uncertain cell bias."""
import numpy as np

from ..validation.records import records
from ..validation.rig import ENDS, RING, tree
from .fit import save
from .run import SCALED


def reconstruct(a=1., b=1., la=1.56, lb=1.56, offset=0):
    rig = tree(scale=a,preload=1460-offset)
    rig.end['rubber'] = rig.bungee,la
    other = rig.end | dict(rubber=(tree(scale=b).bungee,lb))
    cut = rig.solve(ENDS,end_B=other)[0]['cut_m']
    out = dict(scale_A=a,scale_B=b,rest_A_m=la,rest_B_m=lb,bias_A_log_N=offset,cut_m=cut)
    for state,mass in [('empty',RING),('loaded',74+RING)]:
        rig.c['walker_kg'] = mass
        s = rig.solve(ENDS,cut,end_B=other)[0]
        if s['nodal_residual_N']>1e-5 or s['closure_m']>1e-8:
            raise ArithmeticError('Static closure')
        out[state+'_N'] = s['axial_N'][0]
        out[state+'_sag_m'] = s['sag_m']
        for end in 'AB':
            out[state+'_'+end+'_m'] = s['sections']['end_'+end]['length_m']
    return out


def sweep():
    logs = records()
    def clock(r,index):
        h,m,s = map(int,r.time.split(':'))
        return h*3600+m*60+s+index*r.dt
    start = clock(logs['A'],1224.5)
    times = np.array([clock(logs[k],len(logs[k].y)-250.5)-start for k in 'CE'])
    rows = []
    for offset in (-200,-100,0,100,200):
        for a,b in [(1.,1.),(SCALED,SCALED),(.9,.9),(1.,.75),(.75,1.),(1.,.7)]:
            for la,lb in [(1.56,1.56),(1.5,1.5),(1.62,1.62),(1.5,1.62),(1.62,1.5)]:
                state = reconstruct(a,b,la,lb,offset)
                for drift in (-200,-100,0,100,200):
                    if abs(offset+drift)>200:
                        continue
                    for law in (('linear','step') if drift else ('constant',)):
                        bias = offset+drift*(times/times[-1] if law=='linear' else np.ones(2))
                        c,e = bias+state['loaded_N']
                        err = max(abs(c-2210),abs(e-2200))
                        rows.append(dict(**state,law=law,change_N=drift,C_N=c,E_N=e,
                                         max_error_N=err,compatible=bool(err<=30)))
    save('static.csv',rows)


if __name__=='__main__':
    sweep()
