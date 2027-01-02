"""Integrate from rest. Keep microstep audit maxima and compact local histories."""
import argparse
import csv
import json
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from ..fall.study import balance, integer
from ..pumping.air import Air
from .model import RUNS, prepare

SIGNALS = ('com_z_m ring_z_m com_v_m_s ring_v_m_s foot_N leash_N hand_N seat_N '
           'seat_y_N active_N leash_J seat_J walker_G_J line_G_J total_J').split()
WORK = 'muscle positive pull lift web rubber release grip cushion lateral'.split()
LOSS = WORK[4:]
COLUMNS = SIGNALS + WORK + 'air slide eyes residual dy dx'.split()


def selection():
    with (RUNS.parents[1]/'results33c/selected.csv').open() as f:
        return {r['event']:r for r in csv.DictReader(f) if r['law']=='scaled'}


def cases():
    spec = {}
    for seed in [0,11]:
        for j,key in enumerate('ABC'):
            spec[key+str(seed)] = dict(seed=seed,rebound=j,seconds=77 if seed==0 else 35)
        spec['D'+str(seed)] = dict(posture='seat',seed=seed,seconds=52 if seed==0 else 26)
    for name,change in dict(early=dict(wait=.12),late=dict(wait=1.05),slowGrip=dict(speed=.01),
                            limited=dict(reach=1.215),miss=dict(reach=1.15),fast=dict(duration=.8),
                            slow=dict(duration=1.65),weak=dict(cap=700),strong=dict(cap=2300),
                            soft=dict(seat_k=12000),hard=dict(seat_k=48000),
                            lowD=dict(seat_c=100),highD=dict(seat_c=1100),
                            ascent=dict(release=19.468),small=dict(stroke=.25),
                            original=dict(chart=True),shade=dict(shield=.25),
                            noAir=dict(air=False),time5=dict(us=5),time2=dict(us=2.5),
                            mesh32=dict(n=32,us=5),mesh60=dict(n=60,us=5)).items():
        spec[name] = dict(seconds=33)|change
    for exc in (300,500,650):
        for posture in ('hang','seat'):
            if exc==300 and posture=='seat':
                continue
            spec[f'{posture}{exc}'] = dict(posture=posture,excess=exc,seconds={300:52,500:39,650:28}[exc])
    for name,change in dict(r4800=dict(rubber=4800,air=False),prior=dict(rubber=700,air=False),
                            lowK=dict(rubber=3600),highK=dict(rubber=5200),
                            shortTau=dict(rubber=8800,tau=.04),longTau=dict(rubber=2200,tau=.16),
                            drag=dict(rubber=0,web=0),elastic=dict(air=False,rubber=0,web=0,
                            free=True,seat_c=0),bareSeat=dict(seat_c=0),
                            softLoss=dict(seat_k=12000,seat_c=1100)).items():
        spec[name] = dict(posture='seat',seconds=52)|change
    for name in ['r4800','lowK','softLoss','drag']:
        spec['E_'+name] = spec[name] | dict(seconds=39,excess=500)
    for event,r in selection().items():
        if event=='B475':
            continue
        for j,key in enumerate('ABC'):
            release = round(float(r['upper_s'])*500)/500
            spec[key+event] = dict(period=float(r['period_s']),stroke=float(r['stroke_m']),
                                   release=release,rebound=j,seconds=round(release+14,3))
    spec.update(lightGrip=dict(grip_c=100.,seconds=33),heavyGrip=dict(grip_c=700.,seconds=33),
                ascentA=dict(release=19.468,rebound=0,seconds=33),
                ascentC=dict(release=19.468,rebound=2,seconds=33))
    return spec


def integrate(m,control,seconds,air=True,shield=1.,movie=False):
    dt = m.dt
    stride = integer(.001/dt)
    drag = Air(m,shield=shield)
    impulse = m.mass @ m.v
    blocks = integer(seconds*500)
    history = np.empty((blocks,len(COLUMNS)))
    cells = np.empty((2*blocks,2))
    frames = []
    accum = np.zeros(len(WORK))
    worst = momentum = slide = eye_work = eye_error = 0.
    independent = np.zeros(3)
    defects = np.zeros(3)
    gap = np.inf
    minimum,maximum = np.inf,0.
    peaks = np.zeros(4)
    jumps = np.zeros(3)
    for i in range(blocks):
        if movie and i%10==0:
            frames.append(m.q.astype('f4'))
        stage = int(.002*i>=control[4])+int(.002*i>=control[4]+3)
        if air:
            impulse[2] += drag.step(m,.001,stage)[0]
        h = m.advance(2*stride,pump=control)[0]
        balance(m,h,impulse)
        E = h['total_J']
        if not i:
            zero,tape0 = E[0]+drag.loss,h['tape_J'][0]
            seat0,leash0 = h['seat_J'][0],h['leash_J'][0]
        h['positive_W'] = np.maximum(0,h['muscle_W'])
        h['lift_W'] = np.maximum(0,h['pull_W'])
        p = np.array([h[key+'_W'] for key in WORK])
        work = np.cumsum((p[:,1:]+p[:,:-1])*(.5*dt),axis=1)+accum[:,None]
        accum = work[:,-1].copy()
        d = slide+h['slip_loss'].cumsum()
        pair = eye_work+(h['main_work']+h['backup_work']).cumsum()
        eye_error = max(eye_error,abs(pair+d+h['tape_J']-tape0).max())
        slide,eye_work = d[-1],pair[-1]
        error = E[1:]-zero+work[4:].sum(axis=0)+drag.loss+d[1:]-work[0]-work[2]
        worst = max(worst,abs(error).max())
        momentum = max(momentum,*(abs(h[f'residual_{a}_Ns']).max() for a in 'ENU'))
        # Independent nodal work from displacement increments, no velocity quadrature.
        z = h['com_z_m']-h['ring_z_m']
        dz = np.diff(z)
        loads = np.array([h['hand_N'],h['seat_N'],h['leash_N']])
        increments = np.array([dz,dz,np.diff(h['distance_m'])])
        independent += (.5*(loads[:,1:]+loads[:,:-1])*increments).sum(axis=1)
        defects = np.maximum(defects,abs(independent+[
            accum[7]-accum[2],accum[8]+h['seat_J'][-1]-seat0,leash0-h['leash_J'][-1]]))
        peaks = np.maximum(peaks,[abs(loads[0]).max(),loads[1].max(),loads[2].max(),
                                   abs(h['active_N']).max()])
        jumps = np.maximum(jumps,abs(np.diff(loads)).max(axis=1))
        if (h['foot_N']>0).any():
            gap = min(gap,z[h['foot_N']>0].min())
        minimum = min(minimum,h['cell_A_N'].min())
        maximum = max(maximum,h['cell_A_N'].max())
        for j,k in enumerate(('cell_A_N','cell_B_N')):
            y = h[k]
            cells[2*i:2*i+2,j] = (.5*(y[1:]+y[:-1])).reshape(2,stride).mean(1)
        if air:
            dp,de = drag.step(m,.001,stage)
            impulse[2] += dp
            E[-1] -= de
        h['com_v_m_s'][-1],h['ring_v_m_s'][-1] = m.v[[-1,m.ring],2]
        dx,dy,_ = m.q[-1]-m.q[m.ring]
        history[i] = [*(h[k][-1] for k in SIGNALS),*accum,drag.loss,slide,
                      h['tape_J'][-1],error[-1],dy,dx]
    meta = m.mount.info() | dict(zero=zero,error_J=worst,momentum_Ns=momentum,
        eyes_J=eye_error,hand_defect_J=defects[0],seat_defect_J=defects[1],
        leash_defect_J=defects[2],min_A_N=minimum,max_A_N=maximum,
        hand_N=peaks[0],seat_N=peaks[1],leash_N=peaks[2],active_N=peaks[3],
        hand_step_N=jumps[0],seat_step_N=jumps[1],leash_step_N=jumps[2],
        travel_m=m.tapes[:,7].sum(),eye_loss=m.tapes[:,8].sum(),
        drag_loss=drag.stats[:,0].sum(),fast_J=drag.stats[:,1].sum(),
        passed=bool(worst<=2.5 and momentum<=.001 and gap>0))
    return dict(history=history,cells=cells,nodes=m.nodes,ring=m.ring,frames=np.array(frames)),meta


def execute(item):
    name,opts = item
    args = opts.copy()
    run = {k:args.pop(k) for k in ('seconds','air','shield') if k in args}
    m,control = prepare(**args)
    data,meta = integrate(m,control,**run,movie=name in ('A0','B0','C0','B11'))
    meta.update(case=name,spec=opts,n=m.n,us=m.c['step_us'],release=control[4],
                stroke=control[6],rubber=m.c['rubber_K'],tau=m.c['rubber_tau'])
    np.savez(RUNS/f'{name}.npz',meta=json.dumps(meta,allow_nan=False,default=float),**data)
    print(name,meta['passed'],meta['grab'],meta['seated'],meta['error_J'],meta['momentum_Ns'],flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('names',nargs='*')
    parser.add_argument('--jobs',type=int,default=6)
    args = parser.parse_args()
    RUNS.mkdir(parents=True,exist_ok=True)
    spec = cases()
    with ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context('spawn')) as pool:
        list(pool.map(execute,[(k,spec[k]) for k in args.names or spec]))
