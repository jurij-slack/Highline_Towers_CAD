"""Generate full-equilibrium starts, unbroken pump trains and slip/decay runs."""
import argparse
import json
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from ..bounce.study import POWERS, ledger
from ..fall.study import integer
from .air import Air
from .model import RUNS, occupied

SCALED = .82662
FIELDS = ('com_z_m com_v_m_s ring_z_m ring_v_m_s leash_N foot_N reach_m drive_m_s '
          'end_A_rubber_m end_B_rubber_m leg_J leash_J rubber_branch_J web_branch_J '
          'total_J muscle_work_J positive_J rubber_work_J web_work_J release_J air_J error_J').split()


def integral(p, dt, prior):
    return prior + np.r_[0.,np.cumsum(.5*dt*(p[1:]+p[:-1]))]


def simulate(name, *, period=3.3, stroke=.35, rise=.55, release=None, fade=.010,
             seconds=33., split_ms=2, air=None, movie=False, phase_s=0., **rig):
    spec = dict(period=period,stroke=stroke,rise=rise,release=release,fade=fade,
                seconds=seconds,split_ms=split_ms,air=air,movie=movie,**rig)
    if phase_s:
        # Shift the entire subsequent command during an extended hold. Both
        # clocks must give identical reach and zero speed across the switch.
        spec['phase_s'] = phase_s
        switch = round(1000*(3*period-.5))
        delay = (.1+phase_s)%period
        if not (0 < delay and abs(phase_s)<=.4 and period/2>rise+1.):
            raise ValueError("Phase shift outside the shared hold")
    m = occupied(**rig)
    drag = Air(m, **(air or {}))
    step = integer(.001/m.dt)
    count = integer(seconds*1000)
    slip = seconds+1 if release is None else release
    slip_ms = round(slip*1000)
    control = [period,rise,2600.,fade,slip,.1,stroke]
    if not (0 <= stroke <= .55 and rise>0 and 1.5*stroke/rise <= 2.5):
        raise ValueError("Check stroke or reach speed")
    impulse = m.mass @ m.v
    work = dict.fromkeys(POWERS,0.)
    positive = lost = worst = momentum = foot = web = limiter = 0.
    gap = np.inf
    engagement = None
    events, frames = [], []
    raw = np.array([[np.inf,-np.inf]]*2)
    data = {k:np.empty(count) for k in ['cell_A_N','cell_B_N',*FIELDS]}
    block = split_ms if air is not False else 20
    if block<=0 or (movie and 40%block) or (release is not None and not 0<=release<seconds):
        raise ValueError("Check air split, movie cadence or release")
    for start in range(0,count,block):
        if phase_s and start>=switch:
            control[5] = delay
        if movie and start%40==0:
            frames.append(m.q[:,[0,2]].copy())
        size = min(block,count-start)
        stop = start+size
        half = size*.0005
        stage = int(start>=slip_ms)+int(start>=slip_ms+3000)
        if air is not False:
            impulse[2] += drag.step(m,half,stage)[0]
        h = m.advance(size*step,pump=control)[0]
        if start==0:
            zero = sum(v[0] for k,v in h.items() if k.endswith('_J'))
        ledger(m,h,impulse,work,zero)
        h['positive_J'] = integral(np.maximum(0,h['muscle_W']),m.dt,positive)
        h['release_J'] = integral(h['release_W'],m.dt,lost)
        positive, lost = h['positive_J'][-1], h['release_J'][-1]
        h['air_J'] = np.full(size*step+1,float(drag.loss))
        h['error_J'] += h['release_J'] + drag.loss
        if air is not False:
            dp,de = drag.step(m,half,stage)
            impulse[2] += dp
            h['air_J'][-1] += de
            h['total_J'][-1] -= de
            h['com_v_m_s'][-1], h['ring_v_m_s'][-1] = m.v[[-1,m.ring],2]
        worst = max(worst,abs(h['error_J']).max())
        momentum = max(momentum,*(abs(h[f'residual_{a}_Ns']).max() for a in 'ENU'))
        for path in m.names:
            if path.endswith(('internal','external')):
                limiter = max(limiter,h[path+'_max_N'].max())
            elif not path.endswith('rubber'):
                web = max(web,h[path+'_max_N'].max())
        foot = max(foot,h['foot_N'].max())
        on = h['foot_N']>0
        if on.any():
            gap = min(gap,(h['com_z_m']-h['ring_z_m'])[on].min())
        for i in np.flatnonzero(on[1:]!=on[:-1])+1:
            events.append(dict(time_s=start*.001+i*m.dt,kind='land' if on[i] else 'open',
                               **{k:h[k][i] for k in FIELDS[:7]+['leg_J']}))
        if engagement is None and np.any(h['leash_N']>0):
            engagement = start*.001+np.argmax(h['leash_N']>0)*m.dt
        for j,key in enumerate(('cell_A_N','cell_B_N')):
            y = h[key]
            raw[j] = min(raw[j,0],y.min()),max(raw[j,1],y.max())
            data[key][start:stop] = (.5*(y[:-1]+y[1:])).reshape(-1,step).mean(1)
        for k in FIELDS:
            data[k][start:stop] = h[k][step::step]
    report = dict(case=name,spec=spec,cut_m=m.standing['cut_m'],initial_J=zero,
                  max_error_J=worst,final_error_J=h['error_J'][-1],momentum_Ns=momentum,
                  min_A_N=raw[0,0],max_A_N=raw[0,1],min_B_N=raw[1,0],max_B_N=raw[1,1],
                  max_foot_N=foot,min_gap_m=gap,limiter_N=limiter,web_peak_N=web,
                  engagement_s=engagement,transitions=len(events),work_J=work['muscle'],
                  rubber_J=work['rubber'],web_J=work['web'],release_J=lost,air_J=drag.loss,
                  passed=bool(worst<=2.5 and momentum<=.001 and gap>0))
    spatial = list(drag.rows())
    if movie:
        data.update(frames=np.stack(frames),nodes=m.nodes,ring=m.ring)
    meta = json.dumps([report,events,spatial],default=float,allow_nan=False)
    np.savez(RUNS/f'{name}.npz',meta=meta,**data)
    print(name,round(worst,5),round(gap,3),round(foot),len(events),engagement,report['passed'],flush=True)


def train():
    return {f'{label}_{round(t*100)}_{round(s*100)}':
            dict(period=t,stroke=s,scale=factor,seconds=10*t)
            for label,factor in [('chart',1.),('scaled',SCALED)]
            for t in (3.2,3.3,3.4) for s in (.25,.35,.45,.55)}


def execute(item):
    simulate(item[0],**item[1])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('train','falls'))
    parser.add_argument('names',nargs='*')
    parser.add_argument('--jobs',type=int,default=6)
    args = parser.parse_args()
    RUNS.mkdir(parents=True,exist_ok=True)
    if args.stage=='train':
        cases = train()
    else:
        from .fit import forecasts
        cases = forecasts()
    with ProcessPoolExecutor(args.jobs, mp_context=multiprocessing.get_context("spawn")) as pool:
        list(pool.map(execute,[(k,cases[k]) for k in args.names or cases]))
