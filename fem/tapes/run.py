"""Common clocks for the B475 comparisons and controlled lateral experiments."""
import argparse
import json
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from ..bounce.study import POWERS, ledger
from ..fall.study import integer
from ..pumping.air import Air
from ..pumping.run import integral
from .model import CUT, RUNS, install, layout

SEEDS = [11,22,33]
CLOCK = dict(ascent=19.468,upper=20.400)
DEFAULT = dict(regular=layout(), **{f'i{s}':layout(s) for s in SEEDS})
CONFIG = dict(bare=((),()), **DEFAULT, free=layout(mu=0.), rough=layout(mu=.25),
              locked=layout(fixed=True), i11free=layout(11,mu=0.),
              i11rough=layout(11,mu=.25), i11locked=layout(11,fixed=True))


def cases():
    cases = {}
    for kind in CLOCK:
        for name in CONFIG:
            cases[kind+'_'+name] = dict(kind=kind, name=name)
    for name in ('regular','bare','i11'):
        cases['shade_'+name] = dict(kind='ascent',name=name,shield=.25)
    for n,us in [(40,5),(40,2.5),(32,5),(60,5)]:
        cases[f'grid_{n}_{us}'] = dict(kind='ascent',name='i11',n=n,us=us)
    for name in ('bare',*DEFAULT,'rough','locked'):
        for freq in (0.,7.73,8.06):
            cases[f'wave{freq:g}_'+name] = dict(kind='wave',name=name,freq=freq)
    for name in DEFAULT:
        cases['elastic_'+name] = dict(kind='wave',name=name,elastic=True)
    for n,us in [(40,5),(60,5)]:
        for name in ('regular','i11'):
            for freq in (0.,7.73):
                cases[f'refine{freq:g}_{name}_{n}'] = dict(
                    kind='wave',name=name,n=n,us=us,freq=freq)
    for name in DEFAULT:
        for freq in (0.,1.88,7.73):
            cases[f'fine{freq:g}_'+name] = dict(kind='wave',name=name,n=120,us=5,freq=freq)
        cases['wave1.88_'+name] = dict(kind='wave',name=name,freq=1.88)
    for name in ('regular','i11','bare'):
        cases['dense_'+name] = dict(kind='ascent',name=name,n=80,us=5)
    cases['legacy'] = dict(kind='ascent',name='bare',n=8)
    return cases


def simulate(case,kind,name,n=40,us=10,shield=1.,freq=0.,elastic=False,seconds=None):
    sides = CONFIG[name]
    if elastic:
        sides = layout(None if name=='regular' else int(name[1:]),mu=0.)
    m = install(sides,n,us,elastic)
    wave = kind=='wave'
    release = CLOCK.get(kind,100.)
    count = integer(1000*(seconds or (8. if wave else release+14)))
    stride = integer(.001/m.dt)
    control = [3.3,.55,2600.,.010,release,.1,0. if wave else .35]
    drag = Air(m,shield=shield)
    initial = m.tapes.copy()
    # Smooth patch on A main. Set pulse energy exactly or normalize applied force.
    ids = m.nodes[3,1:-1]
    patch = np.exp(-.5*((np.arange(1,n)*CUT/n-6.2)/1.)**2)
    if wave and not freq:
        m.v[ids,1] = patch*np.sqrt(1./(m.mass[ids] @ patch**2))
    impulse = m.mass @ m.v
    work = dict.fromkeys(POWERS,0.)
    positive = lost = worst = momentum = limiter = web = contact = 0.
    forced = friction = main = backup = 0.
    gap = np.inf
    low, high = np.inf, -np.inf
    data = np.empty((count,3))
    frames, labels, history = [], [], []
    step_ms = 2
    for start in range(0,count,step_ms):
        if wave or start%10==0:
            frames.append(np.array([m.q,m.v],dtype='f4'))
            labels.append(m.tapes[:,[2,7,8]].copy())
        stage = int(start>=round(release*1000))+int(start>=round(release*1000)+3000)
        if freq:
            dp = (.002*.8*np.sin(2*np.pi*freq*start*.001))*patch/patch.sum()
            dv = dp/m.mass[ids]
            forced += dp @ (m.v[ids,1]+.5*dv)
            impulse[1] += dp.sum()
            m.v[ids,1] += dv
        if not wave:
            impulse[2] += drag.step(m,.001,stage)[0]
        h = m.advance(step_ms*stride,pump=control)[0]
        if start==0:
            zero = sum(v[0] for k,v in h.items() if k.endswith('_J'))
            tape0 = h['tape_J'][0] if len(initial) else 0.
        ledger(m,h,impulse,work,zero)
        positive = integral(np.maximum(0,h['muscle_W']),m.dt,positive)[-1]
        loss = integral(h['release_W'],m.dt,lost)
        lost = loss[-1]
        h['error_J'] += loss + drag.loss - forced
        tape = 0.
        if len(initial):
            d = friction+h['slip_loss'].cumsum()
            a = main+h['main_work'].cumsum()
            b = backup+h['backup_work'].cumsum()
            contact = max(contact,abs(a+b+d+h['tape_J']-tape0).max())
            h['error_J'] += d
            friction,main,backup,tape = d[-1],a[-1],b[-1],h['tape_J'][-1]
        worst = max(worst,abs(h['error_J']).max())
        momentum = max(momentum,*(abs(h[f'residual_{a}_Ns']).max() for a in 'ENU'))
        for j in (1,2,10,11):
            limiter = max(limiter,h[m.names[j]+'_max_N'].max())
        for j in (3,4,5,6,7,8):
            web = max(web,h[m.names[j]+'_max_N'].max())
        on = h['foot_N']>0
        if on.any():
            gap = min(gap,(h['com_z_m']-h['ring_z_m'])[on].min())
        low,high = min(low,h['cell_A_N'].min()),max(high,h['cell_A_N'].max())
        for j,key in enumerate(('cell_A_N','cell_B_N','A_N_N')):
            y = h[key]
            data[start:start+step_ms,j] = (.5*(y[:-1]+y[1:])).reshape(-1,stride).mean(1)
        total = h['total_J'][-1]
        if not wave:
            dp,de = drag.step(m,.001,stage)
            impulse[2] += dp
            total -= de
        history.append([total,work['muscle'],positive,work['web'],work['rubber'],lost,
                        drag.loss,forced,friction,main,backup,tape,h['error_J'][-1]])
    spatial = list(drag.rows())
    report = dict(case=case,kind=kind,name=name,n=n,us=us,shield=shield,freq=freq,
                  elastic=elastic,release=release,zero=zero,tape0=tape0,error_J=worst,
                  momentum_Ns=momentum,contact_J=contact,min_A_N=low,max_A_N=high,
                  web_N=web,limiter_N=limiter,gap_m=gap,
                  passed=bool(worst<=2.5 and momentum<=.001 and gap>0))
    meta = json.dumps([report,spatial],default=float,allow_nan=False)
    np.savez(RUNS/f'{case}.npz',meta=meta,history=history,cell=data,frames=frames,
             labels=labels,initial=initial,tapes=m.tapes,nodes=m.nodes,rest=m.rest,
             mass=m.mass,ring=m.ring)
    print(case,round(worst,7),round(contact,7),round(momentum,9),round(friction,6),
          round(high),report['passed'],flush=True)


def execute(item):
    simulate(item[0],**item[1])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('names',nargs='*')
    parser.add_argument('--jobs',type=int,default=6)
    args = parser.parse_args()
    RUNS.mkdir(parents=True,exist_ok=True)
    spec = cases()
    with ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context("spawn")) as pool:
        list(pool.map(execute,[(k,spec[k]) for k in args.names or spec]))
