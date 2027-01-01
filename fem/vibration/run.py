"""Nonlinear tests. Times in seconds, microsteps in us, loads in SI."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing

import numpy as np
from scipy.signal import chirp

from ..bounce.model import kernel
from ..tapes.run import CLOCK, integrate, store
from .model import CFG, RUNS, Modes, build


def cases():
    runs = {}
    for seed in [0,11]:
        for phase,t in CLOCK.items():
            runs[f'{phase}_{seed}'] = dict(kind='fall',release=t,seed=seed,seconds=t+14)
        for period in CFG['pump_period_s']:
            for stroke in CFG['stroke_m']:
                runs[f'p{period}_{stroke}_{seed}'] = dict(
                    kind='pump',seed=seed,period=period,stroke=stroke,
                    seconds=period*(24 if period<3 else 15))
        runs[f'control_{seed}'] = dict(kind='pump',stroke=0.,seed=seed,seconds=50.)
        runs[f'elastic_{seed}'] = dict(kind='pump',seed=seed,period=2.14,seconds=51.36,elastic=True)
    runs['planar'] = dict(runs['ascent_0'],speed=0.)
    for seed in [0,11]:
        runs[f'long_{seed}'] = dict(kind='pump',seed=seed,period=2.14,seconds=128.4,
                                   speed=.001,sample=20)
        for kind in ['pulse','sweep','noise','combined']:
            runs[f'{kind}_{seed}'] = dict(kind=kind,seed=seed,force=.8,hz=4.158,
                                         seconds=40.,sample=4)
        runs[f'free_{seed}'] = dict(kind='pulse',seed=seed,elastic=True,seconds=40.,sample=4)
        for hz in [4.089,4.158]:
            for force in [.04,.8]:
                runs[f'tone{hz}_{force}_{seed}'] = dict(kind='tone',seed=seed,hz=hz,
                                                        force=force,seconds=32.,sample=4)
    for mode in [0,1,2,4]:
        runs[f'mode{mode}'] = dict(kind='mode',mode=mode,elastic=True,speed=.0001,seconds=36.)
    for n,us in [(40,5),(60,5),(80,5)]:
        runs[f'refine{n}'] = dict(kind='tone',hz=4.158,force=.8,n=n,us=us,seconds=16.,sample=4)
    runs['phase'] = dict(runs['long_0'],displaced=True)
    runs['small'] = dict(runs['p2.14_0.35_0'],speed=.001)
    runs['fine_pump'] = dict(runs['p2.14_0.35_0'],n=60,us=5)
    runs['fine_time'] = dict(runs['p2.14_0.35_0'],us=5)
    return runs


def simulate(item):
    case,options = item
    run(case,**options)


def run(case,kind,seed=0,n=40,us=10,seconds=32.,period=3.3,stroke=.35,release=1000.,
        speed=.01,elastic=False,mode=0,hz=0.,force=0.,sample=10,displaced=False):
    cfg = locals().copy()
    pump = kind in ('pump','fall')
    m = build(seed,n=n,us=us,elastic=elastic,law='free' if elastic else 'low')
    control = [period,.55,2600.,.010,release,.1,stroke if pump else 0.]
    count = round(seconds*1000)
    drive = None
    if pump or kind=='mode':
        d = Modes(m,limit=4)
        shape = d.phi[:,:,mode]
        m.v[:] = shape*speed/abs(shape).max()
        if displaced:
            m.q += m.v/(2*np.pi*d.f[mode])
            m.v.fill(0.)
        cfg['natural_Hz'] = d.f[mode]
    else:
        ids = m.nodes[3,1:-1]
        patch = np.exp(-.5*(np.arange(1,n)*m.cut/n-6.2)**2)
        direction = np.array([0.,1.,0.])
        if kind=='pulse':
            m.v[ids,1] = patch/np.sqrt(m.mass[ids]@patch**2)
        else:
            t = np.arange(0,count,2)*.001
            signal = np.sin(2*np.pi*hz*t)
            if kind=='sweep':
                signal = chirp(t,.1,seconds,18,phi=-90)
            if kind=='noise':
                rng = np.random.default_rng(3305)
                signal = sum(np.cos(2*np.pi*f*t+p) for f,p in
                             zip(np.linspace(.1,18,180),rng.uniform(0,2*np.pi,180)))/np.sqrt(180)
            if kind in ('sweep','noise','combined'):
                direction = np.array([0,1,1])/np.sqrt(2)
            def drive(start):
                return ids,.002*force*signal[start//2]*patch[:,None]/patch.sum()*direction
    fields = integrate(m,count,control,air=pump and not elastic,drive=drive,
                       sample=sample,vectors=True)
    store(RUNS,cfg,fields)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('names',nargs='*')
    parser.add_argument('--jobs',type=int,default=6)
    args = parser.parse_args()
    RUNS.mkdir(parents=True,exist_ok=True)
    spec = cases()
    kernel()
    with ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context("spawn")) as pool:
        list(pool.map(simulate,[(k,spec[k]) for k in args.names or spec]))
