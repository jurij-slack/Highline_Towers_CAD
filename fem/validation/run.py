"""Full rate closure, dynamics and decimation for the tree experiment."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from ..bounce.model import kernel
from ..bounce.study import POWERS, ledger
from ..fall.study import integer
from .drag import coefficients, drag_step
from .rig import ENDS, tree, OUT, fit_cut, fit_scale, prepare

RUNS = OUT/"runs"


def simulate(item):
    name, spec = item
    args = spec.copy()
    seconds = args.pop('seconds', 26)
    air = args.pop('air', None)
    split = args.pop('split_ms', 2) if air else 100
    m = prepare(**args)
    if air:
        coeff = coefficients(m, *air)
    loss = 0.
    step = integer(.001/m.dt)
    count = integer(seconds*1000)*step
    impulse = m.mass @ m.v
    work = dict.fromkeys(POWERS, 0.)
    peak = minimum = None
    worst = momentum = limiter = web_peak = 0.
    engagement = None
    values = []
    for start in range(0, count, split*step):
        size = min(count-start, split*step)
        if air:
            dp, de = drag_step(m, coeff, size*m.dt/2)
            impulse[2] += dp
            loss += de
        h = m.advance(size)[0]
        if start == 0:
            zero = sum(v[0] for k,v in h.items() if k.endswith("_J")) + loss
        ledger(m, h, impulse, work, zero)
        h['error_J'] += loss
        if air:
            h['air_work_J'] = np.full(size+1, loss)
            dp, de = drag_step(m, coeff, size*m.dt/2)
            impulse[2] += dp
            loss += de
            h['air_work_J'][-1] = loss
            h['total_J'][-1] -= de
            h['com_v_m_s'][-1] = m.v[-1, 2]
        worst = max(worst, abs(h['error_J']).max())
        for axis in 'ENU':
            momentum = max(momentum, abs(h[f'residual_{axis}_Ns']).max())
        for path in m.names:
            if path.endswith(('external','internal')):
                limiter = max(limiter, h[path+'_max_N'].max())
            elif not path.endswith('rubber'):
                web_peak = max(web_peak, h[path+'_max_N'].max())
        y = h["cell_A_N"]
        peak = max(peak or -np.inf, y.max())
        minimum = min(np.inf if minimum is None else minimum, y.min())
        if engagement is None and np.any(h['leash_N']>0):
            engagement = (start+np.argmax(h['leash_N']>0))*m.dt
        # Mean tension over each ms. State and ledger at bin end.
        bins = (.5*(y[:-1]+y[1:])).reshape(-1,step).mean(1)
        fields = ['com_z_m','com_v_m_s','ring_z_m','leash_N','total_J',
                  'muscle_work_J','rubber_work_J','web_work_J','error_J']
        if air:
            fields.append('air_work_J')
        values.append(np.column_stack([bins]+[h[k][step::step] for k in fields]))
    params = dict(n=m.n, us=m.c['step_us'], seconds=seconds, mass=m.c['walker_kg'],
                  leash_m=m.c['leash_m'], scale=1., rubber_K=0., web_K=0.,
                  rubber_tau=m.c['rubber_tau']) | spec
    report = dict(case=name, **params, cut_m=m.standing['cut_m'], initial_J=zero, air_J=loss,
                  max_error_J=worst, final_error_J=h['error_J'][-1], momentum_Ns=momentum,
                  min_N=minimum, max_N=peak, limiter_N=limiter, web_peak_N=web_peak,
                  off_s=m.off[0], engagement_s=engagement,
                  **{k+'_J':work[k] for k in ['muscle','rubber','web']},
                  passed=bool(worst<=2.5 and momentum<=.001))
    np.savez(RUNS/f'{name}.npz', report=json.dumps(report,default=float,allow_nan=False),
             **dict(zip(['cell_N',*fields], np.vstack(values).T)))
    print(name, round(worst,5), round(minimum), round(peak), report['passed'], flush=True)


def cases():
    scaled = dict(scale=fit_scale())
    long = dict(preload=200., cut=fit_cut())
    cases = dict(chart={}, long=long, soft=scaled)
    for k in [700, 2000, 4000, 8000, 12000]:
        cases[f'k{k}'] = scaled | dict(rubber_K=k)
    cases['both'] = scaled | dict(rubber_K=700, web_K=120000)
    cases['web'] = scaled | dict(web_K=120000)
    for n, us in [(8,5),(8,2.5),(16,5),(32,5)]:
        cases[f'elastic_{n}_{us}'] = scaled | dict(n=n,us=us)
    for u in (3,5,7):
        cases[f'entry_chart_{u}'] = dict(incoming=u, seconds=14)
        cases[f'entry_soft_{u}'] = scaled | dict(incoming=u, seconds=14)
    fit = scaled | dict(rubber_K=4800)
    cases['chart_E'] = dict(excess=500., seconds=38)
    cases['soft_E'] = scaled | dict(excess=500., seconds=38)
    cases.update(train=fit | dict(seconds=52),
                 large=fit | dict(excess=650.),
                 holdout=fit | dict(excess=500., seconds=38),
                 small=fit | dict(excess=100.),
                 fast=scaled | dict(rubber_K=9600, rubber_tau=.04),
                 slow=scaled | dict(rubber_K=2400, rubber_tau=.16),
                 chart_loss=dict(rubber_K=4800),
                 long_loss=long | dict(rubber_K=4800))
    for k in (4200, 4600, 5000, 5400):
        cases[f'k{k}'] = scaled | dict(rubber_K=k)
    for u in (1,3,5,7):
        cases[f'fall_{u}'] = fit | dict(incoming=u, seconds=17)
    for load in (10,30,50):
        for speed in (1,3,5):
            cases[f'open_{load}_{speed}'] = fit | dict(
                release_kg=load, upward=speed, seconds=17, web_K=120000)
    for n, us in [(8,5),(8,2.5),(16,5),(32,5)]:
        cases[f'fit_{n}_{us}'] = fit | dict(n=n,us=us)
    for label, air in [('body',(.6,0)), ('drag',(.6,.03)), ('high',(1.2,.06))]:
        cases[label] = scaled | dict(air=air)
    cases['drag_fine'] = cases['drag'] | dict(split_ms=1)
    cases['drag_fit'] = fit | dict(air=(.6,.03))
    cases['drag_large'] = cases['drag'] | dict(excess=500)
    cases['drag_refit'] = scaled | dict(rubber_K=4400, air=(.6,.03))
    ref = cases['open_50_5']
    for n, us in [(8,5),(8,2.5),(16,5),(32,5)]:
        cases[f'catch_{n}_{us}'] = ref | dict(n=n,us=us)
    for key, kw in dict(short=dict(leash_m=1.2), length=dict(leash_m=1.3),
                        light=dict(mass=73), heavy=dict(mass=75),
                        tuck=dict(gap=.45), no_web=dict(web_K=0),
                        elastic=dict(rubber_K=0,web_K=0),
                        air=dict(air=(.6,.03)), original=dict(scale=1.)).items():
        cases['catch_'+key] = ref | kw
    cases['catch_fine_elastic'] = cases['catch_elastic'] | dict(us=2.5)
    cases['catch_air_fine'] = cases['catch_air'] | dict(split_ms=1)
    cases['drag_4200'] = cases['drag_refit'] | dict(rubber_K=4200)
    cases['drag_4000'] = cases['drag_refit'] | dict(rubber_K=4000)
    for load in (30,50):
        for speed in (1,3,5):
            cases[f'air_{load}_{speed}'] = cases[f'open_{load}_{speed}'] | dict(
                air=(.6,.03), rubber_K=4200)
    for key in ('k4600','k5000','drag_4000','drag_4200','drag_refit'):
        cases[key]['seconds'] = 52
    cases['air_holdout'] = cases['drag_refit'] | dict(excess=500., seconds=38)
    cases['air_release'] = cases['air_30_5'] | dict(rubber_K=4400)
    cases['air_refined'] = cases['air_30_5'] | dict(n=16, us=5, split_ms=1)
    cut = tree(**scaled).solve(ENDS)[0]['cut_m']
    for spec in cases.values():
        if spec.get('n',8) > 8:
            spec['cut'] = cut
    return cases


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('names',nargs='*')
    parser.add_argument('--jobs',type=int,default=5)
    args = parser.parse_args()
    RUNS.mkdir(parents=True,exist_ok=True)
    spec = cases()
    kernel()
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(simulate, [(k,spec[k]) for k in args.names or spec]))
