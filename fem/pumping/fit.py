"""Use only pre-event data. Keep clock and amplitude fixed through the fall."""
import csv
import json

import numpy as np

from ..validation.compare import filter_cell, rms
from ..validation.records import records
from .model import OUT, RUNS
from .run import train

# Last identifiable pre-fall crest terminates each fit. B begins on a plateau.
CRESTS = dict(B475=[0,81,160,239,316,395], B2787=[2320,2396,2475,2554,2633,2712],
              B3822=[3278,3352,3430,3508,3587,3666,3745], C861=[536,617,696,773],
              E847=[316,397,473,546,624,698,775])


def save(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/name).open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=dict.fromkeys(k for row in rows for k in row),
                                lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.10g') if isinstance(v,float) else v for k,v in row.items()})


def extrema(y, peaks):
    return np.array([y[i:j].min() for i,j in zip(peaks,peaks[1:])])


def pump_peaks(y, period):
    # The midpoint of extension follows the 100 ms delay and half a ramp.
    centres = np.rint(1000*(.375+period*(.5+np.arange(10)))).astype(int)
    return np.array([i-780+y[i-780:i+780].argmax() for i in centres])


def fit(logs, bias=0):
    scores = []
    for case, spec in train().items():
        if bias and not case.startswith('chart'):
            continue
        with np.load(RUNS/f'{case}.npz') as h:
            r = json.loads(str(h['meta']))[0]
            if not r['passed'] or any(r['spec'][k]!=v for k,v in spec.items()):
                raise ValueError(f'Check training run {case}')
            y = filter_cell(h['cell_A_N'])+bias
            z,v = h['com_z_m'],h['com_v_m_s']
        t = spec['period']
        peaks = pump_peaks(y,t)
        for event,idx in CRESTS.items():
            rec = logs[event[0]]
            obs = rec.y[:idx[-1]+1]
            a = extrema(obs,idx)
            for start in range(min(4,11-len(idx))):
                p = peaks[start:start+len(idx)]
                last = p[-1]
                clock = last+1000*rec.dt*np.arange(idx[0]-idx[-1],1)
                if clock[0]<0 or last+2000>len(y):
                    continue
                history = rms(np.interp(clock,np.arange(len(y)),y)-obs[idx[0]:])
                high,low = y[p]-obs[idx],extrema(y,p)-a
                growth = rms(np.r_[np.diff(high),np.diff(low)])
                envelope = rms(np.r_[high,low])
                score = np.sqrt((history**2+envelope**2+growth**2)/3)
                # Forecast release clocks using the unbroken no-slip train.
                def turn(x):
                    return (last+1+x[last:last+2000].argmax())*.001
                scores.append(dict(event=event,law='shift' if bias else case.split('_')[0],case=case,
                                   skip=start,period_s=t,stroke_m=spec['stroke'],
                                   score_N=score,history_N=history,envelope_N=envelope,
                                   growth_N=growth,last_ms=last,ascent_s=turn(v),upper_s=turn(z)))
    return scores


def winners(scores):
    return [min((s for s in scores if s['event']==e and s['law']==law),
                key=lambda s:s['score_N']) for e in CRESTS for law in ('chart','scaled','shift')]


def forecasts():
    logs = records()
    scores = fit(logs)+fit(logs,-200)
    save('search.csv',scores)
    chosen = winners(scores)
    save('selected.csv',chosen)
    cases = {}
    growth = []
    for w in chosen:
        spec = train()[w['case']]
        rec = logs[w['event'][0]]
        idx = CRESTS[w['event']]
        with np.load(RUNS/(w['case']+'.npz')) as h:
            y = filter_cell(h['cell_A_N']) - (200 if w['law']=='shift' else 0)
        p = pump_peaks(y,spec['period'])[w['skip']:][:len(idx)]
        for j,(i,k) in enumerate(zip(idx,p)):
            row = dict(event=w['event'],law=w['law'],index=i,peak_N=rec.y[i],sim_peak_N=y[k])
            if j+1<len(idx):
                row.update(min_N=rec.y[i:idx[j+1]].min(),sim_min_N=y[k:p[j+1]].min())
            growth.append(row)
        for phase in ('ascent','upper'):
            release = round(w[phase+'_s']*500)/500
            name = f"{w['event']}_{w['law']}_{phase}"
            cases[name] = spec | dict(release=release,seconds=round(release+14,3),
                                      movie=name in ('B475_scaled_ascent','C861_scaled_upper'))
    save('growth.csv',growth)
    ref = cases['B475_scaled_ascent'] | dict(movie=False)
    with np.load(RUNS/'scaled_330_35.npz') as h:
        cut = json.loads(str(h['meta']))[0]['cut_m']
    for n,us in [(8,5),(8,2.5),(16,5),(32,5)]:
        cases[f'mesh_{n}_{us}'] = ref | dict(n=n,us=us,cut=cut)
    for label,kw in dict(relax=dict(air=False),elastic=dict(air=False,rubber_K=0,web_K=0,us=5),
                         shield=dict(air=dict(shield=.25)),area=dict(air=dict(width=2/(4.05*cut+5))),
                         split=dict(split_ms=1), fast=dict(fade=.004), slow=dict(fade=.020),
                         early=dict(release=ref['release']-.35)).items():
        cases[label] = ref | kw
    for shift in (-.4,.4):
        cases[f'phase_{shift:+.1f}'] = train()['scaled_330_35'] | dict(
            phase_s=shift,seconds=33+shift)
    cases['recontact'] = train()['scaled_330_55'] | dict(release=26.4,seconds=40.4,movie=True)
    cases['recontact_fine'] = cases['recontact'] | dict(us=5,movie=False)
    cases['drag_only'] = ref | dict(rubber_K=0,web_K=0,us=5)
    return cases
