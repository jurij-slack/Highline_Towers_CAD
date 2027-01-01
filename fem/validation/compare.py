"""Common metrics on experimental samples and solver cell histories."""
import json

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.signal import find_peaks

from .records import analyse, cycles, decay, pulse, records, save, windows
from .run import RUNS, cases
from .static import reconstruction


def trace(name):
    with np.load(RUNS/f'{name}.npz') as f:
        return json.loads(str(f['report'])), f['cell_N']


def audit(name, spec):
    r, raw = trace(name)
    if any(r[k]!=v for k,v in json.loads(json.dumps(spec)).items()):
        raise ValueError(f'Stale settings for {name}')
    if r['passed'] != (r['max_error_J'] <= 2.5 and r['momentum_Ns'] <= .001):
        raise ValueError(f'Inconsistent screen for {name}')
    with np.load(RUNS/f'{name}.npz') as h:
        residual = h['total_J'] - r['initial_J'] - h['muscle_work_J']
        for k in ('rubber','web','air'):
            if k+'_work_J' in h:
                d = h[k+'_work_J']
                if np.any(np.diff(d)<0) or not np.isclose(d[-1],r[k+'_J']):
                    raise ValueError(f'Invalid {k} loss for {name}')
                residual += d
        if (len(raw)!=round(r['seconds']*1000) or
                not np.allclose(residual,h['error_J'],atol=1e-8,rtol=0) or
                abs(residual).max()>r['max_error_J']+1e-8):
            raise ValueError(f'Invalid ledger for {name}')
    return r, raw


def filter_cell(raw, width=41):
    return uniform_filter1d(raw, width, mode='nearest')


def modes(y):
    p = np.r_[0, find_peaks(y, distance=2400,prominence=10)[0]]
    return p, cycles(y,p)


def fall_metrics(y, incoming):
    # The first broad maximum after the aerial phase. Exclude prior compression.
    lo, hi = (3800,5600) if incoming else (1200,2800)
    i = lo+y[lo:hi].argmax()
    previous = y[:2000].argmax() if incoming else 0
    p = [i]
    while p[-1]+4000 < len(y):
        left = p[-1]+2600
        p.append(left+y[left:p[-1]+4000].argmax())
    a = cycles(y,p)
    return dict(peak_s=(i+.5)*.001, **pulse(y,.001,previous,i,p[1]),
                second_N=y[p[2]], first_amp_N=a[0], last_amp_N=a[-1],
                delta=decay(a), cycles=len(a)), i


def rms(a):
    return np.sqrt(np.mean(np.square(a)))


def compare():
    data = records()
    events = analyse(data)
    reconstruction()
    energy, losses, falls, scores, checks = [], [], [], [], []
    calibration = []
    for name,spec in cases().items():
        r,raw = audit(name, spec)
        energy.append(r)
        if not r['passed']:
            continue
        y = filter_cell(raw)
        if 'incoming' not in spec and 'release_kg' not in spec:
            p,a = modes(y)
            if name in ('k4600','train','k5000','drag_4000','drag_4200','drag_refit'):
                observed = next(a[1:] for key,_,_,a in windows(data) if key=='C')
                simulated = a[:len(observed)]
                calibration.append(dict(case=name,K_N=spec['rubber_K'],air='air' in spec,
                                        delta=decay(simulated),error=decay(simulated)-decay(observed),
                                        envelope_rms_N=rms(observed-simulated)))
            losses.append(dict(case=name,n=spec.get('n',8),us=spec.get('us',10),
                               K_N=spec.get('rubber_K',0),tau_s=spec.get('rubber_tau',.08),
                               period_s=np.diff(p).mean()/1000,cycles=len(a),delta=decay(a),
                               delta7=decay(a[:7]),late=decay(a[1:]),
                               first_N=a[0],last_N=a[-1],error_J=r['max_error_J']))
            continue
        if r['engagement_s'] is None or r['off_s']<0:
            continue
        incoming = 'incoming' in spec
        metrics,i = fall_metrics(y,incoming)
        row = dict(case=name,**metrics)
        for width in (1,101):
            other,_ = fall_metrics(filter_cell(raw,width),incoming)
            row[f'peak_{width}ms_N'] = other['peak_N']
        phases = [y[i-300+offset:i+301:41].max() for offset in range(41)]
        row.update(phase_min_N=min(phases), phase_max_N=max(phases))
        falls.append(row)
        for e in events:
            if e['kind']!='catch?':
                continue
            rec = data[e['id']]
            idx = np.arange(len(rec.y))
            t = (idx-e['start'])*rec.dt
            use = (t>=-1.5)&(t<=4.2)
            predicted = np.interp(t[use],(np.arange(len(y))-i)*.001,y)
            err = {k:metrics[k]-e[k] for k in ('pre_N','peak_N','post_N','rebound_N',
                                                'width_s','rebound_s')}
            scores.append(dict(case=name,id=e['id'],index=e['start'],
                               rms_N=rms(predicted-rec.y[use]), **err))
    for key,start,p,a in windows(data):
        rec = data[key]
        for model in ('chart','soft','train','holdout','large','drag_refit','air_holdout'):
            if key=='E' and model in ('chart','soft'):
                model += '_E'
            control, raw = trace(model)
            if not control['passed']:
                raise ValueError(f'Rejected control {model}')
            y = filter_cell(raw)
            q,b = modes(y)
            n = min(len(a)-1,len(b))
            t = (np.arange(len(rec.y))-p[1])*rec.dt
            use = (t>=0)&(t<=min(t[p[n+1]],q[n]/1000))
            err = np.interp(t[use],np.arange(len(y))*.001,y)-rec.y[use]
            checks.append(dict(id=key,catch=start,model=model,n=n,
                               measured_N=a[1],initial_N=b[0],measured_delta=decay(a[1:n+1]),
                               model_delta=decay(b[:n]),envelope_rms_N=rms(a[1:n+1]-b[:n]),
                               history_rms_N=rms(err),bias_N=err.mean()))
    for file,rows in [('energy',energy),('calibration',calibration),('models',losses),('pulses',falls),
                      ('differences',scores),('validation',checks)]:
        save(file+'.csv',rows)
    for air in (False, True):
        best = min((m for m in calibration if m['air']==air), key=lambda m:abs(m['error']))
        print('Nearest rubber branch to C',best)
    print('Excluded', [r['case'] for r in energy if not r['passed']])


if __name__ == '__main__':
    compare()
