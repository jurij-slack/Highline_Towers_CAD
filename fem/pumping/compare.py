"""Audit balances, reduce cycles and compare frozen pre-fall forecasts."""
import csv
import json

import numpy as np

from ..validation.compare import filter_cell, rms
from ..validation.records import pulse, records
from .air import GROUPS
from .fit import CRESTS, forecasts, save
from .model import PRIOR, RUNS
from .run import train

LOSSES = ['rubber_work_J','web_work_J','air_J','release_J']
REFERENCE = 'B475_scaled_ascent'


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def load(name):
    with np.load(RUNS/f'{name}.npz') as f:
        r,e,s = json.loads(str(f['meta']))
        h = {k:f[k] for k in f.files if k not in ('meta','frames','ring','nodes')}
    return r,e,s,h


def audit(r,h,s,spec):
    if (any(r['spec'][k]!=v for k,v in spec.items()) or not r['passed'] or
            r['max_error_J']>2.5 or r['momentum_Ns']>.001 or r['min_gap_m']<=0):
        raise ValueError(f"Check {r['case']}")
    err = h['total_J']-r['initial_J']-h['muscle_work_J']
    for k in LOSSES:
        if np.any(np.diff(h[k]) < -1e-10):
            raise ArithmeticError(k)
        err += h[k]
    if (len(err)!=round(spec['seconds']*1000) or not np.isfinite(err).all()
            or np.max(abs(err-h['error_J']))>1e-8 or abs(err).max()>r['max_error_J']+1e-8
            or abs(sum(x['loss_J'] for x in s)-h['air_J'][-1])>1e-7):
        raise ArithmeticError(r['case'])
    if spec.get('release') is not None:
        off = round((spec['release']+r['spec']['fade'])*1000)
        if s and spec['seconds']-spec['release']>=3:
            if any(abs(x['duration_s']-3)>1e-8 for x in s if x['stage']=='fall'):
                raise ArithmeticError('Drag diagnostic window')
        if np.any(h['foot_N'][off:]) or r['engagement_s'] is None or r['engagement_s']<=spec['release']:
            raise ArithmeticError("Check separation and first catch")


def arrest_peaks(y, start):
    i = start+900+y[start+900:start+3000].argmax()
    peaks = [i]
    while i+4000<len(y):
        i += 2600+y[i+2600:i+4000].argmax()
        peaks.append(i)
    return peaks


def cycle_rows(r,h,events):
    spec = r['spec']
    n = len(h['foot_N'])
    period = round(spec['period']*1000)
    end = n if spec['release'] is None else round(spec['release']*1000)
    cuts = list(range(0,end,period))+[end]
    if spec.get('phase_s'):
        cuts = cuts[:3]+list(range(3*period+round(spec['phase_s']*1000),end,period))+[end]
    cells = {k:filter_cell(h[f'cell_{k}_N']) for k in 'AB'}
    if end<n:
        cuts.extend(i+1 for i in arrest_peaks(cells['A'],end))
        cuts.append(n)
    for i,(a,b) in enumerate(zip(cuts,cuts[1:])):
        part = slice(a,b)
        def initial(k):
            return h[k][a-1] if a else r['initial_J'] if k=='total_J' else 0.
        row = dict(case=r['case'],interval=i+1,start_s=a*.001,end_s=b*.001,
                   stage='pump' if b<=end else 'fall' if a==end else 'tail',
                   start_J=initial('total_J'),end_J=h['total_J'][b-1])
        for k in ['muscle_work_J','positive_J','error_J',*LOSSES]:
            row[k] = h[k][b-1]-initial(k)
        row['negative_J'] = row['muscle_work_J']-row['positive_J']
        if b<=end and (row['positive_J']>2600*spec['stroke']+1e-4 or
                       -row['negative_J']>2600*spec['stroke']+1e-4):
            raise ArithmeticError('Actuator work exceeds stroke bound')
        for side,cell in cells.items():
            x = h[f'end_{side}_rubber_m'][part]-1.56
            row.update({f'{side}_max_N':cell[part].max(), f'{side}_min_N':cell[part].min(),
                        f'{side}_max_m':x.max(), f'{side}_min_m':x.min()})
        for key in ('com','ring'):
            z,v = h[key+'_z_m'][part],h[key+'_v_m_s'][part]
            row.update({key+'_range_m':np.ptp(z),key+'_min_m':z.min(),key+'_max_m':z.max(),
                        key+'_up_m_s':v.max(),key+'_down_m_s':v.min()})
            if b<=end and b-a==period:
                mid = .1+spec['rise']/2+.0005*period
                row[key+'_extension_lag_s'] = mid-(z.argmin()+1)*.001
                row[key+'_at_extension_m_s'] = v[round(mid*1000)-1]
        yield row | dict(max_foot_N=h['foot_N'][part].max(),min_foot_N=h['foot_N'][part].min(),
                         transitions=sum(a<e['time_s']*1000<=b for e in events),
                         max_leash_N=h['leash_N'][part].max())


def air_rows(name, spatial):
    for group in (*GROUPS,'all'):
        rows = [s for s in spatial if group in ('all',s['group'])]
        if not rows:
            continue
        def total(k, stage=None):
            return sum(x[k] for x in rows if not stage or x['stage']==stage)
        duration = sum(x['duration_s'] for x in rows if x['node']==rows[0]['node']
                       and x['group']==rows[0]['group'])
        area = total('CdA_m2','pump')
        tm = sum(x['over10_s']*x['CdA_m2'] for x in rows)
        v2 = sum(x['duration_s']*x['CdA_m2']*x['rms_m_s']**2 for x in rows)
        yield dict(case=name,group=group,CdA_m2=area,loss_J=total('loss_J'),
                   pump_J=total('loss_J','pump'),fall_J=total('loss_J','fall'),
                   tail_J=total('loss_J','tail'),over10_J=total('over10_J'),
                   over10_fraction=tm/(duration*area),rms_m_s=np.sqrt(v2/(area*duration)),
                   peak_m_s=max(x['peak_m_s'] for x in rows))


def prediction(r,h,w,rec):
    spec = r['spec']
    t = spec['release']
    start = round(t*1000)
    bias = -200 if w['law']=='shift' else 0
    y = filter_cell(h['cell_A_N'])+bias
    origin = int(w['last_ms'])
    i,j = arrest_peaks(y,start)[:2]
    event = w['event']
    idx = CRESTS[event]
    measured = int(event[1:])
    following = rec.peaks[rec.peaks>measured][0]
    truth = pulse(rec.y,rec.dt,idx[-1],measured,following)
    calc = pulse(y,.001,origin,i,j)
    # Forecast from the last pre-fall crest, without arrest registration.
    clock = (np.arange(len(rec.y))-idx[-1])*rec.dt
    compare = (clock>0)&(clock<=8.)
    sim = np.interp(origin+clock*1000,np.arange(len(y)),y)
    aligned = (np.arange(len(rec.y))-measured)*rec.dt
    use = (aligned>=-1.5)&(aligned<=4.2)
    rms_aligned = rms(np.interp(i+aligned[use]*1000,np.arange(len(y)),y)-rec.y[use])
    name = r['case']
    out = dict(case=name,event=event,bias_N=bias,origin_s=(origin+.5)*.001,
               release_s=t,engage_after_s=r['engagement_s']-t,
               apex_rise_m=h['com_z_m'][start-1:start+1200].max()-h['com_z_m'][start-1],
               arrest_s=(i+.5)*.001,delay_error_s=(i-origin)*.001-clock[measured],
               forecast_rms_N=rms(sim[compare]-rec.y[compare]),aligned_rms_N=rms_aligned)
    out.update({k:h[k][start-1] for k in ('com_z_m','ring_z_m','com_v_m_s','ring_v_m_s','foot_N')})
    out.update(calc)
    out.update({'error_'+k:v-truth[k] for k,v in calc.items()})
    return out,sim


def summary(predictions):
    rows = []
    def add(model,items,keys):
        def vec(key):
            return np.array([float(i[key]) for i in items])
        peak,rebound,aligned = map(vec,keys)
        row = dict(model=model,n=len(items),peak_bias_N=peak.mean(),peak_MAE_N=abs(peak).mean(),
                   rebound_bias_N=rebound.mean(),rebound_MAE_N=abs(rebound).mean(),
                   mean_aligned_rms_N=aligned.mean())
        if 'forecast_rms_N' in items[0]:
            row.update(mean_forecast_rms_N=vec('forecast_rms_N').mean(),
                       timing_MAE_s=abs(vec('delay_error_s')).mean())
        rows.append(row)
    for law in ('chart','shift','scaled'):
        for phase in ('ascent','upper'):
            model = law+'_'+phase
            add(model,[x for x in predictions if x['case'].endswith(model)],
                ('error_peak_N','error_rebound_N','aligned_rms_N'))
    prior = read(PRIOR/'differences.csv')
    for model in ('fall_3','open_50_5','air_release'):
        add(model,[x for x in prior if x['case']==model and x['id']+x['index'] in CRESTS],
            ('peak_N','rebound_N','rms_N'))
    save('comparison.csv',rows)


def reduce():
    logs = records()
    cases = train() | forecasts()
    selected = {x['event']+'_'+x['law']:x for x in read(RUNS.parent/'selected.csv')}
    balances,cycles,events,air,spatial,predictions = [],[],[],[],[],[]
    motion = []
    histories = {}
    for name,spec in cases.items():
        r,e,s,h = load(name)
        audit(r,h,s,spec)
        balances.append({k:v for k,v in r.items() if k!='spec'} | r['spec'])
        cycles.extend(cycle_rows(r,h,e))
        if spec.get('movie'):
            for j in range(19,len(h['foot_N']),20):
                row = dict(case=name,time_s=(j+1)*.001)
                for k in ('com_z_m','ring_z_m','com_v_m_s','ring_v_m_s','foot_N','leash_N',
                          'reach_m','total_J','muscle_work_J','leg_J','leash_J',*LOSSES):
                    row[k] = h[k][j]
                for end in 'AB':
                    row[end+'_extension_m'] = h[f'end_{end}_rubber_m'][j]-1.56
                motion.append(row)
        events.extend(dict(case=name,**x) for x in e)
        air.extend(air_rows(name,s))
        if name in (REFERENCE,'mesh_8_5','mesh_16_5','mesh_32_5','B475_scaled_upper','split'):
            spatial.extend(dict(case=name,**x) for x in s)
        if spec.get('release') is None or name.startswith('recontact'):
            continue
        key = name.rsplit('_',1)[0]
        w = selected.get(key,selected['B475_scaled'])
        event = w['event']
        rec = logs[event[0]]
        row,sim = prediction(r,h,w,rec)
        predictions.append(row)
        if key in selected:
            # Release must not alter any of the preceding pump history.
            with np.load(RUNS/(w['case']+'.npz')) as training:
                stop = round(spec['release']*1000)
                for k,v in h.items():
                    if not np.array_equal(v[:stop],training[k][:stop]):
                        raise ArithmeticError(f'Diverging prefix {name} {k}')
            idx = CRESTS[event]
            for j in range(idx[0],idx[-1]+int(11/rec.dt)+1):
                line = histories.setdefault((event,j),dict(event=event,index=j,
                    time_s=(j-idx[-1])*rec.dt,measured_N=rec.y[j]))
                line[name.split('_',1)[1]+'_N'] = sim[j]
    summary(predictions)
    for file,rows in dict(motion=motion,energy=balances,cycles=cycles,transitions=events,air=air,
                          spatial=spatial,forecasts=predictions,histories=histories.values()).items():
        save(file+'.csv',rows)


if __name__=='__main__':
    reduce()
