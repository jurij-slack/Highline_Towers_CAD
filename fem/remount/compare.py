"""Full histories on the original sample clocks. No shift of individual cycles."""
import json
import numpy as np

from ..pumping.compare import arrest_peaks, filter_cell, rms
from ..pumping.fit import CRESTS
from ..validation.compare import modes
from ..validation.records import records, windows, cycles, decay
from .model import RUNS
from .records import save, features, observed, intervals, catches
from .run import cases, COLUMNS, WORK, LOSS, selection


def load(name):
    with np.load(RUNS/f'{name}.npz') as d:
        r = json.loads(str(d['meta']))
        h = dict(zip(COLUMNS,d['history'].T))
        y = filter_cell(d['cells'][:,0])
    return r,h,y


def audit(name,spec,r,h,y):
    if (r['case']!=name or r['spec']!=spec or not r['passed'] or r['error_J']>2.5
            or r['momentum_Ns']>.001 or len(y)!=round(1000*spec['seconds'])):
        raise ArithmeticError(name)
    err = h['total_J']-r['zero']-h['muscle']-h['pull']
    for k in LOSS+['air','slide']:
        if np.diff(np.r_[0,h[k]]).min() < -1e-8:
            raise ArithmeticError((name,k))
        err += h[k]
    np.testing.assert_allclose(err,h['residual'],atol=1e-8)
    np.testing.assert_allclose([r['eye_loss'],r['drag_loss']],
                               [h['slide'][-1],h['air'][-1]],atol=1e-8)
    if max(r[k] for k in ['hand_defect_J','seat_defect_J','leash_defect_J','eyes_J'])>.01:
        raise ArithmeticError('Contact work '+name)
    if np.min(h['seat_N'])<0 or abs(h['hand_N']).max()>r['cap']+1e-6:
        raise ArithmeticError('Contact bounds '+name)
    return dict(case=name,initial_J=r['zero'],delta_J=h['total_J'][-1]-r['zero'],
                final_J=err[-1],**{k:r[k] for k in ('error_J','momentum_Ns','eyes_J',
                'hand_defect_J','seat_defect_J','leash_defect_J','hand_step_N','seat_step_N',
                'leash_step_N','min_A_N','max_A_N','travel_m','fast_J')},
                **{k+'_J':h[k][-1] for k in WORK+['air','slide']},
                leg_negative_J=h['muscle'][-1]-h['positive'][-1],
                arm_negative_J=h['pull'][-1]-h['lift'][-1])


def sensitivity(name,r,h,y,p):
    def after(t,key):
        hits = np.where((np.arange(len(h[key]))+1>t*500)&(h[key]>0))[0]
        return (hits[0]+1)*.002 if hits.size else None
    def lag(t):
        return t-r['release'] if t is not None and t>0 else None
    grant = r['grab']
    seat = after(r['seated'],'seat_N') if r['seated']>0 else None
    row = dict(case=name,n=r['n'],us=r['us'],slip_s=r['release'],stroke_m=r['stroke'],
               wait_s=r['wait'],reach_m=r['reach'],gate_m_s=r['speed'],duration_s=r['duration'],
               cap_N=r['cap'],grip_Ns_m=r.get('grip_c',420),seat_N_m=r['seat_k'],
               seat_Ns_m=r['seat_c'],engage_s=lag(r['engage']),bottom_s=lag(r['first']),
               grab_s=lag(grant),up_cross_s=lag(r['seated']),seat_load_s=lag(seat),
               arrest_s=lag((p[0]+.5)*.001),peak_N=y[p[0]],trough_N=y[p[0]:p[1]].min(),
               next_N=y[p[1]],next_s=.001*(p[1]-p[0]),third_N=y[p[2]],
               third_s=.001*(p[2]-p[1]),max_dy_m=abs(h['dy']).max(),
               **{k:r[k] for k in ('leash_N','hand_N','active_N','seat_N')})
    if grant>0:
        i = round(grant*500)-1
        j = round((grant+1.22*r['duration'])*500)-1
        z = h['com_z_m']-h['ring_z_m']
        def change(k):
            return h[k][j]-h[k][i]
        slack = np.flatnonzero(h['leash_N'][i:]<=0)
        row.update(grab_gap_m=r['initial'],grab_v_m_s=h['com_v_m_s'][i],
                   relative_m_s=r['grab_speed'],slack_s=lag(.002*(i+slack[0]+1)) if slack.size else None,
                   lift_J=h['lift'][-1],absorb_J=h['pull'][-1]-h['lift'][-1],
                   grip_loss_J=h['grip'][-1],hand_work_J=h['pull'][-1]-h['grip'][-1],
                   lift_m=z[j]-z[i],walker_dG_J=change('walker_G_J'),line_dG_J=change('line_G_J'),
                   leash_delta_J=change('leash_J'),E_change_J=change('total_J'))
    return row


def scores(y,p,r,idx):
    # Compare complete selected sample windows including their last peak.
    n = len(idx)-1
    if len(p)<=n or (idx[-1]-idx[0])*r.dt*1000>len(y)-1-p[0]:
        raise ArithmeticError('Short comparison')
    p = np.asarray(p[:n+1])
    a,b = cycles(y,p),cycles(r.y,idx)
    observed = r.y[idx[0]:idx[-1]+1]
    pred = np.interp(p[0]+np.arange(len(observed))*1000*r.dt,np.arange(len(y)),y)
    return dict(cycles=n,meas_T_s=(idx[-1]-idx[0])*r.dt/n,sim_T_s=np.diff(p).mean()*.001,
                meas_delta=decay(b),sim_delta=decay(a),meas_min_N=min(observed),sim_min_N=min(pred),
                meas_max_N=max(observed),sim_max_N=max(pred),force_rms_N=rms(observed-pred),
                bias_N=(pred-observed).mean(),envelope_rms_N=rms(a-b),end_phase_s=
                (p[-1]-p[0])*.001-(idx[-1]-idx[0])*r.dt),pred


def forecasts(data,ys):
    traces,rows = [],[]
    for event,r in selection().items():
        rec = data[event[0]]
        idx = CRESTS[event]
        last = idx[-1]
        ids = np.arange(idx[0],last+1+int(8/rec.dt))
        times = rec.dt*(ids-last)
        x = float(r['last_ms'])+times*1000
        predictions = {}
        for key in 'ABC':
            name = key+('0' if event=='B475' else event)
            y,p = ys[name]
            pred = np.interp(x,np.arange(len(y)),y)
            diff = pred-rec.y[ids]
            predictions[key] = pred
            crest = int(event[1:])
            nxt = rec.peaks[rec.peaks>crest][0]
            rows.append(dict(event=event,case=name,pre_N=rms(diff[times<=0]),
                             forecast_N=rms(diff[times>0]),peak_error_N=y[p[0]]-rec.y[crest],
                             rebound_error_N=y[p[1]]-rec.y[nxt],
                             phase_error_s=(p[1]-p[0])*.001-(nxt-crest)*rec.dt))
        for j,i in enumerate(ids):
            traces.append(dict(event=event,index=i,t_s=times[j],measured_N=rec.y[i],
                               **{k+'_N':v[j] for k,v in predictions.items()}))
    save('forecasts.csv',rows)
    save('forecast_samples.csv',traces)


def compare():
    data = records()
    save('intervals.csv',list(intervals(data)))
    transitions = list(observed(data))
    energy,sweep,control,ys = [],[],[],{}
    for name,spec in cases().items():
        r,h,y = load(name)
        energy.append(audit(name,spec,r,h,y))
        if 'posture' in spec:
            p,a = modes(y)
            control.append(dict(case=name,posture=spec['posture'],rubber_K_N=r['rubber'],
                           tau_s=r['tau'],air=spec.get('air',True),seat_k=r['seat_k'],seat_c=r['seat_c'],
                           excess_N=spec.get('excess',300),cycles=len(a),T_s=p[-1]*.001/len(a),
                           first_N=a[0],delta7=decay(a[:7]),delta_all=decay(a)))
        else:
            p = arrest_peaks(y,round(r['release']*1000))
            sweep.append(sensitivity(name,r,h,y,p))
            if name in ('A0','B0','C0'):
                transitions.append(dict(event=name,cycles=len(p)-1,**features(y,.001,p)))
        ys[name] = y,p
    # Compare the complete pre-grip scalar and motion histories, both layouts.
    for suffix in ['0','11','B2787','B3822','C861','E847']:
        with np.load(RUNS/f'A{suffix}.npz') as a:
            for key in 'BC':
                with np.load(RUNS/f'{key}{suffix}.npz') as d:
                    grab = json.loads(str(d['meta']))['grab']
                    if grab<=0:
                        raise ArithmeticError('Missing capture')
                    for field,rate in [('cells',1000),('history',500)]:
                        end = int(grab*rate)
                        np.testing.assert_array_equal(a[field][:end],d[field][:end])
    save('energy.csv',energy)
    save('sensitivity.csv',sweep)
    save('controls.csv',control)
    save('transitions.csv',transitions)
    forecasts(data,ys)
    tails,aligned,samples,calibration = [],[],[],[]
    initial = {k:cycles(*ys[v])[0] for k,v in [(300,'D0'),(500,'seat500'),(650,'seat650')]}
    for key,b,p,a in windows(data):
        rec = data[key]
        group = min(initial,key=lambda x:abs(initial[x]-a[1]))
        if key in 'CE':
            for run in control:
                if run['excess_N']==group and run['case']!='D11':
                    row,_ = scores(*ys[run['case']],rec,p[1:])
                    calibration.append(dict(event=key+str(b),case=run['case'],**row))
        traces = {}
        for name in ['hang'+str(group),'D0' if group==300 else 'seat'+str(group)]:
            row,pred = scores(*ys[name],rec,p[1:])
            tails.append(dict(event=key+str(b),case=name,**row))
            traces[name] = pred
        for j,(u,v) in enumerate(zip(*traces.values())):
            samples.append(dict(event=key+str(b),index=p[1]+j,t_s=j*rec.dt,
                                measured_N=rec.y[p[1]+j],hang_N=u,seat_N=v))
        for name in ('A0','B0','C0'):
            row,_ = scores(*ys[name],rec,np.r_[b,p])
            aligned.append(dict(event=key+str(b),case=name,**row))
    save('calibration.csv',calibration)
    save('tails.csv',tails)
    save('tail_samples.csv',samples)
    save('aligned.csv',aligned)
    crests = []
    for key,r in data.items():
        for _,b,c in catches(r):
            for name in ('A0','B0','C0'):
                y,p = ys[name]
                x = np.arange(-round(1.5/r.dt),round(4.2/r.dt)+1)
                pred = np.interp(p[0]+x*r.dt*1000,np.arange(len(y)),y)
                crests.append(dict(event=key+str(b),case=name,peak_N=r.y[b],
                                   next_N=r.y[c],sim_peak_N=y[p[0]],sim_next_N=y[p[1]],
                                   rms_N=rms(r.y[b+x]-pred)))
    save('crests.csv',crests)


if __name__=='__main__':
    compare()
