"""Reconstruct balances, paired LineScale histories and spatial wave diagnostics."""
import json

import numpy as np
from scipy.signal import periodogram

from ..validation.compare import filter_cell
from ..validation.records import records
from .model import CUT, RUNS
from .run import cases
from .static import save


def rms(x):
    return np.sqrt(np.mean(x*x))


def audit(d):
    r,air = json.loads(str(d['meta']))
    E,W,pos,web,rubber,release,drag,drive,D,A,B,U,error = d['history'].T
    residual = E-r['zero']+web+rubber+release+drag+D-W-drive
    transfer = A+B+U-r['tape0']+D
    np.testing.assert_allclose(residual,error,atol=1e-8)
    np.testing.assert_allclose(sum(x['loss_J'] for x in air),drag[-1],atol=1e-8)
    np.testing.assert_allclose(d['tapes'][:,8].sum(),D[-1],atol=1e-8)
    if (not r['passed'] or abs(residual).max()>2.5 or r['momentum_Ns']>.001 or
            abs(transfer).max()>r['contact_J']+1e-8 or
            np.diff(np.c_[np.zeros(6),np.array([pos,web,rubber,release,drag,D])],axis=1).min()<-1e-9):
        raise ArithmeticError(r['case'])
    return r | dict(final_J=error[-1],web_J=web[-1],rubber_J=rubber[-1],
                    air_J=drag[-1],friction_J=D[-1],release_J=release[-1],
                    active_J=W[-1],drive_J=drive[-1],main_J=A[-1],backup_J=B[-1],
                    tape_J=U[-1],delta_J=E[-1]-r['zero']),air


def pumping(d,r,air,rec,traces,spectra):
    t = round(r['release']*1000)
    cell = d['cell'][:,0]
    y = filter_cell(cell)
    peak = t+900+y[t+900:t+3000].argmax()
    rebound = peak+2600+y[peak+2600:peak+4000].argmax()
    # Fix the fitted clock of B475 for every comparison.
    clock = 18667+(np.arange(700)-395)*rec.dt*1000
    use = clock<18667+8000
    pred = np.interp(clock[use],np.arange(len(y)),y)
    traces[r['case']] = pred
    diff = pred-rec.y[:len(pred)]
    f,p = periodogram(cell[t:t+3000],fs=1000,window='hann')
    for a,b in [(5,20),(20,80),(80,200),(200,450)]:
        band = (f>=a)&(f<b)
        spectra.append(dict(case=r['case'],low_Hz=a,high_Hz=b,
                            rms_N=np.sqrt(p[band].sum()*f[1]),peak_Hz=f[band][p[band].argmax()]))
    E,W,pos = d['history'][t//2-1,:3]
    fast = sum(x['over10_J'] for x in air)
    tapes = d['tapes']
    return dict(case=r['case'],pump_N=rms(diff[:396]),forecast_N=rms(diff[396:]),
                net_J=W,positive_J=pos,stored_J=E-r['zero'],efficiency=(E-r['zero'])/W,
                peak_N=y[peak],rebound_N=y[rebound],delay_s=(peak-t)/1000,
                B_peak_N=filter_cell(d['cell'][:,1])[t+900:t+3000].max(),
                speed_m_s=max(x['peak_m_s'] for x in air),over10_J=fast,air_J=r['air_J'],
                fast_share=fast/r['air_J'],friction_J=r['friction_J'],
                travel_m=tapes[:,7].sum(),max_tape_N=tapes[:,9].max(initial=0),
                knots=tapes[:,10].sum(),band20_80_N=spectra[-3]['rms_N'],
                band80_200_N=spectra[-2]['rms_N'])


def spatial(d,r,space,bays,contacts):
    frames, nodes, rest = d['frames'],d['nodes'],d['rest']
    wave = r['kind']=='wave'
    dt,axis = (.002,1) if wave else (.01,2)
    v = frames[:,1,:,axis].astype(float)
    q = frames[:,0,:,axis].astype(float)
    labels = d['labels']
    for i,(start,end) in enumerate(zip(d['initial'],d['tapes'])):
        s = labels[:,i,0]
        contacts.append(dict(case=r['case'],eye=i+1,start_m=start[2],min_m=s.min(),
                             max_m=s.max(),end_m=end[2],distance_m=end[7],
                             loss_J=end[8],peak_N=end[9],knots=end[10]))
    # Half-element masses allocate directional kinetic energy at shared nodes.
    for j in (3,4,7,8):
        ids = nodes[j]
        mass = .011*(np.r_[0.,rest[j]]+np.r_[rest[j],0.])
        for i,k in enumerate(ids):
            space.append(dict(case=r['case'],path=j,index=i,x_m=frames[0,0,k,0],
                              rms_m_s=rms(v[:,k]),peak_m_s=abs(v[:,k]).max(),
                              rms_a_m_s2=rms(np.gradient(v[:,k],dt)),
                              mean_K_J=.5*mass[i]*np.mean(v[:,k]**2)))
        if j in (4,8):
            pins = [np.flatnonzero(ids==b)[0] for p,b,*_ in d['tapes'] if p==j-1]
            for i,(a,b) in enumerate(zip([0,*pins],[*pins,len(ids)-1])):
                pos = q[:,ids[a:b+1]]
                sag = pos-np.linspace(pos[:,0],pos[:,-1],b-a+1).T
                bays.append(dict(case=r['case'],side='A' if j==4 else 'B',bay=i+1,
                                 intervals=b-a,rms_m=rms(sag),max_m=abs(sag).max(),
                                 peak_m_s=abs(v[:,ids[a:b+1]]).max()))
    return q,v


def waves(d,r,q,v,envelopes):
    nodes = d['nodes']
    # Pair normalized material stations via interpolation on the nonuniform backup.
    main = np.concatenate([v[:,nodes[j,1:-1]] for j in (3,7)],axis=1)
    def paired(j):
        s = d['rest'][j].cumsum()
        labels = np.linspace(0,s[-1],len(s)+1)[1:-1]
        a = s.searchsorted(labels)
        u = (labels-s[a-1])/(s[a]-s[a-1])
        return (1-u)*v[:,nodes[j,a]]+u*v[:,nodes[j,a+1]]
    backup = np.concatenate([paired(j) for j in (4,8)],axis=1)
    y = main[2000:]
    z = backup[2000:]
    f,p = periodogram(y,fs=500,window='hann',axis=0)
    dominant = f[p.sum(axis=1).argmax()]
    phasor = np.hanning(len(y))*np.exp(-2j*np.pi*(r['freq'] or dominant)*np.arange(len(y))*.002)
    phase = np.angle(np.vdot(phasor @ y,phasor @ z),deg=True)
    cov = y.T @ y
    amplitude = []
    for i in range(0,len(main),250):
        a,b = main[i:i+250],backup[i:i+250]
        amplitude.append(rms(a))
        E,_,_,web,rubber,_,_,work,D,A,B,U,_ = d['history'][i+249]
        envelopes.append(dict(case=r['case'],end_s=.002*(i+250),main_m_s=rms(a),
                              backup_m_s=rms(b),relative_m_s=rms(a-b),
                              delta_J=E-r['zero'],drive_J=work,diss_J=web+rubber+D,
                              main_J=A,backup_J=B,tape_J=U))
    # Characteristic velocities at x~3 m on A main. First incident packet
    # travels left. The heavy end assembly returns a rightgoing packet.
    ids = nodes[3]
    i = round(3*r['n']/CUT)
    slope = (q[:,ids[i+1]]-q[:,ids[i-1]])/(2*CUT/r['n'])
    incident = .5*(v[:,ids[i]]+316*slope)
    reflected = .5*(v[:,ids[i]]-316*slope)
    return dict(case=r['case'],Hz=dominant,main_m_s=rms(y),backup_m_s=rms(z),
                relative_m_s=rms(y-z),phase_deg=phase,
                common=np.mean(y.mean(axis=1)**2)/np.mean(y*y),
                first_fraction=np.linalg.eigvalsh(cov)[-1]/np.trace(cov),
                decay_s_inv=-np.polyfit(np.arange(16)*.5,np.log(amplitude),1)[0],
                lateral_N=rms(d['cell'][4000:,2]),peak_N=abs(d['cell'][:,2]).max(),
                incident_ms=2*abs(incident[:10]).argmax() if not r["freq"] else None,
                return_ms=2*(10+abs(reflected[10:23]).argmax()) if not r["freq"] else None,
                return_ratio=abs(reflected[10:23]).max()/abs(incident[:10]).max() if not r["freq"] else None,
                diss_J=r['web_J']+r['rubber_J']+r['friction_J'],drive_J=r['drive_J'])


def reduce():
    rec = records()['B']
    traces = {}
    out = {k:[] for k in ('energy','pumping','air','spectra','contacts','loops',
                           'waves','envelopes','spatial')}
    for case in cases():
        with np.load(RUNS/(case+'.npz')) as d:
            r,air = audit(d)
            out['energy'].append(r)
            q,v = spatial(d,r,out['spatial'],out['loops'],out['contacts'])
            if r['kind']=='wave':
                out['waves'].append(waves(d,r,q,v,out['envelopes']))
            else:
                out['pumping'].append(pumping(d,r,air,rec,traces,out['spectra']))
                for group in sorted({x['group'] for x in air}):
                    rows = [x for x in air if x['group']==group]
                    out['air'].append(dict(case=case,group=group,
                        peak_m_s=max(x['peak_m_s'] for x in rows),
                        loss_J=sum(x['loss_J'] for x in rows),
                        over10_J=sum(x['over10_J'] for x in rows)))
    out['histories'] = [dict(index=i,time_s=(i-395)*rec.dt,measured_N=rec.y[i],
                             **{k:x[i] for k,x in traces.items()})
                        for i in range(len(traces['ascent_bare']))]
    for key,rows in out.items():
        save(key+'.csv',rows)


if __name__=='__main__':
    reduce()
