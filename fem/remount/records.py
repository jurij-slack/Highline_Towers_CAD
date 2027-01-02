"""Keep contact hypotheses separate from observed LineScale landmarks."""
import csv
import numpy as np

from ..validation.records import ACTIVE, WINDOWS, cycles, decay, records, windows
from .model import OUT


def save(name,rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/name).open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=dict.fromkeys(k for r in rows for k in r),
                                lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.9g') if isinstance(v,float) else v for k,v in row.items()})


def catches(r):
    y,p = r.y,r.peaks
    for a,b,c in zip(p,p[1:],p[2:]):
        if y[b]>=3100 and y[b]>y[a] and y[b]-y[c]>=400 and min(y[a:b])<=1610:
            yield a,b,c


def intervals(data):
    for key,r in data.items():
        def row(label,i,j,event=''):
            return dict(file=key,event=event,hypothesis=label,start=i,end=j,start_s=i*r.dt,
                        end_s=j*r.dt,min_N=min(r.y[i:j+1]),max_N=max(r.y[i:j+1]))
        for i,j in ACTIVE[key]:
            yield row('pumping?',i,j)
        for a,b,c in catches(r):
            event = key+str(b)
            pre = a+r.y[a:b].argmin()
            trough = b+r.y[b:c].argmin()
            yield row('arrest rise?',pre,b,event)
            yield row('first rebound ascent?',b,trough,event)
            yield row('possible remount',b,c,event)
            if b in dict(WINDOWS[key]):
                i = r.peaks[r.peaks>c][0]
                yield row('possible delayed remount',c,i,event)
                yield row('passive tail?',i,dict(WINDOWS[key])[b],event)


def features(y,dt,peaks):
    """Compare each normalized waveform with median of cycles 2 onward."""
    amps = cycles(y,peaks)
    T = np.diff(peaks)*dt
    shapes,trough = [],[]
    for i,j,a in zip(peaks,peaks[1:],amps):
        vals = y[i:j+1]
        shapes.append((np.interp(np.linspace(0,j-i,101),np.arange(len(vals)),vals)-vals.min())/(2*a))
        trough.append(vals.argmin()/(j-i))
    ref = np.median(shapes[2:],axis=0)
    error = np.sqrt(np.mean((shapes-ref)**2,axis=1))
    mean = T[2:].mean()
    return dict(crest_N=y[peaks[0]],next_N=y[peaks[1]],min_N=y[peaks[0]:peaks[1]].min(),
                first_s=T[0],second_s=T[1],tail_s=mean,tail_sd_s=T[2:].std(),
                phase_shift_s=T[0]-mean,first_trough_fraction=trough[0],
                tail_trough_fraction=np.mean(trough[2:]),shape0=error[0],
                shape1=error[1],shape_tail=np.mean(error[2:]),
                first_ratio=amps[1]/amps[0],second_ratio=amps[2]/amps[1],
                tail_ratio=np.exp(-decay(amps[2:])),delta_from_1=decay(amps[1:]),
                delta_from_2=decay(amps[2:]),delta_from_3=decay(amps[3:]))


def observed(data):
    for key,b,p,_ in windows(data):
        r = data[key]
        yield dict(event=key+str(b),cycles=len(p),**features(r.y,r.dt,np.r_[b,p]))


if __name__=='__main__':
    data = records()
    save('intervals.csv',list(intervals(data)))
    save('transitions.csv',list(observed(data)))
