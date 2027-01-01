"""LineScale exports. Durations transcribed from the right tick of each native plot."""
import csv
from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks

from ..materials import ROOT
from .rig import OUT

DATA = ROOT/'data/50mRigwith4_56bungees'
DURATION = {'12:02:32':256, '12:05:53':192, '12:09:41':223, '12:14:01':255, '12:17:23':195}
# Visual review of growing envelopes and returns to pumping. Endpoints inclusive.
ACTIVE = dict(A=[(4846,5487)], B=[(0,475),(806,1203),(1284,1441),(1600,1913),
              (2320,2787),(3278,3822)], C=[(0,387),(536,861),(2907,3366)],
              D=[(0,725),(1201,1746),(2455,2764),(3704,4248),(4874,5241)],
              E=[(0,241),(316,847),(1780,2305)])
# Catch to last usable peak. Only complete cycles after the first rebound.
WINDOWS = dict(A=[(5651,6219)], B=[(2787,3278),(3822,4471)], C=[(861,2145)],
               D=[(725,1201),(1746,2455),(4248,4874)], E=[(847,1780)])


@dataclass
class Record:
    file: str
    time: str
    seconds: float
    y: np.ndarray  # N

    @property
    def dt(self):
        return self.seconds/(len(self.y)-1)

    @property
    def peaks(self):
        return find_peaks(self.y, distance=53, prominence=65)[0]


def load(path):
    lines = path.read_text(encoding='utf-8-sig').splitlines()
    header = dict(line.split('=',1) for line in lines[3:15])
    if (header['Unit'], header['Mode'], header['Speed']) != ('kN','ABS','10'):
        raise ValueError(f'Unexpected recording metadata in {path}')
    y = np.array(lines[15:], float)*1000
    if len(y)<2 or not np.isfinite(y).all() or y.min()<0:
        raise ValueError(f'Invalid force series in {path}')
    return Record(path.name, lines[2], DURATION[lines[2]], y)


def records(folder=DATA):
    data = sorted(map(load, folder.glob('LineScale_*.csv')), key=lambda r:r.time)
    if [r.time for r in data] != sorted(DURATION):
        raise ValueError('Expected the five dated LineScale exports')
    return dict(zip('ABCDE', data))


def save(file, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/file).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=dict.fromkeys(k for row in rows for k in row),
                                lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.10g') if isinstance(v,float) else v for k,v in row.items()})


def cycles(y, peaks):
    return np.array([.5*(y[i]-y[i:j].min()) for i,j in zip(peaks, peaks[1:])])


def decay(a):
    return -np.polyfit(np.arange(len(a)), np.log(a), 1)[0]


def pulse(y, dt, previous, i, j):
    """Connected width at half peak excess over 2.21 kN with linear crossings."""
    pre = previous+np.argmin(y[previous:i])
    half = .5*(2210+y[i])
    left = np.flatnonzero(y[previous:i]<half)[-1]+previous
    right = np.flatnonzero(y[i:j]<half)[0]+i
    def crossing(a,b):
        return a+(b-a)*(half-y[a])/(y[b]-y[a])
    rise = (i-crossing(left,left+1))*dt
    fall = (crossing(right,right-1)-i)*dt
    return dict(pre_N=y[pre], lead_s=(i-pre)*dt, peak_N=y[i], rise_s=rise,
                fall_s=fall, width_s=rise+fall, post_N=y[i:j].min(),
                rebound_N=y[j], rebound_s=(j-i)*dt)


def windows(records):
    for key, rec in records.items():
        for start,end in WINDOWS[key]:
            p = rec.peaks
            p = p[(p>start)&(p<=end)]
            if p[-1]!=end or not np.all((np.diff(p)>60)&(np.diff(p)<100)):
                raise ValueError('Recheck decay window')
            yield key, start, p, cycles(rec.y,p)


def analyse(data):
    runs, events, sequences, envelope = [], [], [], []
    for key,r in data.items():
        y, p = r.y, r.peaks
        runs.append(dict(id=key,file=r.file,clock=r.time,samples=len(y),duration_s=r.seconds,
                         dt_s=r.dt,Hz=1/r.dt,min_N=y.min(),max_N=y.max(),
                         tail_median_N=np.median(y[-500:]),tail_p05_N=np.percentile(y[-500:],5),
                         tail_p95_N=np.percentile(y[-500:],95)))
        def event(kind,i,j,**kw):
            events.append(dict(id=key,kind=kind,start=i,end=j,start_s=i*r.dt,end_s=j*r.dt,**kw))
        for i,j in ACTIVE[key]:
            event('active?',i,j)
        for i,j in WINDOWS[key]:
            event('decay?',i,j)
        for prev,i,j in zip(p,p[1:],p[2:]):
            if (y[i]>=3100 and y[i]>y[prev] and y[i]-y[j]>=400 and y[prev:i].min()<=1610):
                event('catch?',i,i,**pulse(y,r.dt,prev,i,j))
    for key,start,p,a in windows(data):
        r = data[key]
        d = decay(a[1:])
        periods = np.diff(p)*r.dt
        sequences.append(dict(id=key,catch=start,from_peak=p[1],through_peak=p[-1],
                              n=len(a)-1,period_s=periods.mean(),period_sd_s=periods.std(),
                              period_at_25Hz_s=np.diff(p).mean()/25,
                              delta=d,drop_pct=100*(-np.expm1(-d)),including_first=decay(a),
                              omit_last=decay(a[1:-1]),early=decay(a[1:1+len(a)//2]),
                              late=decay(a[-(len(a)//2):])))
        for k,amp in enumerate(a):
            envelope.append(dict(id=key,catch=start,rebound=k+1,index=p[k],next_index=p[k+1],
                                 period_s=periods[k],amplitude_N=amp))
    save('records.csv',runs)
    save('events.csv',sorted(events,key=lambda e:(e['id'],e['start'])))
    save('decay.csv',sequences)
    save('envelope.csv',envelope)
    return events


if __name__ == '__main__':
    analyse(records())
