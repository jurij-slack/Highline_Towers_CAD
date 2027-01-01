"""Reproduce the 3.3e comparison panels from the study tables and SI histories."""
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import stft

from .model import CFG, OUT, RUNS
from .statistics import read

BLUE,RED,GREEN,DARK = '#156298','#c54c23','#078071','#192f48'
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,
                     'axes.titlelocation':'left','axes.titleweight':'bold',
                     'axes.edgecolor':'#c3cfd6','axes.labelcolor':DARK,'text.color':DARK,
                     'axes.prop_cycle':plt.cycler(color=[BLUE,RED,GREEN,DARK])})


def finish(fig,name):
    fig.savefig(OUT/(name+'.png'),dpi=145,bbox_inches='tight')
    plt.close(fig)


def response():
    fig,ax = plt.subplots(2,2,figsize=(12,7),layout='constrained')
    for j,key in enumerate(['loaded','empty']):
        grid = np.linspace(.1,18,18000)
        lines = []
        for seed in [0,*CFG['seeds']]:
            with np.load(RUNS/f'{key}_0.025_low_{seed}.npz') as d:
                lines.append(1000*np.interp(grid,d['f'],d['rms'][0]))
        lo,mid,hi = np.quantile(lines[1:],[.1,.5,.9],axis=0)
        a,b = ax[:,j]
        a.fill_between(grid,lo,hi,color=RED,alpha=.22,label='Irregular 10–90%')
        a.semilogy(grid,lines[0],label='Regular',lw=1.3)
        a.plot(grid,mid,label='Median',lw=1.2)
        a.set(title=['Occupied   /   lateral patch','Empty   /   lateral patch'][j],
              ylabel='Main RMS  (mm/N)',xlim=(0,18),ylim=(.02,120))
        a.legend(ncols=3,fontsize=8,loc='upper right')
        span = [(3,5),(1,2.1)][j]
        img = b.imshow(np.log10(lines),extent=(.1,18,24.5,-.5),aspect='auto',
                       vmin=-.7,vmax=1.85,cmap='magma',interpolation='nearest')
        b.set(xlim=span,title='Resonance map',xlabel='Frequency  (Hz)',ylabel='Layout  /  0 regular')
        fig.colorbar(img,ax=b,label='log₁₀ mm/N')
    finish(fig,'response')

    fig,ax = plt.subplots(1,2,figsize=(12,4),layout='constrained')
    cases = read('response.csv')
    for a,metric,title in zip(ax,['peak_m_N','integral_m2Hz_N2'],['Maximum main response','Integral of squared response']):
        labels = []
        for i,(group,load) in enumerate([(g,l) for g in ['empty120','grid120'] for l in ['patch_y','patch_z','ring_yz']]):
            table = {r['case']:float(r[metric]) for r in cases if r['load']==load}
            x = np.array([table[f'{group}_{s}'] for s in CFG['seeds']])/table[f'{group}_0']
            a.scatter(x,i+np.linspace(-.19,.19,len(x)),s=14,c=BLUE if i<3 else RED,alpha=.65)
            a.plot(np.median(x),i,'|',ms=17,mew=2,c=DARK)
            labels.append(('Empty' if i<3 else 'Occupied')+'  '+load.replace('_',' '))
        a.axvline(1,ls='--',color=DARK,lw=.8)
        a.set(yticks=range(6),yticklabels=labels,title=title,xlabel='Irregular / regular   •   24 seeds at n = 120')
    finish(fig,'distribution')


def participation():
    rows = read('modes.csv')
    fig,ax = plt.subplots(2,2,figsize=(12,6),layout='constrained')
    for i,seed in enumerate([0,11]):
        a,b = ax[i]
        subset = [r for r in rows if r['case']==f'loaded_0.025_low_{seed}' and float(r['Hz'])<5]
        def x(k):
            return np.array([float(r[k]) for r in subset])
        name = 'Regular' if i==0 else 'Seed 11'
        p = a.scatter(x('Hz'),x('backup'),s=12+250*abs(x('patch_y')),c=x('local'),
                      vmin=0,vmax=1,cmap='viridis')
        a.set(title=name+'   /   backup participation',xlim=(0,5),ylabel='Backup mass fraction',xlabel='Hz')
        fig.colorbar(p,ax=a,label='Largest bay fraction')
        b.scatter(x('Hz'),x('x'),s=10+320*abs(x('patch_z')),color=RED,label='Along span')
        b.scatter(x('Hz'),x('walker'),s=18,marker='x',color=BLUE,label='Walker')
        b.set(title=name+'   /   coupling',xlim=(0,5),ylabel='Modal mass fraction',xlabel='Hz')
        b.legend(fontsize=8)
    finish(fig,'participation')


def transient():
    fig,ax = plt.subplots(2,2,figsize=(12,7),layout='constrained')
    for i,case in enumerate(['pulse_0','pulse_11']):
        with np.load(RUNS/(case+'.npz')) as d:
            v = d['frames'][:,1,:,1]
            u = np.column_stack([v[:,d['nodes'][j,1:-1]] for j in [3,7]])
        a = ax[0,i]
        img = a.imshow((.011*u**2).reshape(200,50,-1).mean(1).T,
                       extent=(0,40,0,1),aspect='auto',origin='lower',cmap='inferno',vmax=.004)
        a.set(title=('Regular' if i==0 else 'Seed 11')+'   /   pulse',xlabel='Time  (s)',ylabel='Outer main A → B')
        fig.colorbar(img,ax=a,label='Lateral kinetic J/m')
    for case in ['pulse_0','free_0','pulse_11','free_11']:
        subset = [r for r in read('projection.csv') if r['case']==case]
        ax[1,0].plot([float(r['s']) for r in subset],[float(r['projection_J']) for r in subset],label=case,lw=.9)
    ax[1,0].set(title='Energy in lateral modes below 25 Hz',xlabel='Time  (s)',ylabel='Projected energy  (J)')
    ax[1,0].legend(fontsize=8)
    with np.load(RUNS/'sweep_0.npz') as d:
        f,t,z = stft(d['cell'][:,2],fs=1000,nperseg=2000,noverlap=1900,nfft=4000)
    img = ax[1,1].pcolormesh(t,f[:85],20*np.log10(abs(z[:85])+1e-10),cmap='magma',vmin=-60,vmax=10)
    ax[1,1].plot([0,40],[.1,18],'w--',lw=.8)
    ax[1,1].set(title='Combined sweep   /   lateral force A',xlabel='Time  (s)',ylabel='Frequency  (Hz)')
    fig.colorbar(img,ax=ax[1,1],label='dB re 1 N')
    finish(fig,'transient')


def pumping():
    fig,ax = plt.subplots(2,2,figsize=(12,7),layout='constrained')
    rows = {r['case']:r for r in read('motion.csv')}
    for seed,marker in [(0,'o'),(11,'x')]:
        for stroke,c in zip(CFG['stroke_m'],[BLUE,RED]):
            period = np.array(CFG['pump_period_s'])
            gain = [float(rows[f'p{p}_{stroke}_{seed}']['gain']) for p in period]
            ax[0,0].scatter(1/period,gain,c=c,marker=marker,s=52,label=f'{seed}  /  {stroke} m')
    ax[0,0].axhline(1,color=DARK,lw=.6)
    ax[0,0].axvline(.47016,color=DARK,lw=.8,ls='--')
    ax[0,0].set(title='Finite-time lateral gain',xlabel='Pump frequency  (Hz)',ylabel='Last 8 s / initial')
    ax[0,0].legend(fontsize=8,ncols=2)
    for case in ['long_0','long_11','phase','control_0']:
        with np.load(RUNS/(case+'.npz')) as d:
            q,v = d['frames'][:,:,-1,1].T
            r = json.loads(str(d['meta']))[0]
        amp = np.hypot(q,v/(2*np.pi*r['natural_Hz']))
        ax[0,1].plot(np.arange(len(q))*r['sample']*.001,amp/amp[0],label=case,lw=1)
    ax[0,1].set(title='2.14 s command and unforced control',xlabel='Time  (s)',ylabel='Walker amplitude / initial')
    ax[0,1].legend(fontsize=8)
    with np.load(RUNS/'ascent_0.npz') as d:
        y = d['cell'][:,[3,2,4,5,6,7]]
    t = np.arange(len(y))*.001-19.468
    for i,a in enumerate(ax[1]):
        for j,c in enumerate('xyz'):
            x = y[:,3*i+j]
            a.plot(t,x*(10 if j==1 else 1),lw=.7,label=c+('  × 10' if j==1 else ''))
        a.set(xlim=(-2,7),xlabel='Seconds from slip',ylabel='Pull  (N)',title='Ascent   /   support '+'AB'[i])
        a.legend(fontsize=8,ncols=3)
    finish(fig,'pumping')


def stability():
    from .parametric import exponent
    f0 = .23538
    ratio = np.linspace(.935,1.065,300)
    h = np.linspace(0,.08,140)
    rate = exponent(f0,2*f0*ratio,h[:,None],steps=120)
    fig,ax = plt.subplots(figsize=(8,3.8),layout='constrained')
    im = ax.pcolormesh(ratio,h*100,rate,shading='auto',cmap='Blues')
    fig.colorbar(im,ax=ax,label='Growth rate  (1/s)')
    table = {r['case']:r for r in read('parametric.csv')}
    for period in CFG['pump_period_s'][:3]:
        for stroke in CFG['stroke_m']:
            row = table[f'p{period}_{stroke}_0']
            x = float(row['command_Hz'])/(2*float(row['mean_Hz']))
            y = float(row['modulation'])*100
            ax.plot(x,y,'o',color=RED,markeredgecolor='white')
            if stroke==.35:
                ax.text(x,y+.4,f'{period} s',ha='center',color=RED,weight='bold')
    ax.set(title='One-mode prediction   /   first instability region',
           xlabel='Command frequency / twice mean lateral frequency',
           ylabel='Stiffness modulation (%)')
    finish(fig,'stability')


if __name__=='__main__':
    response()
    participation()
    transient()
    pumping()
    stability()
