"""Static, lateral and LineScale comparisons. Read the screened study outputs."""
import csv

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import welch

from .model import CUT, EXTRA, OUT, RUNS, install
from .run import CONFIG, DEFAULT
from .static import catenary

INK, BLUE, ORANGE, GREEN, PURPLE = '#18344b','#146ba0','#d15a22','#138472','#8158a0'
COLORS = [BLUE,ORANGE,GREEN,PURPLE]
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#ccd6db','text.color':INK,'axes.labelcolor':INK,
                     'xtick.color':INK,'ytick.color':INK,'font.size':10,
                     'legend.frameon':False,'axes.titleweight':'bold',
                     'axes.titlelocation':'left','axes.titlepad':11})


def read(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def series(rows,key):
    return np.array([float(x[key]) for x in rows])


def finish(fig,name):
    for ax in fig.axes:
        ax.grid(axis='y',color='#dfe6ea',linewidth=.6)
        ax.set_axisbelow(True)
    fig.tight_layout(pad=1.6)
    fig.savefig(OUT/(name+'.png'),dpi=160)
    plt.close(fig)


def shapes():
    fig,axes = plt.subplots(2,2,figsize=(11,6.6))
    for ax,key,title in zip(axes[0],['regular','i11'],['Regular','Seed 11']):
        m = install(CONFIG[key])
        a,b = m.q[m.nodes[3,[0,-1]]]
        for j,color in [(3,BLUE),(4,ORANGE)]:
            q = m.q[m.nodes[j]]
            z = q[:,2]-a[2]-(q[:,0]-a[0])*(b[2]-a[2])/(b[0]-a[0])
            ax.plot(q[:,0],z,'.-',c=color,ms=4)
        ix = m.bays[0][1:-1]
        ax.scatter(q[ix,0],z[ix],s=38,color=GREEN,zorder=3)
        ax.set(title=title+'   /   occupied side A',xlabel='Distance from A (m)',
               ylabel='Offset from main chord (m)',ylim=(-.53,.05))
    ax = axes[1,0]
    for n,color in [(256,INK),(4,ORANGE),(8,BLUE)]:
        exact,q,*_ = catenary(CUT/5*1.0036,0,CUT*EXTRA/5,n)
        if n==256:
            ax.plot(*exact.T,color=color,label='Analytical',lw=2)
        else:
            ax.plot(*q.T,'o--',color=color,ms=4,lw=1,label=f'{n} elements')
    ax.set(title='One level bay   /   0.36% main strain',xlabel='Horizontal position (m)',
           ylabel='Height (m)')
    ax.legend(loc='upper center',fontsize=9)
    ax = axes[1,1]
    rows = read('catenary')
    for deg,color in zip((0,10,20),COLORS):
        a = [x for x in rows if int(x['deg'])==deg and float(x['strain'])==.0036]
        ax.loglog(series(a,'n'),series(a,'max_mm'),'o-',color=color,label=f'{deg}°')
    ax.set(title='Maximum material point error',xlabel='Elements per bay',ylabel='Error (mm)')
    ax.xaxis.set_minor_locator(plt.NullLocator())
    ax.set_xticks([4,8,16,32,64],labels=['4','8','16','32','64'])
    ax.legend()
    finish(fig,'static')


def waves():
    rows = read('envelopes')
    fig,axes = plt.subplots(2,2,figsize=(11,7))
    for color,key in zip(COLORS,DEFAULT):
        for ax,case,field,title,unit in (
                (axes[0,0],'fine0_','main_m_s','Free pulse   /   main RMS','Velocity (m/s)'),
                (axes[0,1],'fine0_','diss_J','Cumulative physical loss','Energy (J)'),
                (axes[1,0],'elastic_','main_m_s','Elastic pulse   /   zero physical loss','Velocity (m/s)'),
                (axes[1,1],'fine7.73_','main_m_s','Sustained drive   /   7.73 Hz','Velocity (m/s)')):
            data = [x for x in rows if x['case']==case+key]
            ax.plot(series(data,'end_s'),series(data,field),'.-',color=color,
                    label=key.replace('i','Seed ') if key!='regular' else 'Regular')
            ax.set(title=title,xlabel='End of half-second window (s)',ylabel=unit)
    axes[0,1].legend(loc='lower right')
    finish(fig,'waves')


def spatial():
    fig,axes = plt.subplots(2,2,figsize=(11,7))
    for i,(name,title) in enumerate([('regular','Regular'),('i11','Seed 11')]):
        with np.load(RUNS/f'fine0_{name}.npz') as d:
            frames,nodes = d['frames'],d['nodes']
        ax = axes[0,i]
        ids = np.r_[nodes[3,:-1],nodes[5,:-1],nodes[7]]
        ax.imshow(frames[:150,1,ids,1],extent=(0,len(ids)-1,300,0),
                  cmap='RdBu_r',aspect='auto',vmin=-1.5,vmax=1.5)
        ax.set_xticks(np.arange(7)*60,labels=['A end','A mid','Centre','Ring','Centre','B mid','B end'])
        ax.tick_params(labelsize=8)
        ax.set(title=title+'   /   main velocity, ±1.5 m/s',ylabel='Time (ms)')
        ax = axes[1,i]
        for j,c,label in [(3,BLUE,'Main'),(4,ORANGE,'Backup')]:
            ids = nodes[j]
            vel = frames[2000:,1,ids,1].astype(float)
            x = frames[0,0,ids,0]
            ax.plot(x,.5*.022*1000*np.mean(vel**2,axis=0),color=c,label=label)
        ax.set(title='Lateral kinetic energy   /   4–8 s',ylabel='Mean (mJ per rest metre)',
               xlabel='Initial distance from A (m)')
        ax.legend()
    finish(fig,'spatial')


def loads():
    rows = read('histories')
    t = series(rows,'time_s')
    fig = plt.figure(figsize=(11,8))
    grid = fig.add_gridspec(3,2)
    ax = fig.add_subplot(grid[0,:])
    ax.plot(t,series(rows,'measured_N')/1000,color=INK,lw=1.6,label='LineScale B')
    for k,color in zip(('ascent','upper'),COLORS):
        ax.plot(t,series(rows,k+'_i11')/1000,color=color,label='Seed 11   /   '+k)
    ax.axvline(0,color=INK,lw=.8,ls=':')
    ax.set(title='B475   /   fixed clock at last fitted crest',ylabel='A cell (kN)',xlim=(-16.6,8))
    ax.legend(loc='upper left',ncol=3,fontsize=9)
    ax = fig.add_subplot(grid[1,0])
    spec = fig.add_subplot(grid[1,1])
    speed = fig.add_subplot(grid[2,0])
    energy = fig.add_subplot(grid[2,1])
    for key,c,title in zip(('bare','regular','i11'),COLORS,('Untaped','Regular','Seed 11')):
        y = series(rows,'ascent_'+key)
        ax.plot(t,y-series(rows,'ascent_bare'),color=c,label=title)
        with np.load(RUNS/f'ascent_{key}.npz') as d:
            f,p = welch(d['cell'][19468:22468,0],fs=1000,nperseg=500)
            spec.semilogy(f[5:201],p[5:201],color=c,lw=1)
            q,ids = d['frames'],d['nodes']
            ids = np.r_[ids[3,:-1],ids[5,:-1],ids[7]]
            speed.plot(q[0,0,ids,0],abs(q[:,1,ids,2]).max(axis=0),color=c,lw=1.2)
            hist = d['history']
            energy.plot(np.arange(1,len(hist)+1)*.002-19.468,hist[:,10],color=c)
    ax.set(title='Ascent   /   effect of tapes',xlabel='Time from fitted crest (s)',
           ylabel='Change vs untaped (N)',xlim=(0,8))
    ax.legend(fontsize=9)
    spec.set(title='First 3 s after slip   /   A cell',xlabel='Frequency (Hz)',ylabel='PSD (N²/Hz)')
    speed.set(title='Main peak speed   /   10 ms samples',xlabel='Initial distance from A (m)',
              ylabel='Vertical speed (m/s)')
    energy.set(title='Tape work delivered to backup',xlabel='Time from slip (s)',
               ylabel='Net work (J)',xlim=(-1,5))
    finish(fig,'loads')


if __name__=='__main__':
    shapes()
    waves()
    spatial()
    loads()
