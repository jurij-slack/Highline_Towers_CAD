"""Rebuild the four report figures from the five exports and local histories."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

from .compare import fall_metrics, filter_cell, modes, trace
from .records import ACTIVE, WINDOWS, analyse, records, windows
from .rig import OUT
from .run import RUNS

INK, BLUE, ORANGE, GRAY = '#162e46','#007f86','#ce4a24','#7768a1'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,
                     'axes.grid':True,'grid.alpha':.22,'axes.axisbelow':True,
                     'axes.titlelocation':'left','axes.titleweight':'bold',
                     'axes.titlecolor':INK,'legend.frameon':False,'lines.linewidth':1.45})


def finish(fig, name):
    fig.savefig(OUT/(name+'.png'), dpi=155, bbox_inches='tight')
    plt.close(fig)


def overview(data,events):
    fig,axes = plt.subplots(5,1,figsize=(11,9),sharex=True,layout='constrained')
    for ax,(key,r) in zip(axes,data.items()):
        for a,b in ACTIVE[key]:
            ax.axvspan(a*r.dt,b*r.dt,color='#ffe6cb')
        for a,b in WINDOWS[key]:
            ax.axvspan(a*r.dt,b*r.dt,color='#d0eeea')
        ax.plot(np.arange(len(r.y))*r.dt,r.y/1000,color=INK,lw=.95)
        for e in events:
            if e['id']==key and e['kind']=='catch?':
                ax.plot(e['start_s'],e['peak_N']/1000,'v',color=ORANGE)
        ax.set(ylim=(1,4.05),xlim=(0,257),ylabel='Cell A (kN)')
        ax.set_title(f'{key}    {r.time}     ·     {len(r.y):,} samples')
    axes[-1].set_xlabel('Seconds from first sample, estimated separately for each log')
    axes[0].legend(handles=[Patch(color=c,label=t) for c,t in
                   [('#ffe6cb','Growing bounce'),('#d0eeea','Decay window'),(ORANGE,'Possible catch')]],
                   loc='upper right',ncol=3,bbox_to_anchor=(1,1.3))
    finish(fig,'recordings')


def tails(data):
    fig,axes = plt.subplots(3,2,figsize=(12,8),layout='constrained',
                            gridspec_kw={'height_ratios':[1,1,1.15]})
    for j,(key,label,name) in enumerate([('C','Calibration','train'),('E','Held out','holdout')]):
        r = data[key]
        p,a = next((p,a) for k,_,p,a in windows(data) if k==key)
        t = (np.arange(len(r.y))-p[1])*r.dt
        y = filter_cell(trace(name)[1])
        q,b = modes(y)
        for i in [0,1]:
            ax = axes[i,j]
            ax.plot(t,r.y/1000,color=INK,label='Recorded')
            for case,color,desc in [('chart',GRAY,'Original elastic'),('soft',BLUE,'Scaled elastic'),
                                    (name,ORANGE,'Scaled + relaxation')]:
                if i and case!=name:
                    continue
                if key=='E' and case!=name:
                    case += '_E'
                z = filter_cell(trace(case)[1])
                ax.plot(np.arange(len(z))*.001,z/1000,color=color,label=desc,lw=1.3)
            ax.set(xlim=(0,12 if not i else t[p[-1]]),ylabel='Tension (kN)',
                   xlabel='Seconds from second rebound')
        axes[0,j].set_title(f'{label}   ·   {key}   {r.time}')
        axes[0,j].legend(ncol=2,fontsize=8,loc='upper right')
        axes[0,j].set_ylim(1.65,3.25)
        axes[1,j].set_ylim((1.85,2.6) if j==0 else (1.65,2.8))
        ax = axes[2,j]
        ax.semilogy(np.arange(len(a))+1,a,'o-',color=INK,label='Measured half-range')
        ax.plot(np.arange(len(b))+2,b,'s-',color=ORANGE,label='Model')
        ax.set(xlim=(.5,len(a)+.5),xlabel='Rebound number',ylabel='Half-range (N, log scale)')
        ax.set_yticks([50,100,200,400,600],labels=['50','100','200','400','600'])
        ax.yaxis.set_minor_formatter(plt.NullFormatter())
        ax.legend(fontsize=9)
    finish(fig,'decays')


def catches(data):
    fig,axes = plt.subplots(2,2,figsize=(12,6.8),layout='constrained')
    for j,(key,index,sim) in enumerate([('B',475,'air_30_5'),('E',847,'air_30_1')]):
        r = data[key]
        for ax,xlim in zip(axes[:,j],[(-2.2,1.8),(-1.5,13.8)]):
            ax.plot((np.arange(len(r.y))-index)*r.dt,r.y/1000,color=INK,label='Recorded',lw=2)
            for name,color,label in [(sim,ORANGE,'Release with drag'),('open_50_5',BLUE,'Early release'),
                                     ('fall_3',GRAY,'3 m/s entry')]:
                y = filter_cell(trace(name)[1])
                _,i = fall_metrics(y,name=='fall_3')
                ax.plot((np.arange(len(y))-i)*.001,y/1000,color=color,label=label,lw=1.25)
            ax.set(xlim=xlim,ylim=(1.,4.7),xlabel='Seconds from peak',ylabel='Tension (kN)')
        axes[0,j].set_title(f'{key}   {r.time}    ·    sample {index}')
        axes[0,j].legend(ncol=2,fontsize=8,loc='upper right')
    finish(fig,'catches')


def diagnostics():
    fig,axes = plt.subplots(2,2,figsize=(11,6.8),layout='constrained')
    for k,color,label in [('soft',INK,'Elastic'),('drag',BLUE,'Drag only'),
                          ('train',ORANGE,'Relaxation'),('drag_4200',GRAY,'Drag + refit')]:
        with np.load(RUNS/f'{k}.npz') as h:
            t = (np.arange(len(h['error_J']))+1)*.001
            axes[0,0].plot(t,h['total_J'][0]-h['total_J'],label=label,color=color)
            axes[0,1].plot(t,h['error_J']*1e9,color=color)
    axes[0,0].set_title('Mechanical energy lost')
    axes[0,0].set(ylabel='J',xlim=(0,26),xlabel='Seconds')
    axes[0,0].legend(fontsize=9)
    axes[0,1].set_title('Residual including physical losses')
    axes[0,1].set(ylabel='nJ',xlim=(0,26),xlabel='Seconds')
    for name,color,label in [('open_50_5',GRAY,'8 / 10'),('catch_8_5',INK,'8 / 5'),
                             ('catch_16_5',BLUE,'16 / 5'),('catch_32_5',ORANGE,'32 / 5')]:
        with np.load(RUNS/f'{name}.npz') as h:
            t = (np.arange(len(h['error_J']))+1)*.001
            axes[1,0].plot(t,filter_cell(h['cell_N'])/1000,color=color,label=label)
            axes[1,1].plot(t,h['error_J'],color=color,label=label)
    axes[1,0].set_title('Release   ·   41 ms mean')
    axes[1,0].set(xlim=(0,6),ylabel='Tension (kN)',xlabel='Seconds')
    axes[1,1].set_title('Release   ·   residual')
    axes[1,1].set(ylabel='J',xlabel='Seconds')
    axes[1,1].legend(title='Intervals / step (µs)',fontsize=8,ncol=2,loc='lower right',frameon=True)
    finish(fig,'diagnostics')


if __name__ == '__main__':
    data = records()
    overview(data,analyse(data))
    tails(data)
    catches(data)
    diagnostics()
