"""Reproduce the FEM 3.3f figures from local runs and compact comparisons."""
import csv

import matplotlib.pyplot as plt
import numpy as np

from ..validation.records import records,windows
from .compare import load
from .model import OUT
from .records import intervals,save

INK,BLUE,RED,GREEN,VIOLET = '#1c3048','#1766af','#cb5318','#008273','#7046a1'
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,
                     'grid.alpha':.18,'font.size':10,'axes.labelcolor':INK,'text.color':INK,
                     'axes.titlelocation':'left','axes.titleweight':'bold','axes.axisbelow':True})


def finish(fig,name,title):
    fig.suptitle(title,fontsize=15,weight='bold',x=.07,ha='left')
    fig.tight_layout(h_pad=1.1)
    fig.savefig(OUT/(name+'.png'),dpi=145)
    plt.close(fig)


def contact():
    r,h,y = load('B0')
    t = .002*np.arange(1,len(h['pull'])+1)-r['release']
    fig,ax = plt.subplots(5,1,figsize=(11,10),sharex=True)
    sl = (t>=-.5)&(t<=6)
    for k,color in zip(('foot','leash','hand','seat'),(INK,VIOLET,RED,GREEN)):
        ax[0].plot(t[sl],h[k+'_N'][sl],color=color,label=k)
    ax[0].set_ylabel('Contact (N)')
    ax[1].plot(t[sl],(h['com_z_m']-h['ring_z_m'])[sl],color=BLUE,label='COM − ring')
    ax[1].axhline(.24,color=GREEN,ls=':',label='seat clearance')
    ax[1].set_ylabel('Gap (m)')
    for k,c in zip(['com','ring'],[INK,BLUE]):
        ax[2].plot(t[sl],h[k+'_v_m_s'][sl],lw=1,color=c,label=k)
    ax[2].set_ylabel('Vertical (m/s)')
    ax[2].set_ylim(-9,10)
    ax[3].plot(t[sl],y[1::2][sl],color=INK,label='A cell   /   41 ms')
    ax[3].set_ylabel('Tension (N)')
    for k,c,label in zip(['lift','grip','pull','total_J','walker_G_J'],[GREEN,RED,BLUE,INK,VIOLET],
                         ['arm +','grip loss','net active arm','mechanical','walker gravity']):
        ax[4].plot(t[sl],(h[k][sl]-h[k][sl][0])*.001,color=c,label=label,
                   ls='--' if k=='lift' else '-')
    ax[4].set_ylabel('Change (kJ)')
    ax[4].set_xlabel('Seconds from loss of footing')
    marks = [r['first'],r['grab'],r['seated']]
    for a in ax:
        a.set_xlim(-.5,6)
        for v,c in zip(marks,(VIOLET,RED,GREEN)):
            a.axvline(v-r['release'],c=c,ls=':',lw=1.3)
        a.legend(loc='upper right',ncol=2,fontsize=8)
    finish(fig,'contact','First rebound    /    dotted lines mark COM bottom, grip and seat clearance')
    rows = []
    for key in ('A0','B0','C0'):
        r,h,y = load(key)
        for i in np.flatnonzero((t>=-.5)&(t<10))[::5]:
            rows.append(dict(case=key,slip_relative_s=t[i],cell_N=y[2*i+1],
                             **{k:v[i] for k,v in h.items()}))
    save('motion.csv',rows)


def logs():
    data = records()
    spans = list(intervals(data))
    fig,axes = plt.subplots(5,1,figsize=(12,8),sharex=True,sharey=True)
    for (key,r),ax in zip(data.items(),axes):
        for row in spans:
            if row['file']!=key:
                continue
            c = {'pumping?':BLUE,'possible remount':RED,'passive tail?':GREEN}.get(row['hypothesis'])
            if c:
                ax.axvspan(row['start_s'],row['end_s'],color=c,alpha=.17)
            if row['hypothesis']=='arrest rise?':
                ax.plot(row['end_s'],row['max_N']/1000,'o',color=RED,ms=4)
        ax.plot(np.arange(len(r.y))*r.dt,r.y*.001,color=INK,lw=.9)
        ax.set_ylabel(key+'   kN')
    axes[-1].set(xlabel='Approximate seconds from each file start',xlim=(0,256))
    finish(fig,'records','Candidate activity    /    blue pumping, orange remount, green passive tail')


def plots(name,title,channels,columns):
    with (OUT/(name+'.csv')).open() as f:
        rows = list(csv.DictReader(f))
    keys = list(dict.fromkeys(r['event'] for r in rows))
    fig,axes = plt.subplots(len(keys)//columns,columns,figsize=(12,9))
    for key,ax in zip(keys,axes.ravel()):
        vals = [r for r in rows if r['event']==key]
        t = [float(r['t_s']) for r in vals]
        for col,c,label in channels:
            ax.plot(t,[float(r[col+'_N'])*.001 for r in vals],c=c,lw=1.35,label=label)
        ax.plot(t,[float(r['measured_N'])*.001 for r in vals],'.',ms=2.3,c=INK,label='LineScale')
        ax.set_ylabel(key+'   kN')
        ax.set_xlim(t[0],t[-1])
        if min(t)<0:
            ax.axvline(0,color=INK,ls=':')
    axes.ravel()[0].legend(fontsize=8,ncol=4,loc='lower center',bbox_to_anchor=(.5,1))
    for ax in axes.ravel()[-columns:]:
        ax.set_xlabel('Seconds')
    finish(fig,name,title)


def envelopes():
    from .compare import modes
    fig,axes = plt.subplots(1,2,figsize=(11,4))
    data = records()
    for ax,(key,_,p,a) in zip(axes,[w for w in windows(data) if w[0] in 'CE']):
        for name,c in zip(['hang300','D0','lowK','softLoss'],[BLUE,RED,GREEN,VIOLET]):
            if key=='E':
                name = {'hang300':'hang500','D0':'seat500'}.get(name,'E_'+name)
            _,b = modes(load(name)[2])
            ax.plot(np.arange(2,len(a)+1),b[:len(a)-1],c=c,label=name)
        ax.scatter(np.arange(1,len(a)+1),a,c=INK,label='observed',s=18)
        ax.set(xlabel='Rebound number',ylabel='Half range (N)',title=key)
        ax.legend(fontsize=8)
    finish(fig,'envelopes','C and E    /    controlled starts at the second rebound')


def energy():
    r,h,_ = load('B0')
    t = .002*np.arange(1,len(h['pull'])+1)-r['grab']
    sel = (t>=-.2)&(t<2.1)
    fig,ax = plt.subplots(2,2,figsize=(11,6),sharex=True)
    def plot(a,v,label,c):
        a.plot(t[sel],v[sel],label=label,c=c)
    def change(v):
        return v-v[np.searchsorted(t,0)-1]
    gravity = h['walker_G_J']+h['line_G_J']
    plot(ax[0,0],change(gravity),'gravity',GREEN)
    plot(ax[0,0],change(h['total_J']-gravity),'kinetic + elastic',BLUE)
    plot(ax[0,0],change(h['total_J']),'total',INK)
    plot(ax[0,1],h['lift'],'positive arm',BLUE)
    plot(ax[0,1],h['grip'],'grip loss',RED)
    plot(ax[0,1],h['pull']-h['grip'],'net pair work',GREEN)
    plot(ax[1,0],h['leash_J'],'leash storage',VIOLET)
    plot(ax[1,0],h['seat_J'],'seat storage',GREEN)
    plot(ax[1,0],h['pull']-h['lift'],'negative arm',BLUE)
    plot(ax[1,0],h['cushion']+h['lateral'],'seat loss',RED)
    for k,c in zip(['web','rubber','air','slide'],[BLUE,RED,GREEN,VIOLET]):
        plot(ax[1,1],change(h[k]),k,c)
    for a in ax.ravel():
        a.set_ylabel('J')
        a.axvline(0,c=INK,ls=':')
        a.legend(fontsize=8,loc='best',ncol=2)
    for a in ax[-1]:
        a.set_xlabel('Seconds from grip')
    finish(fig,'work','First rebound    /    energy changes from grip and contact storage')


if __name__=='__main__':
    energy()
    logs()
    contact()
    plots('forecast_samples','Frozen clock    /    eight seconds after last fitted crest',
          [('A',BLUE,'hang'),('B',RED,'first'),('C',GREEN,'second')],1)
    plots('tail_samples','Controlled decay    /    time from second rebound',
          [('hang',BLUE,'hanging'),('seat',RED,'seated')],2)
    envelopes()
