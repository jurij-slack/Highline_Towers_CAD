"""Experimental histories and spatial still-air diagnostics."""
import matplotlib.pyplot as plt
import numpy as np

from .compare import REFERENCE, read
from .fit import CRESTS
from .model import OUT

INK,TEAL,RED,GOLD = '#162d40','#007c83','#c23c54','#c68121'


def overlays():
    table = read(OUT/'histories.csv')
    fig,axes = plt.subplots(5,1,figsize=(11,9),sharex=True)
    for ax,event in zip(axes,CRESTS):
        rows = [r for r in table if r['event']==event]
        t = [float(x['time_s']) for x in rows]
        ax.axvspan(0,11,color='#eef4f7')
        for k,color,title in [('scaled_ascent',TEAL,'Scaled, ascent'),
                              ('scaled_upper',RED,'Scaled, upper turn'),
                              ('shift_upper',GOLD,'Chart with −200 N, upper turn'),
                              ('measured',INK,'LineScale')]:
            ax.plot(t,[float(x[k+'_N'])/1000 for x in rows],label=title,color=color,
                    lw=1.6 if k=='measured' else 1.25,ls='--' if color==GOLD else '-')
        ax.set(xlim=(-21,11),ylim=(1,4.2),yticks=(1.5,2.5,3.5))
        ax.text(-20.9,3.78,event,weight='bold',color=INK)
        ax.grid(axis='y',alpha=.15)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',
               ncol=4,frameon=False,bbox_to_anchor=(.5,.949))
    fig.suptitle('Anchor A     /     Pumping fit and subsequent forecast',x=.08,ha='left',weight='bold')
    fig.supylabel('Inline tension  (kN)',x=.02)
    axes[-1].set_xlabel('Seconds from the last fitted crest     •     shaded region withheld')
    fig.subplots_adjust(left=.08,right=.985,bottom=.075,top=.89,hspace=.17)
    fig.savefig(OUT/'forecast.png',dpi=150)
    plt.close(fig)


def air():
    rows = read(OUT/'spatial.csv')
    fig,axes = plt.subplots(2,2,figsize=(11,6),sharex=True,sharey='row',layout='constrained')
    for col,name in enumerate((REFERENCE,'B475_scaled_upper')):
        for group,color in zip(('main','backup','trickzone','bungee_A','bungee_B'),
                               (TEAL,GOLD,RED,INK,INK)):
            a = [r for r in rows if r['case']==name and r['stage']=='fall' and r['group']==group]
            a.sort(key=lambda r:float(r['x0_m']))
            for r in a:
                x = float(r['x0_m'])
                loss = float(r['loss_J'])/float(r['CdA_m2'])
                axes[0,col].plot(x,float(r['peak_m_s']),'.',color=color)
                axes[1,col].plot(x,loss,'o',mfc='none',mec=color)
                axes[1,col].plot(x,float(r['over10_J'])/float(r['CdA_m2']),'.',color=color)
        axes[0,col].set_title(['Ascent','Upper turn'][col],loc='left',weight='bold')
        axes[1,col].set_xlabel('Occupied horizontal position  (m)')
        for ax in axes[:,col]:
            ax.grid(alpha=.18)
            ax.set_ylim(bottom=0)
    axes[0,0].set_ylabel('Peak vertical speed  (m/s)')
    axes[1,0].set_ylabel('Air loss per effective area  (J/m²)')
    for label,color in zip(('Outer main','Backup','Trickzone','Ends'),(TEAL,GOLD,RED,INK)):
        axes[0,1].plot([],[],'.',color=color,label=label)
    axes[0,1].legend(frameon=False,ncol=2,loc='upper center')
    axes[1,1].text(.5,.9,'Open circles show all speeds\nDots show contributions above 10 m/s',
                   ha='center',va='top',transform=axes[1,1].transAxes)
    fig.suptitle('B475     /     First three seconds from slip, scaled curve',weight='bold')
    fig.savefig(OUT/'air.png',dpi=150)
    plt.close(fig)


if __name__=='__main__':
    plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'text.color':INK})
    overlays()
    air()
