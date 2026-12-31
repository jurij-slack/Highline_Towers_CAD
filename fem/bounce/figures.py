"""Regenerate the FEM 3.1b figure set from full histories and summaries."""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

from .measure import BOUNCES, RATES
from .study import LOCAL, OUT, settings

COLORS = ["#146c73","#d85932","#394b8e","#987020","#7d4589","#309665","#344654"]
plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,
                     "axes.prop_cycle":plt.cycler(color=COLORS),"axes.grid":True,
                     "axes.axisbelow":True,"grid.alpha":.18,"figure.dpi":125,
                     "axes.titlelocation":"left","axes.titleweight":"bold",
                     "axes.labelcolor":"#19354a","text.color":"#19354a"})


class Report:
    def __init__(self,root,pdf):
        self.dest = root/"figures"
        self.runs = root/"runs"
        self.pdf = pdf
        with open(root/"summary.csv") as f:
            self.data = {r["case"]:{k:float(v) for k,v in r.items() if k!="case"}
                         for r in csv.DictReader(f)}

    def save(self,fig,name,title):
        fig.suptitle(title,fontsize=15,fontweight="bold")
        fig.savefig(self.dest/(name+".png"))
        self.pdf.savefig(fig,dpi=130)
        plt.close(fig)

    def maps(self):
        for name in ("release",*LOCAL):
            early = name=="release"
            with np.load(self.runs/"standing"/(name+".npz")) as w:
                paths = ["centre_backup","outer_B_main","loop_B_backup"] if early else [name]
                keys = [("tension_N","Tension  /  kN",.001),("strain","Strain  /  %",100),
                        ("vertical_m_s" if early else "axial_m_s","Vertical velocity  /  m/s" if early
                         else "Axial velocity  /  m/s",1),("energy_J_m","Stored energy  /  J/m",1)]
                time = w["time_ms" if early else "relative_us"]
                fig,axs = plt.subplots(3 if early else 2,4 if early else 2,
                                       figsize=(17,9) if early else (12,7),layout="constrained")
                for i,path in enumerate(paths):
                    with np.load(self.runs/"standing/history.npz") as h:
                        length = h["element_rest_m"][list(h["paths"]).index(path)]*(h["path_nodes"].shape[1]-1)
                    for ax,(key,label,factor) in zip(axs[i] if early else axs.flat,keys):
                        z = w[path+"_"+key]*factor
                        limit = np.max(abs(z))
                        kwargs = dict(cmap="inferno",vmin=0,vmax=limit)
                        if key in ("strain","axial_m_s","vertical_m_s"):
                            limit = min(limit,2.) if key=="strain" else limit
                            kwargs = dict(cmap="RdBu_r",vmin=-limit,vmax=limit)
                        ax.grid(False)
                        im = ax.imshow(z.T,aspect="auto",origin="lower",interpolation="nearest",
                                       extent=[time[0],time[-1],0,length],**kwargs)
                        fig.colorbar(im,ax=ax,shrink=.8)
                        ax.set(title=label,xlabel="Release time (ms)" if early else "From peak (µs)",
                               ylabel=path.replace("_"," ")+" (m)")
                        if not early:
                            ax.set_xlim(-1100,1100)
                            ax.plot(0,(int(w["element"])+.5)*length/32,"o",ms=7,mfc="none",mec="cyan")
                title = "Standing release    /    propagation from the ring" if early else (
                    f"{name.replace('_',' ')}    /    local maximum at {float(w['peak_s']):.6f} s")
                self.save(fig,name,title)

    def histories(self):
        fig,axs = plt.subplots(7,2,figsize=(13,13),layout="constrained",sharex=True)
        for i,name in enumerate(["standing",*BOUNCES]):
            r = self.data[name]
            with np.load(self.runs/name/"history.npz") as h:
                t = h["time_s"]
                ax = axs[i,0]
                for k,lab in [("com_z_m","COM"),("ring_z_m","Ring")]:
                    ax.plot(t,h[k],lw=1.3,label=lab)
                ax.set_ylim(-11,4)
                ax.set_ylabel("Standing\nm" if not i else f"{r['rise_m']:.2f} m rise\nm")
                cells = np.load(self.runs/name/"cells.npy",mmap_mode="r")
                width = int(1000/r["us"])
                for j,side in enumerate("AB"):
                    a = cells[:-1,j].reshape(-1,width)*.001
                    axs[i,1].fill_between(t[:-1],a.min(1),a.max(1),alpha=.55,color=COLORS[j])
                    axs[i,1].plot(t[:-1],a.mean(1),lw=.6,label=side)
                axs[i,1].set(ylim=(0,6),ylabel="kN")
                for a in axs[i]:
                    a.axvline(r["off_s"],ls=":",color="k")
                    a.axvline(r["engage_s"],ls="--",color="k",lw=.8)
        axs[0,0].set_title("Elevation relative to A")
        axs[0,1].set_title("Inline forces  /  1 ms means and envelopes")
        for a in axs[0]:
            a.legend(ncol=2,loc="lower right")
        for a in axs[-1]:
            a.set_xlabel("Time since start (s)")
        self.save(fig,"heights","FreestyleV1    /    dotted takeoff, dashed first engagement")

        fig,axs = plt.subplots(2,2,figsize=(13,7),layout="constrained")
        for name in ("coarse","release10","release25","release50","release100"):
            with np.load(self.runs/name/"history.npz") as h:
                for ax,key in zip(axs.flat,("ring_v_m_s","leash_N","A_N","B_N")):
                    speed = key=="ring_v_m_s"
                    ax.plot(h["time_s"],h[key]*(1 if speed else .001),lw=.9,
                            label="0 ms" if name=="coarse" else name[7:]+" ms")
                    ax.set(title=key.split("_")[0].capitalize()+(" speed (m/s)" if speed else
                           " force (kN)"),xlabel="Time (s)",xlim=(0,.25 if speed or key=="leash_N" else 6))
        axs[0,0].legend(ncol=3,fontsize=8)
        self.save(fig,"unload","Foot unloading    /    common mesh, 1 ms snapshots")

    def compare(self):
        fig,axs = plt.subplots(2,2,figsize=(13,8),layout="constrained")
        for ax,xkey in zip(axs[0],("rise_m","ballistic_m")):
            for k,label in [("A_N","Cell A"),("B_N","Cell B"),("leash_N","Leash"),("A_20ms_N","A • 20 ms")]:
                rows = [self.data[n] for n in BOUNCES]
                ax.plot([r[xkey] for r in rows],[r[k]/1000 for r in rows],"o-",label=label)
            ax.set(xlabel=("Achieved" if xkey=="rise_m" else "Ballistic")+" COM rise (m)",ylabel="Peak (kN)")
            ax.legend(fontsize=9,ncol=2)
        for ax,prefix in zip(axs[1],("","b150")):
            rows = [self.data[prefix or "coarse"]]+[self.data[prefix+k] for k in ("rubber","web","both")]
            for i,k in enumerate(("A_N","B_N","centre_max_N","leash_N")):
                ax.bar(np.arange(4)+.2*(i-1.5),[r[k]/1000 for r in rows],.19,
                       label=["A","B","Centre backup","Leash"][i])
            ax.set_xticks(range(4),["Elastic","Rubber","Webbing","Both"])
            ax.set(ylabel="Peak (kN)",title="5 m/s entry" if prefix else "Standing fall")
            ax.legend(ncol=2,fontsize=8)
        self.save(fig,"sensitivity","Peak force    /    bounce height and provisional losses")

        fig,axs = plt.subplots(2,2,figsize=(13,8),layout="constrained")
        for col,name in enumerate(("standing","b300")):
            for key in ["A","B"]:
                with np.load(self.runs/name/"spectrum.npz") as d:
                    axs[0,col].loglog(d["Hz"][1:],d[key+"_N"][1:],lw=.65,alpha=.8,label=key)
            axs[0,col].set(title=name,xlabel="Frequency (Hz)",ylabel="Hann amplitude (N)",xlim=(.16,2000))
            axs[0,col].legend()
            ax = axs[1,col]
            with np.load(self.runs.parent/"offsets.npz") as d:
                for rate in RATES:
                    for method in ("point","mean","low"):
                        y = d[f"{name}_A_{method}_{rate}"]/1000
                        ax.plot(np.arange(len(y))/len(y),y,label=f"{rate} Hz {method}")
            ax.axhline(self.data[name]["A_N"]/1000,color="black",ls=":",label="Numerical")
            ax.set(xlabel="Sampling offset (periods)",ylabel="Peak at A (kN)")
            ax.legend(fontsize=8,ncol=2)
        self.save(fig,"instruments","Inline cells    /    spectra and sampling phase")

    def transfers(self):
        fig,axs = plt.subplots(2,2,figsize=(13,7),layout="constrained")
        for j,name in enumerate(("b150","b300")):
            with np.load(self.runs/name/"history.npz") as h:
                t = h["time_s"]
                energy = h["walker_K_J"]+h["walker_G_J"]
                foot = h["foot_com_work_J"]
                for label,x in [("Foot",foot),("Leash",energy-energy[0]-foot),
                                ("Total",energy-energy[0])]:
                    axs[0,j].plot(t,x/1000,label=label,lw=2 if label=="Foot" else 1.2,
                                  ls="--" if label=="Total" else "-")
                axs[0,j].legend()
                axs[0,j].set(title=name+"   /   work on walker",ylabel="Cumulative work (kJ)",
                             xlabel="Time since entry (s)")
                row = self.data[name]
                axs[1,j].plot(t-row["off_s"],h["com_v_m_s"],label="COM")
                axs[1,j].plot(t-row["off_s"],h["ring_v_m_s"],label="Ring")
                axs[1,j].set(xlim=(-.12,.5),xlabel="Time from takeoff (s)",ylabel="Vertical velocity (m/s)")
                axs[1,j].axvline(0,color="black",ls=":")
                axs[1,j].axvline(row["engage_s"]-row["off_s"],color="black",ls="--")
                axs[1,j].legend()
        self.save(fig,"transfer","Contact work and upward engagement    /    dotted takeoff, dashed catch")

    def energy(self):
        fig,axs = plt.subplots(4,2,figsize=(13,11),layout="constrained",sharex=True)
        for col,name in enumerate(("b150","b150both")):
            r = self.data[name]
            with np.load(self.runs/name/"history.npz") as h:
                t = h["time_s"]
                axs[0,col].set_title("Elastic" if not col else "Rubber and webbing losses")
                for key in ("foot_N","leash_N","cell_A_N"):
                    axs[0,col].plot(t,h[key]*.001,lw=1,label=key[:-2])
                U = sum(h[p+"_J"] for p in h["paths"])+h["web_branch_J"]+h["rubber_branch_J"]
                for label,a in [("Line elastic",U),("Walker K",h["walker_K_J"]),
                                ("Line K",h["line_K_J"]),("Gravity",h["walker_G_J"]+h["line_G_J"])]:
                    axs[1,col].plot(t,a*.001,label=label)
                for key in ("leg_J","leash_J","muscle_work_J","web_work_J","rubber_work_J"):
                    axs[2,col].plot(t,h[key],label=key[:-2],lw=1.2)
                axs[3,col].plot(t,h["error_J"]*1000)
                for ax,unit in zip(axs[:,col],["kN","kJ","J","Balance (mJ)"]):
                    ax.axvline(r["off_s"],ls=":",color="k")
                    ax.axvline(r["engage_s"],ls="--",color="k")
                    ax.set_ylabel(unit)
                    if ax!=axs[-1,col]:
                        ax.legend(ncol=3,fontsize=8)
                axs[-1,col].set_xlabel("Time since entry (s)")
        self.save(fig,"energy","From compression to arrest    /    5 m/s entry")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=OUT)
    root = parser.parse_args().output
    (root/"figures").mkdir(exist_ok=True,parents=True)
    with PdfPages(root/"figures/study.pdf") as pdf:
        report = Report(root,pdf)
        report.maps()
        report.histories()
        report.compare()
        report.energy()
        report.transfers()
