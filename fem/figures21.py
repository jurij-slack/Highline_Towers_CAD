"""Reproducible plots of the FEM 2.1 archives and the reopened native assembly."""
from functools import lru_cache

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np

from .installation import rows, snapshot
from .study import load, PRELOAD
from .study21 import OUT, MID, configurations, grid_name

DEST = OUT / "figures"
NAVY, BLUE, ORANGE, TEAL, VIOLET = "#132e45", "#19699a", "#c84c1b", "#008377", "#745199"
PAIR = {"B": BLUE, "D": ORANGE}
LABEL = {"B":"B   Upper only", "D":"D   Both levels"}
CONFIG = configurations()["D"][0]
GEO = snapshot(CONFIG)
CAD = OUT.parents[1] / CONFIG["installation"]
HEIGHTS = sorted({spec["xyz_mm"][2]/1000 for spec in GEO["attachment_definitions"]["A"].values()
                  if "brace_limits_mm" in spec})

mpl.rcParams.update({"font.size":10.5, "axes.spines.right":False, "axes.spines.top":False,
    "axes.edgecolor":"#b9c9d2", "axes.labelcolor":NAVY, "text.color":NAVY,
    "xtick.color":NAVY, "ytick.color":NAVY, "axes.titleweight":"bold",
    "axes.titlelocation":"left", "axes.titlepad":10, "legend.frameon":False,
    "lines.linewidth":2.1, "axes.axisbelow":True, "grid.color":"#e2eaee"})


@lru_cache(None)
def run(key):
    return load(OUT / (key+".json.gz"))


def page(title, note, n, m, size, **kwargs):
    fig, axes = plt.subplots(n,m,figsize=size,**kwargs)
    fig.text(.055,.95,title,weight="bold",fontsize=18,va="top")
    fig.text(.055,.95-.39/size[1],note,fontsize=10.4,color="#476677",va="top")
    fig.subplots_adjust(left=.085, right=.97, bottom=.105, top=.95-1.11/size[1], wspace=.28, hspace=.45)
    return fig, axes


def save(fig, name):
    fig.savefig(DEST/(name+".png"),dpi=220,bbox_inches="tight",pad_inches=.22)
    plt.close(fig)


def key(fig):
    fig.legend([Line2D([],[],color=c) for c in PAIR.values()], list(LABEL.values()),
               loc="upper right", ncol=2, bbox_to_anchor=(.98,.97))


def guides(ax):
    ax.grid(axis="x")
    for h in (3,7):
        ax.axhline(h,ls="--",lw=1,c="#8295a1")
    ax.axhspan(*HEIGHTS, color=ORANGE, alpha=.25)
    for h in HEIGHTS:
        ax.axhline(h,lw=.6,c=ORANGE)
    ax.set(ylim=(0,12.1),yticks=[0,1.5,3,5,7,9,10.5,12])


def profiles():
    fig, axes = page("Tower response under the walker",
        "LC3   /   Height from truss base. Dashed joins at 3 and 7 m. Orange band at 7.118–7.184 m. Motion is inward. Stress follows north fibres.",
        2,4,(14,9),sharex="col",sharey=True)
    key(fig)
    fig.subplots_adjust(wspace=.16,hspace=.18)
    signed = rows(OUT/"signed.csv")
    for i,k in enumerate("AB"):
        for j, title in enumerate(["Centre shift  ·  mm", "Bending  ·  kN m", "Compression  ·  kN", "Chord stress  ·  MPa"]):
            ax = axes[i,j]
            guides(ax)
            if i == 0:
                ax.set_title(title)
            if j == 0:
                ax.set_ylabel("Tower "+k+"     /     Height  (m)")
        for name,c in PAIR.items():
            r = run(name)
            tower = r["states"]["LC3"]["towers"][k]
            cuts = tower["cuts"]
            h = np.array([s["height_m"] for s in cuts])
            delta = np.array([s["centre_m"] for s in cuts])-tower["base_m"]
            delta[:,2] -= h
            shift = 1000*delta@r["axis"]*(1-2*i)
            axes[i,0].plot(shift,h,c=c)
            axes[i,1].plot([np.linalg.norm(s["moment_Nm"][:2])/1e3 for s in cuts],h,c=c)
            axes[i,2].plot([s["force_N"][2]/1e3 for s in cuts],h,c=c)
            points = [s for s in signed if s["stage"]=="LC3" and s["run"]==name and s["tower"]==k]
            # Plot the same north generator of every chord at its actual member ends.
            for j in range(1,5):
                p = sorted((s for s in points if f"_Chord_{j}_" in s["element"]),
                           key=lambda x:(round(float(x["height_m"]),7),-int(x["end"])))
                axes[i,3].plot([float(s["normal_MPa"]) for s in p],
                               [float(s["height_m"]) for s in p],c=c,lw=1,alpha=.85)
    save(fig,"profiles")

    fig, ax = page("Deflected frames in the span plane",
        "LC3   /   Inward horizontal displacement amplified 55×. Grey shows the initial frame. Heights and frame widths in metres.",
        1,4,(12,7.8),sharey=True)
    fig.subplots_adjust(wspace=.15)
    for j,(k,name) in enumerate((k,name) for k in "AB" for name in PAIR):
        a = ax[j]
        guides(a)
        a.set_title(k+"    /    "+LABEL[name][4:], color=PAIR[name])
        a.set_xlim(-.45,2.1)
        if j==0:
            a.set_ylabel("Height  (m)")
        r = run(name)
        axis = np.array(r["axis"][:2])*(1 if k=="A" else -1)
        axis /= np.linalg.norm(axis)
        base = r["states"]["LC3"]["towers"][k]["base_m"]
        mask = [m["element"].startswith(k+"/") for m in r["members"]]
        X = np.array([m["reference_m"] for m in r["members"]])[mask]-base
        with np.load(OUT/(name+".npz")) as data:
            u = data["LC3_u_m"][mask]
        for x,color in ((X,"#bccad1"),(X+55*u,PAIR[name])):
            a.plot((x[:,:,:2]@axis).T,X[:,:,2].T,c=color,lw=.72)
        a.set_xlabel("Inward coordinate  (m)")
    save(fig,"frames")


def forces():
    fig,axes = page("Guy redistribution and shared anchors",
        "LC3   /   Tower-end tension by anchor. Arrows are summed horizontal ground reactions on the rig. Labels give vertical reaction in kN.",
        2,2,(13,8),gridspec_kw={"height_ratios":[1,1.15]})
    for j,k in enumerate("AB"):
        d = run("D")["states"]["LC3"]
        anchors = [a for a in d["anchor_reactions_N"] if a.startswith(k)]
        a = axes[0,j]
        x = np.arange(len(anchors))
        for shift,name,prefix,c,label in [(-.26,"B","Guy_",BLUE,"B upper"),(0,"D","Guy_",TEAL,"D upper"),
                                            (.26,"D","Mid_",ORANGE,"D intermediate")]:
            g = run(name)["states"]["LC3"]["guys"]
            a.bar(x+shift,[g[prefix+t]["tension_N"][0]/1000 if prefix+t in g else np.nan
                           for t in anchors],width=.245,color=c,label=label)
        a.set(xticks=x,xticklabels=anchors,ylim=(0,1.44),ylabel="Tension  (kN)")
        a.axhline(.6,c=NAVY,ls="--",lw=.9)
        a.grid(axis="y")
        a.set_title("Tower "+k+"    /    nominal 0.6 kN")
        a.legend(ncol=3,loc="upper center",fontsize=9)
        a = axes[1,j]
        a.set_title("Anchor reactions    /    "+k+"    ·    D")
        # Translate vector origins to separate columns. Same metric scale in X and Y.
        for i,t in enumerate(anchors):
            fx,fy,fz = np.array(d["anchor_reactions_N"][t])/1000
            a.arrow(i*2,0,fx,fy,width=.032,head_width=.16,length_includes_head=True,
                    color=ORANGE if "Mid_"+t in d["guys"] else TEAL)
            a.scatter(i*2,0,s=16,c=NAVY)
            a.text(i*2,1.57,f"{fz:+.2f}",ha="center",weight="bold")
        a.set(ylim=(-1.6,1.91),xlim=(-1.45,11.45),xticks=x*2,xticklabels=anchors,
              ylabel="North  (kN)",xlabel="East →     /     arrows translated to anchor columns")
        a.set_aspect("equal",adjustable="box")
        a.grid()
    save(fig,"forces")


def sweep():
    fig,axes = page("Interaction of the two nominal pretensions",
        "LC3   /   Equal spacing denotes sampled settings. The separate left column omits intermediate guys. White boxes mark the 600 / 600 N case.",
        2,2,(13,9))
    table = {r["run"]: r for r in rows(OUT/"grid.csv")}
    for ax,(field,title,scale,fmt) in zip(axes.flat,[
        ("peak_MPa","Peak beam stress  ·  MPa",1,".1f"),
        ("increment_sum_mm","Walker-induced closure  ·  mm",1,".2f"),
        ("bending_Nm","Largest section bending  ·  kN m",.001,".2f"),
        ("chord_compression_N","Largest chord compression  ·  kN",.001,".2f")]):
        values = np.array([[float(table[grid_name(u,m)][field]) for m in [None,*MID]]
                           for u in PRELOAD])*scale
        im = ax.imshow(values,cmap="viridis",aspect="auto")
        ax.axvline(.5,c="white",lw=2.5)
        for (i,j),v in np.ndenumerate(values):
            ax.text(j,i,format(v,fmt),ha="center",va="center",fontsize=9,
                    color="white" if im.norm(v)<.53 else "#102638")
        ax.add_patch(Rectangle((1.53,-.47),.94,.94,fc="none",ec="white",lw=2))
        ax.set(xticks=np.arange(8),xticklabels=["Off",*MID],yticks=np.arange(6),yticklabels=PRELOAD,
               xlabel="Intermediate  (N)",ylabel="Upper  (N)")
        ax.tick_params(labelsize=9)
        ax.set_title(title)
    save(fig,"grid")


def paths():
    fig,axes = page("Fixed cuts under increasing midpoint load",
        "Each branch starts at its own 2 kN installation. Points are solved states. Labels show nominal upper / intermediate pretension in N.",
        2,2,(12,8),sharex=True)
    fig.subplots_adjust(hspace=.34)
    for name,color,label in [("B",BLUE,"600 / off"),("D",ORANGE,"600 / 600"),
                              ("u600_m2000",TEAL,"600 / 2000"),("u2000_m2000",VIOLET,"2000 / 2000")]:
        d = [v for v in run(name)["states"].values() if v["line"]]
        x = [v["line"]["axial_N"][0]/1000 for v in d]
        for ax,measure in zip(axes.flat,[
            lambda v:max(t["peak"]["vm_Pa"] for t in v["towers"].values())/1e6,
            lambda v:sum(t["inward_m"] for t in v["towers"].values())*1000,
            lambda v:max(f["max_uplift_m"] for f in v["contact"].values())*1000,
            lambda v:min(t["tension_N"][0] for t in v["guys"].values())]):
            ax.plot(x,[measure(v) for v in d],".-",c=color,label=label)
    for j,(ax,title) in enumerate(zip(axes.flat,["Peak beam stress  ·  MPa","Combined inward motion  ·  mm",
                                                  "Largest corner uplift  ·  mm","Lowest guy tension  ·  N"])):
        ax.set_title(title)
        ax.grid()
        if j>1:
            ax.set_xlabel("A-end line tension  (kN)")
    axes[0,1].legend(fontsize=9)
    save(fig,"paths")


def pressure():
    limit = 10*np.ceil(max(f["peak_Pa"] for n in PAIR for s in ("LC3","T5000") for f in run(n)["states"][s]["contact"].values())/10000)
    fig,axes = page("Pressure and edge opening",
        "Local x right, y up. Shared scale in kPa. The contour separates bearing from uplift. Labels give the maximum corner opening.",
        2,4,(13,7.3),sharex=True,sharey=True)
    fig.subplots_adjust(right=.9,wspace=.17,hspace=.35)
    for j,(name,stage) in enumerate([("B","LC3"),("D","LC3"),("B","T5000"),("D","T5000")]):
        for i,k in enumerate("AB"):
            ax = axes[i,j]
            foot = run(name)["states"][stage]["contact"][k]
            p = np.array(foot["pressure_Pa"])/1000
            im = ax.imshow(p,origin="lower",extent=(-155,155,-155,155),cmap="cividis",vmin=0,vmax=limit)
            axis = 310*((np.arange(len(p))+.5)/len(p)-.5)
            if p.min()==0:
                ax.contour(axis,axis,p,levels=[.01],colors=["white"],linewidths=1.1)
            ax.text(.5,.04,f"Lift   {foot['max_uplift_m']*1000:.3f} mm",ha="center",
                    transform=ax.transAxes,color="white",bbox=dict(fc=NAVY,alpha=.86,ec="none",pad=3))
            if i==0:
                ax.set_title(name+"    /    "+("Walker" if stage=="LC3" else "5 kN"))
            else:
                ax.set_xlabel("x  (mm)")
            if j==0:
                ax.set_ylabel("Tower "+k+"    /    y  (mm)")
    fig.colorbar(im,cax=fig.add_axes([.92,.17,.013,.545]),label="Pressure  (kPa)")
    save(fig,"pressure")


def geometry():
    fig,axes = page("Two guy levels on the recessed towers",
        "Reopened FreeCAD assembly    /    Upper guys in cyan, intermediate ribbons in orange and the highline in pink.",
        2,2,(13,8.9))
    fig.subplots_adjust(left=.055,wspace=.07,hspace=.22,top=.81,bottom=.07)
    for ax,view,title in zip(axes.flat,["axonometric","loops_A","Bowline_A1_0","Bowline_A2"],
            ["Hötting    /    12 anchors, 20 guys","Tower A    /    four separate chord seats",
             "A1.0    /    end brace, 7.118 m", "A2    /    rising diagonals, 7.184 m"]):
        ax.imshow(plt.imread(CAD/(view+".png")))
        ax.set_title(title, fontsize=11, pad=5)
        ax.axis("off")
    fig.text(.055,.02,"Imagery and elevation © Land Tirol, cadastre © BEV, CC BY 4.0. Straight rigging is schematic.",fontsize=9)
    save(fig,"assembly")

    plate = GEO["configuration"]["bottom_plate"]
    pit = GEO["configuration"]["excavation"]
    depth = GEO["terrain_z_mm"]["A"]-GEO["positions_mm"]["A"][2]+plate["plate_mm"]
    w = plate["width_mm"]
    bottom = w+2*pit["bottom_gap_mm"]
    slope = 1/np.tan(np.deg2rad(pit["angle_deg"]))
    top = bottom+2*depth*slope
    fig,axes = page("Inclined excavation through the front legs",
        "Tower-local section in mm    /    The lower face of the plate defines z = 0. The terrain is horizontal at the tower sample.",
        1,2,(13,6.1),gridspec_kw={"width_ratios":[1.45,1]})
    fig.subplots_adjust(wspace=.16,left=.04,top=.78)
    ax = axes[0]
    # The orthographic FreeCAD section is 510 mm high, centred at base + 165.
    ax.imshow(plt.imread(CAD/"section.png"), extent=(-318.75,318.75,-85,425))
    for z,b in [(361,top),(-48,bottom)]:
        ax.annotate("", (b/2,z),(-b/2,z),arrowprops=dict(arrowstyle="<->",color=NAVY))
        for x in (-b/2,b/2):
            ax.plot([x,x],[z,depth if z>0 else 0],lw=.8,c=NAVY)
        ax.text(0,z,f"{b:.1f}",ha="center",va="center",bbox=dict(fc="white",ec="none",pad=2))
    ax.text(0,depth+6,"Terrain    /    305",ha="center",fontsize=9)
    ax.text(0,16,"310 × 5 plate",ha="center",fontsize=9)
    ax.text(204,62,"70°",color=ORANGE,weight="bold")
    x = bottom/2 + 160*slope
    ax.arrow(x,160,-63,63*slope,color=ORANGE,width=2,head_width=10,length_includes_head=True)
    ax.text(176,207,"Wall normal",ha="center",color=ORANGE,fontsize=9)
    ax.set_title("FreeCAD section    /    local y = −120")
    ax.set_axis_off()
    ax = axes[1]
    z = np.linspace(0,depth,300)
    # Zoom the first 42 mm from the bottom. Tube radius from H34V section data.
    ax.fill_betweenx(z,bottom/2+z*slope,205,color="#e1cfb5")
    ax.plot(bottom/2+z*slope,z,color=ORANGE)
    ax.add_patch(Rectangle((120,0),w/2-120,plate["plate_mm"],color=NAVY))
    ax.add_patch(Rectangle((141.15,5),3,50,color=BLUE))
    ax.text(139,24,"H34V",ha="right",c=BLUE,weight="bold")
    ax.annotate("10 mm",xy=(160,0),xytext=(160,-6),ha="center",color=NAVY)
    ax.annotate("",xy=(155,-2),xytext=(165,-2),arrowprops=dict(arrowstyle="<->",color=NAVY))
    ax.text(179,19,"Gravel",color="#78512e",rotation=70,ha="center")
    ax.axhline(0,color=NAVY,lw=.8)
    ax.set(xlim=(128,187),ylim=(-8,42),xlabel="Local x  (mm)",ylabel="z  (mm)")
    ax.set_aspect("equal")
    ax.set_title("Detail    /    lower right edge")
    save(fig,"section")


def transition():
    fig,axes = page("Redistribution through the X34V lower panel",
        "Tower A   /   LC3. Chord 3 uses the same north-facing fibre at each end. The last panel shows the change since LC2.",
        1,4,(13.4,6.6),sharey=True)
    key(fig)
    fig.subplots_adjust(wspace=.19,left=.14)
    points = rows(OUT/"signed.csv")
    for name,color in PAIR.items():
        cuts = run(name)["states"]["LC3"]["towers"]["A"]["cuts"]
        h = [s["height_m"] for s in cuts]
        axes[0].plot([np.linalg.norm(s["moment_Nm"][:2]) for s in cuts],h,".-",c=color)
        axes[1].plot([s["force_N"][2]/1000 for s in cuts],h,".-",c=color)
        for j,field in enumerate(["normal_MPa","delta_LC2_MPa"],2):
            p = [s for s in points if s["stage"]=="LC3" and s["run"]==name and
                 s["tower"]=="A" and "_Chord_3_" in s["element"]]
            for a,b in zip(p[::2],p[1::2]):
                if float(a["height_m"]) < 7.5 and float(b["height_m"]) > 6.8:
                    axes[j].plot([float(a[field]),float(b[field])],
                                 [float(a["height_m"]),float(b["height_m"])],".-",c=color)
    for j,(ax,title) in enumerate(zip(axes,["Bending  ·  N m","Compression  ·  kN",
                                            "Normal  ·  MPa","Change  ·  MPa"])):
        ax.set_title(title)
        ax.set_ylim(6.88,7.44)
        ax.set_yticks([6.9,7,7.1,7.18409,7.3,7.4],["6.90","Join    7.00","Brace    7.10","7.184","7.30","7.40"])
        for h in [7,7.1,*HEIGHTS]:
            ax.axhline(h,color=ORANGE if h>7.1 else NAVY,ls="--",lw=1,alpha=.6)
        ax.grid(axis="x")
    axes[0].set_ylabel("Height from base  (m)")
    fig.text(.14,.02,"Orange dashes mark the loop centres at 7.118 and 7.184 m. Dots mark panel cuts or element ends.",fontsize=9.5)
    save(fig,"transition")


if __name__ == "__main__":
    DEST.mkdir(exist_ok=True)
    geometry()
    profiles()
    transition()
    forces()
    sweep()
    paths()
    pressure()
