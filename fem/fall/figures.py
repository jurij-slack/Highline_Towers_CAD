"""Generate print and screen figures from the exported state archive."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

from .model import OUT, settings

INK = "#162f49"
TEAL = "#00796d"
BLUE = "#2266a3"
RED = "#bf4925"
GOLD = "#b78018"
GRAY = "#667689"


def figure(title, subtitle, n, width=10):
    fig, axes = plt.subplots(n, 1, figsize=(width, 1.94*n+1.5), sharex=True)
    fig.subplots_adjust(left=.112, right=.965, bottom=.095, top=1-1.28/fig.get_figheight(), hspace=.51)
    fig.text(.044, .965, title, size=17, weight="bold", va="top")
    fig.text(.044, .965-.34/fig.get_figheight(), subtitle, size=10, color=GRAY, va="top")
    fig.text(.965, .96, "FEM 3.1    /    D", ha="right", color=TEAL, weight="bold")
    for ax in axes:
        ax.grid(axis="y", color="#dde6ed", lw=.65)
        ax.tick_params(length=0, pad=5, labelsize=9)
        ax.set_axisbelow(True)
        ax.margins(x=0, y=.1)
    axes[-1].set_xlabel("Time after foot release (s)", labelpad=6)
    return fig, axes


def render(folder):
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.spines.left": False, "axes.edgecolor": "#c2cfdb",
                         "axes.labelcolor": INK, "text.color": INK, "xtick.color": GRAY,
                         "ytick.color": GRAY, "pdf.fonttype": 42, "font.size": 10})
    out = folder/"figures"
    out.mkdir(exist_ok=True)
    s = settings(folder/"summary.json")
    h = np.load(folder/"history.npz")
    t, bins = h["time_s"], h["bin_start_s"]
    first = s["events"][0]["time_s"]
    pdf = PdfPages(out/"fall.pdf")

    def save(name, fig, axes):
        for ax in axes:
            ax.legend(loc="lower left", bbox_to_anchor=(0., 1.), ncol=4, frameon=False,
                      fontsize=9, handlelength=2, borderaxespad=0., columnspacing=1.6)
        fig.savefig(out/(name+".png"), dpi=190)
        pdf.savefig(fig)
        plt.close(fig)

    def series(ax, label, y, color, x=t, **kwargs):
        ax.plot(x, y, label=label, color=color, lw=kwargs.pop("lw", 1.25), **kwargs)

    fig, axes = figure("Rebound and arrest", "Up is positive. Displacements are relative to each point at release. The ring shares the line midpoint.", 4)
    path = dict(zip(h["paths"], h["path_nodes"]))
    q = h["position_m"]
    quarter = q[:, path["outer_A_main"][len(path["outer_A_main"])//2], 2]
    for label, y, color in (("Walker COM", h["com_z_m"], INK),
                            ("Ring / centre", h["ring_z_m"], TEAL), ("A outer midpoint", quarter, GOLD)):
        series(axes[0], label, y-y[0], color)
    axes[0].set_ylabel("Rise (m)")
    series(axes[1], "Walker velocity", h["com_v_m_s"], BLUE)
    axes[1].set_ylabel("m/s")
    series(axes[2], "Net acceleration", h["com_a_m_s2"], RED, lw=.7)
    axes[2].set_ylabel("m/s²")
    series(axes[3], "Leash • 1 ms maxima", h["leash_N_peak"]/1000, TEAL, bins, lw=.8)
    axes[3].set_ylabel("kN")
    for ax in axes:
        ax.axvline(first, color=GRAY, ls=":", lw=1)
    save("motion", fig, axes)

    fig, axes = figure("The first 200 milliseconds", "The dashed line marks first engagement. The walker is still descending when the leash releases again.", 3)
    series(axes[0], "Harness", h["harness_m"][:, 2]-q[0, -3, 2], INK)
    series(axes[0], "Ring", h["ring_z_m"], TEAL)
    axes[0].set_ylabel("z from A (m)")
    series(axes[1], "Walker", h["com_v_m_s"], INK)
    series(axes[1], "Ring", h["ring_v_m_s"], TEAL)
    axes[1].set_ylabel("m/s")
    series(axes[2], "Leash", h["leash_N"]/1000, RED)
    axes[2].set_ylabel("kN")
    for ax in axes:
        ax.set_xlim(0, .2)
        traces = np.array([line.get_ydata()[t<=.2] for line in ax.lines])
        pad = np.ptp(traces)*.12
        ax.set_ylim(traces.min()-pad, traces.max()+pad)
        ax.axvline(first, color=GRAY, ls="--", lw=.9)
    save("engagement", fig, axes)

    fig, axes = figure("Forces along the line", "Maximum element tension in each path at 1 ms snapshots. Dotted lines mark the Dyneemite chart limit.", 4)
    for ax, pair in zip(axes, (("outer_A_main", "outer_B_main"), ("loop_A_backup", "loop_B_backup"),
                               ("centre_main", "centre_backup"), ("end_A_rubber", "end_B_rubber"))):
        for name, color in zip(pair, (BLUE, RED)):
            series(ax, name.replace("_", " ").capitalize().replace(" a ", " A ").replace(" b ", " B "),
                   h[name+"_max_N"]/1000, color, lw=.52, alpha=.85)
        if ax != axes[-1]:
            ax.axhline(8, color=INK, ls=":", lw=1)
        ax.set_ylabel("kN")
    save("paths", fig, axes)

    fig, axes = figure("Traction on the two tower heads", "Site axes. Fine traces show 1 ms snapshots. The lower panel includes each 1 ms maximum and a 20 ms mean.", 4)
    for ax, axis, name in zip(axes, "ENU", ("East", "North", "Up")):
        for side, color in zip("AB", (BLUE, RED)):
            series(ax, side+" • "+name, h[side+"_"+axis+"_N"]/1000, color, lw=.48, alpha=.85)
        ax.set_ylabel("kN")
    for side, color in zip("AB", (BLUE, RED)):
        k = side+"_N"
        series(axes[3], side+" • peak", h[k+"_peak"]/1000, color, bins, lw=.58, alpha=.55)
        mean = np.convolve(h[k+"_mean"], np.ones(20)/20, mode="valid")
        series(axes[3], side+" • mean", mean/1000, color, bins[:len(mean)]+.01)
    axes[-1].axhline(5, color=INK, ls=":", lw=1)
    axes[-1].set_ylabel("Norm (kN)")
    save("towers", fig, axes)

    fig, axes = figure("Rubber assemblies and limiters", "Extension is arc length minus 1.50 m. The two limiters at each end follow the same nodes.", 3)
    for side, color in zip("AB", (BLUE, RED)):
        key = "end_"+side+"_"
        series(axes[0], side+" • extension", h[key+"rubber_m"]-1.5, color)
        series(axes[1], side+" • rubber energy", h[key+"rubber_J"]/1000, color)
        active = h[key+"internal_active"] | h[key+"external_active"]
        series(axes[2], side+" • either limiter", active.any(1).astype(int), color,
               ls="--" if side=="B" else "-")
    axes[0].set_ylabel("m")
    axes[1].set_ylabel("kJ")
    axes[2].set_yticks([0, 1], ["Slack", "Engaged"])
    axes[2].set_ylim(-.12, 1.12)
    save("rubber", fig, axes)

    fig, axes = figure("Mechanical energy and impulse", "Changes from release. The momentum check includes the weight, both supports and the horizontal walker guide.", 3)
    kinetic = h["line_K_J"]+h["walker_K_J"]
    gravity = h["line_G_J"]+h["walker_G_J"]
    elastic = h["total_J"]-kinetic-gravity
    for label, y, color in (("Elastic", elastic, TEAL), ("Gravity", gravity, RED),
                             ("Kinetic", kinetic, BLUE)):
        series(axes[0], label, (y-y[0])/1000, color, lw=1.)
    axes[0].set_ylabel("kJ")
    series(axes[1], "Total energy error", h["error_J"], INK, lw=.7)
    axes[1].set_ylabel("J")
    r = np.linalg.norm([h[f"residual_{axis}_Ns"] for axis in "ENU"], axis=0)
    series(axes[2], "Momentum minus external impulse", r*1e9, TEAL)
    axes[2].set_ylabel("10⁻⁹ N s")
    save("balance", fig, axes)
    if (folder/"convergence.csv").exists():
        data = np.genfromtxt(folder/"convergence.csv", delimiter=",", names=True)
        fig, ax = plt.subplots(2, 2, figsize=(10, 6.3), sharey="row", sharex="col")
        fig.subplots_adjust(left=.095, right=.965, bottom=.13, top=.75, hspace=.23, wspace=.15)
        fig.text(.044, .95, "Peak sensitivity over six seconds", size=17, weight="bold", va="top")
        fig.text(.044, .88, "Each panel follows a different refinement sequence. Dashed traces show the peak 20 ms mean.",
                 color=GRAY)
        for col, rows in enumerate((data[data["step_us"]==1], data[data["n"]==32])):
            x = np.arange(len(rows))
            for row, keys in enumerate((("A_N", "B_N"), ("leash_N",))):
                panel = ax[row, col]
                panel.grid(axis="y", color="#dde6ed", lw=.65)
                for k, color in zip(keys, (BLUE, RED) if row==0 else (TEAL,)):
                    for suffix, style in (("", "-"), ("_20ms", "--")):
                        panel.plot(x, rows[k+suffix]/1000, marker="o", markersize=4, color=color,
                                   ls=style, label=k.split("_")[0].capitalize() if not suffix else None)
                if col==0:
                    panel.set_ylabel(["Tower (kN)", "Leash (kN)"][row])
            field = ("n", "step_us")[col]
            ax[1,col].set_xticks(x, [f"{v:g}" for v in rows[field]])
            ax[1,col].set_xlabel(("Elements per section at 1 µs", "Time step (µs) at 32 elements")[col])
        handles = [line for panel in ax[:, 0] for line in panel.lines[::2]]
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.08,.85), ncol=3, frameon=False)
        fig.savefig(out/"convergence.png", dpi=190)
        pdf.savefig(fig)
        plt.close(fig)
    pdf.close()
    h.close()


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    render(parser.parse_args().output)
