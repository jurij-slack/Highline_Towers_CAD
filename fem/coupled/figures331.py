"""Rebuild local scientific figures from accepted traces and audit tables."""
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

from .audit331 import OUT, RUNS
from .transition import cable

FIG = OUT/"figures"
RED, BLUE, GREY, GOLD = "#b54128", "#006e83", "#434d65", "#b37a0d"


def trace(name):
    with np.load(RUNS/name/"A.npz") as f:
        return dict(f)


def page(title):
    fig, grid = plt.subplots(2, 2, figsize=(11, 6.7), layout="constrained")
    fig.suptitle(title, fontsize=15, weight="bold", color="#18243a")
    return fig, grid.ravel()


def label(ax, title, x, y):
    ax.set(title=title, xlabel=x, ylabel=y)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8, framealpha=.92)


def element():
    fig, (a, b, c, d) = page("A single interval crossing zero tension")
    t = cable(EA=4e5)
    x = np.linspace(-2, 2, 101)
    p, q = t.zero.copy(), t.zero.copy()
    p[0] = .001
    def audit(u, v):
        return t.guy_step(u, v, True)[2][0, 0]
    endpoints, means = [], []
    for z in x:
        q[0] = -.001*z
        endpoints.append(t.evaluate(q, t.force, t.history)[2][0])
        means.append(audit(p, q)[4])
    a.plot(x, np.maximum(x, 0)*400, color=GREY, label="Analytical endpoint")
    a.plot(x[::5], endpoints[::5], "o", ms=5, mfc="white", color=BLUE, label="Physical output")
    a.plot(x, means, color=RED, label="Integration mean from −1 mm")
    label(a, "Constitutive law and step force", "Final extension (mm)", "Tension (N)")
    for reverse, color, name in [(False, BLUE, "Engaging"), (True, RED, "Releasing")]:
        points = []
        z = np.linspace(0, 1, 41)
        for f in z:
            p[0], q[0] = .002*f, -.002*(1-f)
            points.append(audit(q, p) if reverse else audit(p, q))
        b.plot(z, np.array(points)[:, 0], color=color, label=name+" · trapezoid")
    b.plot(z, np.array(points)[:, 1], "k--", label="Discrete gradient")
    label(b, "2 mm excursion at 400 kN/m", "Slack fraction of excursion", "Artificial work (J)")
    b.set_ylim(-.23, .32)
    b.legend(ncol=2, fontsize=7, loc="upper center")
    rows = np.genfromtxt(OUT/"transition.csv", delimiter=",", names=True, dtype=None, encoding=None)
    for rule, color in [("trapezoid", RED), ("gradient", BLUE)]:
        r = rows[(rows["kg"]==1) & (rows["cycles"]==3) & (rows["rule"]==rule)]
        for ax, key in [(c, "max_error_m"), (d, "max_drift_J")]:
            ax.loglog(r["dt_s"]*1000, r[key], "o-", color=color, label=rule.capitalize())
    c.loglog([1.2, 4.8], [3e-5, 4.8e-4], "k:", label="Order 2")
    label(c, "Three cycles against exact event times", "Step (ms)", "Max position error (m)")
    label(d, "Point mass and unilateral spring", "Step (ms)", "Max absolute drift (J)")
    return fig


def balance():
    fig, (a, b, c, d) = page("Zero Rayleigh damping  /  D, 500 µs, 16 intervals, 2 µs line clock")
    for name, legend, color in [("archive", "Archived unguarded", GREY),
                                ("old_zero", "Guarded trapezoid", RED),
                                ("zero", "Discrete gradient", BLUE)]:
        x = trace(name)
        t = x["time"]
        a.plot(t, x["global_error"], color=color, label=legend)
        if name != "archive":
            b.plot(t, x["global_error"], color=color, label=legend)
        else:
            for guy in ("Guy_A2", "Guy_A3", "Mid_A3"):
                c.plot(t, x["guy_work"][:, list(x["names"]).index(guy)], label=guy)
        if name == "zero":
            for guy in ("Guy_A2", "Guy_A3", "Mid_A3"):
                d.plot(t, x["guy_work"][:, list(x["names"]).index(guy)]*1e12, lw=.7, label=guy)
    b.axhline(-5, ls=":", color=GREY, label="−5 J screen")
    for ax, title, units in [(a, "Three rejected histories", "Global residual (J)"),
                             (b, "Guarded runs only", "Global residual (J)"),
                             (c, "Archived guy work", "Cumulative error (J)"),
                             (d, "Corrected guy work at roundoff scale", "Cumulative error (pJ)")]:
        label(ax, title, "Time (s)", units)
    d.legend(ncol=3, fontsize=7)
    return fig


def response():
    fig, (a, b, c, d) = page("Standing release  /  D, 1% Rayleigh targets, 32 intervals, 1 µs line clock")
    for name, color, legend in [("old_standing", RED, "Trapezoid 500 µs"),
                                ("standing", BLUE, "Gradient 500 µs")]:
        x = trace(name)
        t = x["time"]
        i = list(x["names"]).index("Guy_A3")
        a.plot(t, x["force"][:, i], lw=.9, color=color, label=legend)
        b.plot(t, x["vm"], lw=.8, color=color, label=legend)
        c.plot(t, x["head"][:, 0], lw=1, color=color, label=legend)
        d.plot(t, x["global_error"], color=color, label=legend)
    for name, color in [("fine", GREY), ("fine125", GOLD)]:
        x = trace(name)
        d.plot(x["time"], x["global_error"], color=color,
               label="Gradient "+("250" if name=="fine" else "125")+" µs")
    label(a, "A3 at the tower", "Time (s)", "Endpoint tension (N)")
    label(b, "Tower A section envelope", "Time (s)", "Von Mises stress (MPa)")
    label(c, "Tower A head", "Time (s)", "Inward displacement (mm)")
    label(d, "Full system", "Time (s)", "Global residual (J)")
    return fig


def refinement():
    fig, (a, b, c, d) = page("Resolution, wall time and error  /  six-second D histories")
    for names, legend, color, mark in [
        (["old_standing", "old_fine"], "1% · trapezoid", RED, "s"),
        (["standing", "fine", "fine125"], "1% · gradient", BLUE, "o"),
        (["micro500", "micro250", "zero125"], "Zero · gradient", GREY, "^"),
    ]:
        rows = [json.loads((RUNS/name/"audit.json").read_text()) for name in names]
        h = [r["balance"][0]["H_us"] for r in rows]
        errors = [r["balance"][0]["max_J"] for r in rows]
        times = [r["cost"][0]["wall"] for r in rows]
        stress = [max(u["VM_MPa"] for u in r["response"]) for r in rows]
        guys = [sum(u["gain_J"] for u in r["work"]) for r in rows]
        for ax, x, y in [(a, h, errors), (b, times, errors), (c, h, stress), (d, h, guys)]:
            ax.plot(x, y, mark+"-", color=color, label=legend)
            for i, r in enumerate(rows):
                if r["balance"][0]["screen"] == "FAIL":
                    ax.plot(x[i], y[i], "x", color="black", ms=10, mew=1.6)
    for ax in (a, c, d):
        ax.set_xticks([125, 250, 500])
    for ax in (a, b, d):
        ax.set_yscale("log")
    label(a, "Global balance   × rejected", "Structural step (µs)", "Max absolute error (J)")
    label(b, "Cost under concurrent load", "Integration time (s)", "Max absolute error (J)")
    label(c, "Stress sensitivity   × diagnostic only", "Structural step (µs)", "Peak VM (MPa)")
    label(d, "Positive work summed before cancellation", "Structural step (µs)", "Guy gain (J)")
    return fig


def main():
    FIG.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update({"axes.spines.right": False, "axes.spines.top": False,
                         "axes.grid": True, "grid.alpha": .18, "font.size": 9,
                         "axes.titlesize": 11, "axes.titleweight": "bold"})
    with PdfPages(FIG/"integration.pdf") as pdf:
        for draw in (element, balance, response, refinement):
            fig = draw()
            fig.savefig(FIG/(draw.__name__+".png"), dpi=160)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
