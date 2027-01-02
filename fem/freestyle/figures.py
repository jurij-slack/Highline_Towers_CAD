"""Report panels. Shared scales across like quantities."""

import csv

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.collections import LineCollection
from scipy.signal import periodogram

from ..dynamics.figures import geometry, projection
from .results import OUT, RUNS, history, norm, sections

TEAL, INK, GOLD, RED = "#008578", "#183651", "#cd8520", "#bd4338"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": INK,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "font.size": 10,
        "axes.prop_cycle": plt.cycler(color=[TEAL, GOLD, INK, RED]),
    }
)


def table(name):
    with (OUT / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def finish(fig, key):
    for ax in fig.axes:
        if ax.get_xlabel():
            ax.grid(axis="y", alpha=0.2)
            ax.margins(x=0.01)
    fig.savefig(OUT / (key + ".png"), dpi=145, bbox_inches="tight")
    plt.close(fig)


def plot():
    ts, _, d, _ = history("Chang")
    seat = history("Cseat")[2]
    asc = history("Cascent")[2]
    ab = history("ABhang")[2]
    fig, ax = plt.subplots(2, 2, figsize=(12, 6.8), layout="constrained")
    for b, title in [(d, "Upper turn"), (asc, "Ascent"), (seat, "Remount")]:
        ax[0, 0].plot(
            b["time"], b["z"][:, 0], label=title, lw=1.6, ls="--" if b is seat else "-"
        )
        ax[1, 0].plot(
            b["time"], norm(b["load"][:, 0]) / 1000, lw=1, ls="--" if b is seat else "-"
        )
    for b, title in [(d, "Coupled"), (ab, "One-way")]:
        t = b["time"]
        ax[0, 1].plot(t, b["stress"][:, 0], lw=1, label=title)
        ax[1, 1].plot(
            t, (b["head"][:, 0, :3] - b["head"][0, 0, :3]) @ ts[0].axis * 1000, lw=1.2
        )
    for a, title in zip(
        ax.flat,
        [
            "Walker height relative to exit A  /  m",
            "Tower A envelope  /  MPa",
            "Coupled traction A  /  kN",
            "Head A inward travel  /  mm",
        ],
    ):
        a.set(title=title, xlabel="Time  /  s")
    for a in ax[:, 1]:
        a.set_xlim(10.7, 14.0)
        a.axvline(10.82, color=INK, lw=0.8, ls=":")
    for a in ax[0]:
        a.legend(frameon=False, ncol=3, fontsize=9)
    finish(fig, "arrest")
    fig, ax = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    for b, title in [(d, "Upper turn"), (seat, "Remount")]:
        t = b["time"]
        ax[0, 0].plot(t, b["pull"] + b["muscle"], label=title)
        ax[0, 1].plot(
            t,
            b["air"][:, 1]
            + b["rubber"]
            + b["web"]
            + b["slide"]
            + b["release"]
            + b["grip"]
            + b["cushion"]
            + b["lateral"],
            label=title,
        )
    for j in range(2):
        ax[1, 0].plot(t, d["to_plate"][:, j], label=ts[j].side)
        ax[1, 1].plot(t, d["damping"][:, j], label=ts[j].side)
    for a, title in zip(
        ax.flat,
        [
            "Leg and hand input  /  J",
            "Line and walker losses  /  J",
            "Net work into towers, passive branch  /  J",
            "Rayleigh loss, passive branch  /  J",
        ],
    ):
        a.set(title=title, xlabel="Time  /  s")
        a.legend(frameon=False)
    finish(fig, "energy")


def supports():
    fig, ax = plt.subplots(
        3, 2, figsize=(12, 9), layout="constrained", height_ratios=[1, 1, 1.3]
    )
    for j, label in enumerate(("Chang", "Cnoair")):
        ts, _, d, _ = history(label)
        t = d["time"]
        a = ax[0, j]
        for i, k in enumerate(ts[0].names):
            a.plot(
                t,
                d["guys"][:, 0, 0, i],
                color=TEAL if i < 6 else GOLD,
                lw=0.8,
                label={0: "Upper", 6: "Middle"}.get(i),
            )
        a.set(
            xlabel="Time  /  s",
            title=("Upper turn" if not j else "No air, standing")
            + "   ·   A tension  /  N",
            ylim=(-50, 1700),
        )
        a.legend(frameon=False, ncol=2)
        a = ax[1, j]
        for i in [2, 3]:
            k = ts[0].names[i]
            a.plot(t, d["guys"][:, 0, 1, i], label=k[4:], lw=0.9)
        a.set(
            title="Minimum along A2 and A3  /  N", xlabel="Time  /  s", ylim=(-15, 560)
        )
        a.set_xlim((10.7, 13.3) if not j else (0, 1.25))
        a.axhline(0, color=INK, lw=0.6)
        a.legend(frameon=False, ncol=2)
    tower, _, d, _ = history("Cupper")
    for j, t in enumerate(tower):
        i = d["soil"][::5, j, 4].argmin()
        p = sections(t, d["q"][i : i + 1, j])[2].reshape(24, 24) / 1000
        im = ax[2, j].imshow(p, origin="lower", vmin=0, vmax=160, cmap="magma")
        ax[2, j].set(
            title=f"Upper only   ·   {t.side} at {i / 100:.2f} s",
            xlabel="Contact cell",
            ylabel="Contact cell",
        )
        inset = ax[2, j].inset_axes([1.37, 0.1, 0.76, 0.8])
        inset.plot(d["time"], d["slip"][:, j] * 1000)
        inset.set(title="Slip  /  mm", xlabel="Time  /  s", ylim=(0, 1.8))
    fig.colorbar(im, ax=ax[2, :], label="Pressure  /  kPa", shrink=0.8)
    finish(fig, "supports")


def modes():
    fig, ax = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    for label, title in [
        ("Cstand", "Standing"),
        ("Cstrong", "Pumping"),
        ("Chang", "Upper turn"),
    ]:
        f = history(label)[2]["forces"]
        hz, S = periodogram(f[:, 1:4], fs=4000, window="hann", axis=0)
        ax[0, 0].loglog(hz[1:], S[1:].sum(1) ** 0.5, lw=0.7, label=title)
    ax[0, 0].set(
        xlim=(0.1, 300),
        ylim=(0.01, 1500),
        title="Traction A  /  N per √Hz",
        xlabel="Frequency  /  Hz",
    )
    for side in "AB":
        r = [x for x in table("frf") if x["tower"] == side]
        ax[0, 1].semilogy(
            [float(x["hz"]) for x in r], [float(x["inward"]) for x in r], label=side
        )
        r = [
            x
            for x in table("static")
            if x["tower"] == side and x["run"].startswith("C") and x["state"] == "fibre"
        ]
        ax[1, 0].scatter(
            [float(x["static_MPa"]) for x in r],
            [float(x["dynamic_MPa"]) for x in r],
            label=side,
        )
    ax[1, 0].plot([-8, 8], [-8, 8], "--", color=INK, lw=0.8)
    ax[1, 0].set(
        title="Largest sampled excursion at a fixed fibre",
        xlabel="Static change  /  MPa",
        ylabel="Dynamic change  /  MPa",
    )
    ax[0, 1].set(
        title="Inward exit compliance  /  mm per kN", xlabel="Frequency  /  Hz"
    )
    for label in ("Cstand", "ABstand"):
        r = [x for x in table("filtered") if x["run"] == label and x["tower"] == "A"]
        ax[1, 1].plot(
            ["6", "40", "100", "Raw"],
            [float(x["amplitude_MPa"]) for x in r[1:] + r[:1]],
            "o-",
            label=label,
        )
    ax[1, 1].set(
        title="A end member half-range  /  MPa", xlabel="Low-pass cutoff  /  Hz"
    )
    for a in ax.flat:
        a.legend(frameon=False, fontsize=9)
    finish(fig, "frequency")


def distribution():
    fig, ax = plt.subplots(
        2, 3, figsize=(12, 6), width_ratios=[1, 1, 4], layout="constrained"
    )
    for j, (label, title) in enumerate(
        [("Cstand", "Standing"), ("Chang", "Upper turn")]
    ):
        ts, _, d, _ = history(label)
        for k, t in enumerate(ts):
            pos = geometry(t, t.q0)[0] @ projection(t)
            pos[:, :, 0] *= 5
            field = LineCollection(
                pos, array=d["vm"][k], cmap="inferno", clim=(0, 30), linewidth=2.2
            )
            ax[j, k].add_collection(field)
            ax[j, k].autoscale()
            ax[j, k].set_xticks([])
            ax[j, k].set_title("Tower " + t.side)
            with np.load(RUNS / label / ("native" + t.side + ".npz")) as s:
                ax[j, 2].plot(s["time"], s["stress"], lw=0.95, label=t.side)
        ax[j, 2].set(
            title=title + "   ·   signed critical stress  /  MPa",
            xlabel="Time  /  s",
            ylim=(-24, 10),
        )
        ax[j, 2].legend(frameon=False)
    fig.colorbar(field, ax=ax[:, :2], label="Peak von Mises  /  MPa")
    finish(fig, "stress")


if __name__ == "__main__":
    plot()
    supports()
    modes()
    distribution()
