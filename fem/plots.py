"""Headless plots of computed forces and current geometry."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize

NAVY, TEAL, RED, GOLD = "#183451", "#008278", "#c14226", "#cd821a"


def finish(fig, path):
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def render(out, cases, members):
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b3c2cd",
            "text.color": NAVY,
            "axes.labelcolor": NAVY,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.axisbelow": True,
        }
    )
    last = cases["LC3"]
    a, b = last["line"]["ends_m"]
    e = b - a
    e[2] = 0
    e /= np.linalg.norm(e)
    perp = np.cross([0, 0, 1], e)
    fig, axes = plt.subplots(2, 1, figsize=(13, 7), layout="constrained")
    fig.suptitle(
        "Hötting   /   Deformed installation     •     LC3", fontsize=17, fontweight="bold"
    )
    for ax, vertical in zip(axes, ([0, 0, 1], perp)):

        def project(p, vertical=vertical, ax=ax):
            return ((p - a) @ e, p @ vertical if ax is axes[0] else (p - a) @ perp)

        for g in last["guys"].values():
            x, y = project(g["nodes_m"])
            ax.plot(x, y, color="#7694a8", lw=1.3, marker="o", markevery=[-1], ms=4)
        for m in members["LC3"]:
            ax.plot(*project(m["reference_m"] + m["u_m"]), color=NAVY, lw=0.65)
        for key, s in last["line"]["sections"].items():
            color = RED if key.startswith("end") else TEAL if key.startswith("loop") else NAVY
            ax.plot(*project(s["nodes_m"]), color=color, lw=2.2 if color != TEAL else 1.4)
            if ax is axes[0] and color != TEAL:
                ax.plot(
                    *project(cases["LC2"]["line"]["sections"][key]["nodes_m"]),
                    ls="--",
                    color=GOLD,
                    lw=1.6,
                )
        for k, t in last["towers"].items():
            ax.annotate(
                k,
                project(t["head_m"]),
                xytext=(0, 8),
                textcoords="offset points",
                ha="center",
                weight="bold",
                fontsize=12,
            )
        ax.set_aspect("equal", adjustable="box")
        ax.grid(color="#e0e9eb", lw=0.8)
        ax.set_xlim(-16, 67)
        ax.set_xticks(np.arange(-10, 65, 10))
    axes[0].set_ylim(-1, 15.2)
    axes[0].set_ylabel("Site Z (m)")
    axes[0].set_title("Elevation    /    Current scale", fontsize=11)
    centre = last["line"]["sections"]["centre"]["nodes_m"]
    mid = centre[len(centre) // 2]
    xy = ((mid - a) @ e, mid[2])
    axes[0].plot(*xy, "o", color=RED)
    axes[0].annotate(
        f"Midpoint sag   {last['line']['sag_m']:.3f} m",
        xy,
        xytext=(0, -30),
        textcoords="offset points",
        ha="center",
        weight="bold",
    )
    axes[1].set_ylim(-12, 12)
    axes[1].set_xlabel("Along span from A (m)")
    axes[1].set_ylabel("Transverse (m)")
    axes[1].set_title("Plan    /    All twelve anchors", fontsize=11)
    for color, label, style in [
        (NAVY, "Main and towers", "-"),
        (TEAL, "Outer backup", "-"),
        (RED, "Bungee", "-"),
        (GOLD, "Unloaded main", "--"),
        ("#7694a8", "Guy", "-"),
    ]:
        axes[1].plot([], [], color=color, lw=2, ls=style, label=label)
    axes[1].legend(loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.17))
    finish(fig, out / "installation.png")

    fig, axes = plt.subplots(1, 8, figsize=(12, 7), sharey=True, layout="constrained")
    fig.suptitle("Beam end von Mises stress   /   MPa", fontsize=16, fontweight="bold")
    norm = Normalize(0, max(max(m["vm_Pa"]) for rows in members.values() for m in rows) / 1e6)
    for ax, (case, k) in zip(axes, [(case, k) for case in cases for k in "AB"]):
        group = [m for m in members[case] if m["tower"] == k]
        group.sort(key=lambda m: max(m["vm_Pa"]))
        base = cases[case]["towers"][k]["base_m"]
        lines = [(m["reference_m"] + m["u_m"] - base)[:, [0, 2]] for m in group]
        values = np.array([max(m["vm_Pa"]) for m in group]) / 1e6
        lc = LineCollection(
            lines,
            linewidths=[2.6 if m["kind"] == "chord" else 1.35 for m in group],
            cmap="magma_r",
            norm=norm,
            array=values,
        )
        ax.add_collection(lc)
        ax.set(xlim=(-0.28, 0.28), ylim=(-0.15, 12.25), xticks=[], xlabel=f"{values.max():.2f}")
        ax.set_title(f"{case}   {k}", loc="center", fontsize=11)
        ax.spines["left"].set_visible(False)
        ax.grid(axis="y", color="#e0e9eb")
    axes[0].set_ylabel("Height above base (m)")
    fig.colorbar(lc, ax=axes, shrink=0.8, label="Larger end value (MPa)")
    fig.supxlabel(
        "East projection with expanded width   /   Tower peaks below each view (MPa)", fontsize=10
    )
    finish(fig, out / "stress.png")

    fig, ax = plt.subplots(figsize=(12, 5), layout="constrained")
    keys = list(last["guys"])
    x = np.arange(len(keys))
    for j, (k, color, label) in enumerate(
        zip(
            ("LC1", "LC2", "LC3"),
            ("#97aeb9", TEAL, NAVY),
            ("LC1   Guys", "LC2   Installed", "LC3   Standing"),
        )
    ):
        values = [cases[k]["guys"][name]["tension_N"][0] for name in keys]
        bars = ax.bar(x + (j - 1) * 0.25, values, 0.24, color=color, label=label)
        if j == 2:
            ax.bar_label(bars, fmt="%.0f", padding=3, fontsize=9)
    ax.set_xticks(x, [key.removeprefix("Guy_") for key in keys])
    ax.axvline(5.5, color="#b7c8d0", lw=1)
    ax.set_ylim(0, 1350)
    ax.grid(axis="y", color="#e0e9eb")
    ax.set_title("Guy tension   /   First element at each plate", pad=16, fontsize=15)
    ax.set_ylabel("Axial tension (N)")
    ax.legend(ncol=3, loc="upper left", frameon=False)
    finish(fig, out / "guys.png")
