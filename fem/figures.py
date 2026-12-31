"""Static figures from the audited FEM 2 archives."""

import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

from .analysis import BASE
from .study import EA, OUT, PRELOAD, load

NAVY = "#15364b"
TEAL = "#007f7a"
COPPER = "#b94425"
GRAY = "#7792a2"
FIG = OUT / "figures"


def state(name, case="LC3"):
    return load(OUT / (name + ".json.gz"))["states"][case]


def panel(title, r, c, size, **kw):
    fig, axes = plt.subplots(r, c, figsize=size, layout="constrained", **kw)
    fig.suptitle(title, fontsize=16, fontweight="bold")
    return fig, axes


def save(fig, key):
    fig.savefig(FIG / (key + ".png"), dpi=180, bbox_inches="tight")
    plt.close(fig)


def pressure():
    fig, axes = panel(
        "Bearing pressure   /   Plate coordinates in millimetres",
        2,
        4,
        (13, 6),
        sharex=True,
        sharey=True,
    )
    for row, k in enumerate("AB"):
        for ax, stage in zip(axes[row], ["LC0", "LC1", "LC2", "LC3"]):
            d = state(BASE, stage)["contact"][k]
            p = np.array(d["pressure_Pa"]) / 1000
            im = ax.imshow(
                np.ma.masked_equal(p, 0),
                origin="lower",
                extent=(-155, 155, -155, 155),
                cmap="viridis",
                vmin=0,
                vmax=110,
                interpolation="nearest",
            )
            ax.plot(*np.array(d["cop_local_m"]) * 1000, "o", color="white", mec=NAVY, ms=7)
            ax.set(xticks=[-150, 0, 150], yticks=[-150, 0, 150])
            ax.set_title(f"{stage}   {k}    ·    {100 * d['area_m2'] / 0.31**2:.1f}%")
    fig.colorbar(im, ax=axes, label="Pressure (kPa)", shrink=0.8)
    fig.supxlabel(
        "White regions are open   ·   Dot marks the centre of pressure   ·   Percentages show bearing area",
        fontsize=10,
    )
    save(fig, "pressure")


def heatmaps():
    with (OUT / "grid.csv").open() as f:
        grid = list(csv.DictReader(f))
    fig, axes = panel("Guy properties   /   Standing equilibrium", 2, 2, (12, 9))
    for ax, (key, title, cmap, fmt) in zip(
        axes.flat,
        [
            ("peak_MPa", "Peak beam stress (MPa)", "magma_r", ".1f"),
            ("inward_sum_mm", "Combined inward displacement (mm)", "RdBu_r", ".1f"),
            ("increment_sum_mm", "Additional closure from LC2 (mm)", "viridis", ".1f"),
            ("uplift_mm", "Largest corner lift (mm)", "magma_r", ".2f"),
        ],
    ):
        a = np.array([float(d[key]) for d in grid]).reshape(6, 6)
        bound = max(abs(a).flat)
        im = ax.imshow(
            a,
            cmap=cmap,
            origin="lower",
            aspect="auto",
            vmin=-bound if cmap == "RdBu_r" else None,
            vmax=bound,
            interpolation="nearest",
        )
        ax.set_xticks(range(6), EA)
        ax.set_yticks(range(6), PRELOAD)
        ax.set_xlabel("EA per guy (kN)")
        ax.set_ylabel("Nominal preload (N)")
        ax.set_title(title, pad=10)
        for (i, j), v in np.ndenumerate(a):
            rgb = im.cmap(im.norm(v))[:3]
            ink = "white" if np.dot(rgb, [0.21, 0.72, 0.07]) < 0.52 else "#122636"
            ax.text(j, i, format(v, fmt), ha="center", va="center", color=ink, fontsize=10)
        ax.add_patch(Rectangle((1.52, -0.48), 0.96, 0.96, ec="#08bcc6", lw=2, fill=False))
        fig.colorbar(im, ax=ax, shrink=0.78)
    save(fig, "grid")


def load_paths():
    installs = [state(BASE if t == 2000 else f"install{t}", "LC2") for t in range(1500, 5001, 500)]
    mid = load(OUT / "midpoint.json.gz")["states"]
    applied = load(OUT / "prescribed.json.gz")["states"]
    fixed = [s for s in mid.values() if s["line"]]
    forces = [s for s in applied.values() if s["applied"]]
    fig, axes = panel("Load paths   /   Recessed supports", 2, 2, (12, 8), sharex=True)
    fields = [
        (
            "Maximum beam stress (MPa)",
            lambda d: max(t["peak"]["vm_Pa"] for t in d["towers"].values()) / 1e6,
        ),
        (
            "Combined inward displacement (mm)",
            lambda d: sum(t["inward_m"] for t in d["towers"].values()) * 1e3,
        ),
        (
            "Largest corner lift (mm)",
            lambda d: max(t["max_uplift_m"] for t in d["contact"].values()) * 1000,
        ),
        (
            "Largest plate tilt (mrad)",
            lambda d: (
                max(np.linalg.norm(t["rotation_rad"][:2]) for t in d["contact"].values()) * 1000
            ),
        ),
    ]
    for ax, (title, fn) in zip(axes.flat, fields):
        for series, label, color, marker in [
            (installs, "Re-sized unloaded rig", COPPER, "o-"),
            (fixed, "Fixed cuts, midpoint load", TEAL, "s-"),
            (forces, "Prescribed forces only", GRAY, "^--"),
        ]:
            x = [
                d["line"]["axial_N"][0] / 1000
                if d["line"]
                else np.linalg.norm(d["applied"][0][1]) / 1000
                for d in series
            ]
            ax.plot(x, list(map(fn, series)), marker, color=color, label=label, lw=2, ms=4)
        ax.axvline(5, color=NAVY, lw=0.8, ls=":")
        ax.set_title(title)
        ax.grid(color="#dde6ea")
        ax.set_xticks(range(1, 7))
    axes[0, 0].legend(frameon=False, fontsize=9)
    fig.supxlabel("A-end axial tension or prescribed resultant (kN)", fontsize=11)
    save(fig, "loads")


def towers():
    names = ["original", "clamped", "pinned", BASE]
    fig, axes = panel("Tower response   /   Standing with 72 kg", 1, 8, (14, 7), sharey=True)
    for j, (name, title) in enumerate(zip(names, ["Original", "Fixed", "Pinned", "Recessed"])):
        data = load(OUT / (name + ".json.gz"))
        with np.load(OUT / (name + ".npz")) as arrays:
            stress = arrays["LC3_vm_Pa"].max(1) / 1e6
            u = arrays["LC3_u_m"]
        for i, k in enumerate("AB"):
            ax = axes[2 * j + i]
            members = data["members"]
            group = [q for q in stress.argsort() if members[q]["element"].startswith(k + "/")]
            base = data["states"]["LC3"]["towers"][k]["base_m"]
            xy = np.array([m["reference_m"] for m in members]) - base
            axis = np.array(data["axis"][:2])
            axis /= np.linalg.norm(axis)
            for factor in (0, 20):
                current = xy[group] + factor * u[group]
                lines = np.stack([current[:, :, :2] @ axis, current[:, :, 2]], axis=-1)
                if factor:
                    lc = LineCollection(
                        lines,
                        array=stress[group],
                        cmap="inferno_r",
                        norm=Normalize(0, 12),
                        linewidths=[2 if members[q]["kind"] == "chord" else 1 for q in group],
                    )
                else:
                    lc = LineCollection(lines, colors="#ccd9df", lw=0.7)
                ax.add_collection(lc)
            ax.axhline(0.3 if j else 0, lw=1, color=TEAL)
            ax.set(
                ylim=(-0.2, 12.4),
                xlim=(-0.28, 0.92) if i == 0 else (-0.92, 0.28),
                xticks=[],
                xlabel=f"{max(stress[group]):.2f}",
            )
            ax.set_title(f"{title}  {k}", fontsize=10, loc="center")
            ax.spines["left"].set_visible(False)
    axes[0].set_ylabel("Elevation above truss foot (m)")
    fig.colorbar(lc, ax=axes, shrink=0.75, label="Maximum end stress (MPa)")
    fig.supxlabel(
        "Displacements ×20   ·   Expanded horizontal scale along AB   ·   Grey shows initial shape   ·   Peaks in MPa",
        fontsize=10,
    )
    save(fig, "towers")


def restraints():
    names = ["original", "clamped", "pinned", BASE]
    labels = ["Original fixed", "Lowered fixed", "Pinned feet", "Recessed"]
    fig, axes = panel("Support comparison   /   Standing equilibrium", 1, 3, (13, 4.2))
    for ax, (title, fn) in zip(
        axes,
        [
            ("Peak stress (MPa)", lambda t: t["peak"]["vm_Pa"] / 1e6),
            ("Head motion inward (mm)", lambda t: t["inward_m"] * 1000),
            ("Base bending (kN m)", lambda t: np.linalg.norm(t["base_moment_Nm"][:2]) / 1000),
        ],
    ):
        for j, k in enumerate("AB"):
            vals = [fn(state(name)["towers"][k]) for name in names]
            bars = ax.barh(
                np.arange(4) + (0.18 if j else -0.18), vals, 0.32, color=[NAVY, TEAL][j], label=k
            )
            ax.bar_label(bars, fmt="%.2f", padding=3, fontsize=9)
        ax.set_title(title)
        ax.set_yticks(range(4), labels if ax is axes[0] else [])
        ax.invert_yaxis()
        ax.set_xlim(0, ax.get_xlim()[1] * 1.18)
    axes[-1].legend(frameon=False, ncol=2, loc="lower right")
    save(fig, "supports")


def guys():
    data = load(OUT / (BASE + ".json.gz"))
    keys = list(data["guys"])
    fig, ax = panel("Plate-end guy tension   /   Recessed supports", 1, 1, (12, 4.6))
    for j, (case, color) in enumerate(zip(["LC1", "LC2", "LC3"], [GRAY, TEAL, NAVY])):
        v = [data["states"][case]["guys"][k]["tension_N"][0] for k in keys]
        bars = ax.bar(np.arange(12) + (j - 1) * 0.25, v, 0.23, label=case, color=color)
        if j == 2:
            ax.bar_label(bars, fmt="%.0f", padding=3, fontsize=9)
    ax.set_xticks(np.arange(12), [k[4:] for k in keys])
    ax.axhline(600, color=COPPER, ls="--", lw=1, label="Nominal preload")
    ax.set(ylabel="Tension (N)", ylim=(0, 1350))
    ax.legend(ncol=4, frameon=False, loc="upper left")
    save(fig, "guys")


def section():
    fig, ax = panel("Recessed footing   /   Idealised vertical section", 1, 1, (9, 5.3))

    def block(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor=NAVY, lw=1))

    soil = "#e5d7bc"
    block(-375, -114, 750, 109, soil)
    for sign in (-1, 1):
        block(-375 if sign < 0 else 155, -5, 220, 305, soil)
        block(sign * 120 - 24, 0, 48, 380, "#dee8eb")
        for z in np.arange(18.75, 300, 37.5):
            ax.plot(
                sign * np.array([155, 153, 151, 149, 147, 145]),
                z + np.array([0, 5, -5, 5, -5, 0]),
                color=COPPER,
                lw=1,
            )
    block(-155, -5, 310, 5, NAVY)
    for x in np.linspace(-149, 149, 24):
        ax.plot(
            x + np.array([0, 0, 4, -4, 4, -4, 0, 0]),
            [-5, -15, -20, -30, -40, -50, -55, -65],
            color=TEAL,
            lw=1,
        )
    ax.annotate("", (-241, 300), (-241, 0), arrowprops={"arrowstyle": "<->", "color": NAVY})
    ax.text(-254, 150, "300 mm", rotation=90, ha="right", va="center")
    ax.text(-368, 317, "Terrain")
    ax.text(0, 160, "H34V\n240 mm centres", ha="center", va="center")
    ax.annotate("10 mm gap", xy=(150, 280), xytext=(207, 342), arrowprops={"arrowstyle": "->"})
    ax.text(184, 168, "Unilateral\nside springs", color=COPPER, weight="bold")
    ax.text(0, -95, "Normal springs and friction sliders", ha="center", color=TEAL, weight="bold")
    ax.annotate("310 × 5 mm plate", xy=(140, -3), xytext=(190, 40), arrowprops={"arrowstyle": "->"})
    ax.set(xlim=(-378, 378), ylim=(-120, 380), aspect="equal")
    ax.axis("off")
    save(fig, "foundation")


def main():
    FIG.mkdir(exist_ok=True)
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
    for fn in (section, pressure, towers, restraints, guys, heatmaps, load_paths):
        fn()


if __name__ == "__main__":
    main()
