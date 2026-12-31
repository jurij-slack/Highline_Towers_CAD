"""Reproducible figure book, CAD centreline snapshots and motion geometry."""

import csv
import json

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection

from ..beam import rotate
from .loads import NAMES, OUT, RUNS
from .results import mapped
from .transient import models

FIG = OUT / "figures"
COL = {"B": "#2377ac", "D": "#d4532c"}
INK = "#14344a"
LABEL = ["Standing", "5.00 m/s", "7.18 m/s"]
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#9eb1bf",
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "legend.frameon": False,
        "axes.grid": True,
        "grid.color": "#dce4eb",
        "grid.linewidth": 0.55,
        "axes.axisbelow": True,
        "lines.linewidth": 1.0,
        "font.size": 9,
        "pdf.fonttype": 42,
    }
)


def finish(pdf, fig, name, title):
    fig.suptitle(title, fontsize=15, fontweight="bold", color=INK)
    fig.savefig(FIG / (name + ".png"), dpi=180)
    pdf.savefig(fig)
    plt.close(fig)


def geometry(t, q):
    """Beam end and guy coordinates relative to the original base, metres."""
    u = q[: 6 * t.nn].reshape(-1, 6)
    R = rotate(u[:, 3:]) @ t.R
    master = t.X - t.base + t.u + u[:, :3]
    beams = master[t.pair] + np.einsum("neij,nej->nei", R[t.pair], t.offset)
    guys = t.xyz - t.base
    g = t.inputs[4]
    i = g[:, 0].astype(int)
    guys[:, 0] = master[i] + np.einsum("nij,nj->ni", R[i], g[:, 1:4])
    guys[:, 1:-1] += q[6 * t.nn :].reshape(t.ng, -1, 3)
    return beams, guys


def projection(t):
    x = 0.86 * t.axes[0] + 0.51 * t.axes[1]
    return np.stack((x / np.linalg.norm(x), t.axes[2]), axis=1)


def snapshot(t, key):
    file = RUNS / (key + ".npz")
    summary = np.load(RUNS / (key + "_summary.npz"))
    k = int(summary["peak_frame"])
    q = mapped(file, "state")[k, 0]
    m = t.unpack(mapped(file, "output")[k])[0]
    area, I, J, r = t.props
    vm = (
        np.hypot(
            abs(m[:, 0, None]) / area[:, None] + m[:, [4, 8]] * (r / I)[:, None],
            np.sqrt(3) * m[:, [3, 7]] * (r / J)[:, None],
        ).max(1)
        / 1e6
    )
    current, g = geometry(t, q)
    info = {
        "key": key,
        "time_s": k / 2000,
        "element": t.elements,
        "radius_mm": (r * 1000).tolist(),
        "mm": (current * 1000).tolist(),
        "guys_mm": (g * 1000).tolist(),
        "vm_MPa": vm.tolist(),
        "amp_MPa": summary["amp"].max((1, 2)).tolist(),
    }
    (RUNS / (key + ".json")).write_text(json.dumps(info))


def frequency(pdf):
    fig, ax = plt.subplots(3, 2, figsize=(11, 8), layout="constrained")
    for j, d in enumerate("LTU"):
        for c in "BD":
            with np.load(RUNS / f"{c}A3.npz") as a:
                f, w, H = a["f"], a["w"], a["H"]
                vals = abs(a["B"][j] / w) ** 2
                use = w / 2 / np.pi < 85
                ax[j, 0].scatter(
                    w[use] / (2 * np.pi), vals[use] * 1e6, s=12, alpha=0.72, color=COL[c], label=c
                )
                ax[j, 1].semilogy(f, abs(H[:, j, j]) * 1e6, color=COL[c], label=c)
        for k, title in enumerate(["Modal flexibility (µm/N)", "Head response (µm/N)"]):
            ax[j, k].set(xlim=(0, 85), xlabel="Frequency (Hz)")
            ax[j, k].set_title(["Longitudinal", "Transverse", "Vertical"][j] + "  ·  " + title)
            ax[j, k].legend(loc="upper right", ncol=2)
    finish(pdf, fig, "frequency", "Tower A    /    Standing tangent and 1% modal response")
    fig, ax = plt.subplots(2, 2, figsize=(11, 6), layout="constrained")
    for c in "BD":
        with np.load(RUNS / f"{c}A3.npz") as a:
            for panel, k in zip(ax.flat, ["c3_1", "Guy_A2", "FU", "baseT"]):
                h = abs(a["H"][:, 0, list(a["names"]).index(k)])
                panel.semilogy(a["f"], h, color=COL[c], label=c)
    for panel, title in zip(
        ax.flat,
        [
            "First brace (MPa/N)",
            "Upper A2 (N/N)",
            "Base vertical reaction (N/N)",
            "Base pitch (rad/N)",
        ],
    ):
        panel.set(xscale="log", xlim=(1, 600), xlabel="Frequency (Hz)")
        panel.set_title(title)
        panel.legend()
    finish(pdf, fig, "transfer", "Tower A    /    Longitudinal unit load at the plate exit")
    fig, ax = plt.subplots(3, 2, figsize=(11, 7), layout="constrained")
    for i, name in enumerate(NAMES[:3]):
        with np.load(RUNS / (name + "_spectrum.npz")) as a:
            for j in range(2):
                panel = ax[i, j]
                mag = np.linalg.norm(a["N"][:, j], axis=1)
                panel.loglog(a["f"], mag, color=INK, lw=0.6)
                for c in "BD":
                    with np.load(RUNS / f"{c}{'AB'[j]}{3 if i == 0 else 2}.npz") as r:
                        w, B = r["w"], r["B"]
                        for k in range(3):
                            panel.axvline(
                                w[np.argmax(abs(B[k]) / w)] / 2 / np.pi,
                                color=COL[c],
                                ls="--",
                                label=c if not k else None,
                            )
                panel.set(
                    xlim=(0.16, 1000),
                    ylim=(0.02, 2000),
                    ylabel="Vector amplitude (N)",
                    xlabel="Frequency (Hz)",
                )
                panel.set_title(f"{LABEL[i]}   ·   Tower {'AB'[j]}")
                panel.legend(ncol=2)
    finish(
        pdf,
        fig,
        "spectra",
        "Simultaneous pulls    /    Dashed lines mark dominant L, T and U modes",
    )


def fields(pdf, t):
    with np.load(RUNS / "DA3.npz") as a:
        fig, ax = plt.subplots(1, 5, figsize=(10, 7), layout="constrained")
        B, w, P = a["B"], a["w"], a["P"]
        ids = [
            np.argmax(abs(B[1]) / w),
            np.argmax(abs(B[0]) / w),
            np.argmax(a["twist"] / w),
            np.argmax(abs(B[2]) / w),
            np.flatnonzero(a["label"] == "local")[0],
        ]
        for panel, k, title in zip(
            ax, ids, ["Transverse", "Longitudinal", "Twist", "Vertical", "Local"]
        ):
            x = geometry(t, a["q0"])[0] @ projection(t)
            dx = (geometry(t, a["q0"] + 1e-5 * P[:, k])[0] @ projection(t) - x) / 1e-5
            scale = 0.42 / np.linalg.norm(dx, axis=2).max()
            panel.add_collection(LineCollection(x, colors="#bcc9d0", lw=0.8))
            panel.add_collection(LineCollection(x + dx * scale, colors=COL["D"], lw=0.85))
            panel.set(xlim=(-0.75, 0.75), ylim=(-0.5, 12.6), xticks=[], ylabel="Elevation (m)")
            panel.set_title(f"{title}\n{w[k] / 2 / np.pi:.2f} Hz", fontsize=10)
        finish(
            pdf, fig, "shapes", "D   /   Tower A   /   Each mode scaled to 420 mm projected peak"
        )
    fig, ax = plt.subplots(1, 4, figsize=(10, 8), layout="constrained")
    for j, name in enumerate(("standing", "b300")):
        a = np.load(RUNS / f"DA_{name}_summary.npz")
        for i, k in enumerate(("vm", "amp")):
            panel = ax[2 * j + i]
            x = (t.X0 - t.base) @ projection(t)
            val = a[k].reshape(t.nb, -1).max(1)
            order = val.argsort()
            lines = LineCollection(
                x[order], array=val[order], cmap="inferno_r", clim=(0, 60), linewidth=2.2
            )
            panel.add_collection(lines)
            panel.set(xlim=(-0.25, 0.25), ylim=(0, 12.1), xticks=[], ylabel="Elevation (m)")
            panel.set_title(
                ("Standing" if j == 0 else "7.18 m/s")
                + "\n"
                + ("Peak VM" if i == 0 else "Amplitude")
            )
        snapshot(t if j == 0 else models("D")[2, "A"], "DA_" + name)
    fig.colorbar(lines, ax=ax, label="Member envelope (MPa)", shrink=0.8)
    finish(
        pdf, fig, "fields", "Tower A   /   D   /   Stress distribution, horizontal scale expanded"
    )


def histories(pdf, t):
    fig, ax = plt.subplots(3, 3, figsize=(12, 8), layout="constrained")
    for i, name in enumerate(NAMES[:3]):
        for c in "BD":
            a = np.load(RUNS / f"{c}A_{name}_summary.npz")
            u = a["head"]
            time = np.arange(len(u)) / 2000
            ax[i, 0].plot(time, u[:, 0], lw=0.8, color=COL[c], label=c)
            ax[i, 1].plot(time, a["brace"], lw=0.65, color=COL[c])
            ax[i, 2].plot(*u[:, :2].T, lw=0.5, color=COL[c], alpha=0.85)
        ax[i, 0].set_ylabel(LABEL[i] + "   /   mm")
        ax[i, 0].legend(ncol=2)
        for j, title in enumerate(["Inward travel", "Chord 3 at 7.1 m (MPa)", "Plan trace (mm)"]):
            ax[i, j].set_title(title)
            ax[i, j].set_xlabel("Time (s)" if j < 2 else "Inward (mm)")
        ax[i, 2].set_ylabel("Transverse (mm)")
    finish(
        pdf,
        fig,
        "histories",
        "Tower A    /    Absolute travel and signed stress at the original generator",
    )
    fig, ax = plt.subplots(3, 2, figsize=(11, 8), layout="constrained")
    for j, name in enumerate(("standing", "b300")):
        key = "DA_" + name
        a = np.load(RUNS / (key + "_summary.npz"))
        for k, label in enumerate(("Guy_A2", "Mid_A2", "Guy_A4.1", "Mid_A4.1")):
            ax[0, j].plot(time, a["guys"][:, t.names.index(label)], lw=0.75, label=label)
        ax[0, j].legend(ncol=2, fontsize=8)
        ax[0, j].set_title(("Standing" if not j else "7.18 m/s") + "   /   Tension at tower (N)")
        ax[1, j].plot(time, 100 * a["area"], color=COL["B"], label="Contact (%)")
        ax[1, j].plot(time, a["pressure"], color=COL["D"], label="Peak (kPa)")
        ax[1, j].legend()
        ax[1, j].set_title("Plate underside")
        panel = ax[2, j]
        y = mapped(RUNS / (key + ".npz"), "output")
        p = t.unpack(y)[2]
        frames = [0, a["pressure"].argmax(), a["area"].argmin()]
        panel.axis("off")
        for i, k in enumerate(frames):
            inset = panel.inset_axes([0.32 * i, 0.06, 0.27, 0.87])
            inset.grid(False)
            im = inset.imshow(
                p[k].reshape(24, 24) / 1000, origin="lower", vmin=0, vmax=320, cmap="magma"
            )
            inset.set(xticks=[], yticks=[])
            inset.set_title(f"{k / 2000:.4f} s", fontsize=9)
        fig.colorbar(im, ax=panel, shrink=0.75, label="kPa")
        for panel in ax[:2, j]:
            panel.set_xlabel("Time (s)")
    finish(pdf, fig, "contact", "D   /   Tower A   /   Initial, highest pressure and least contact")
    fig, ax = plt.subplots(2, 2, figsize=(11, 6), layout="constrained")
    for j, name in enumerate(("standing", "b300")):
        E = mapped(RUNS / f"DA_{name}.npz", "energy")
        for k, label in enumerate(
            ("Kinetic", "Elastic Δ", "Gravity Δ", "Damping", "Friction", "Work")
        ):
            ax[0, j].plot(time, E[:, k] - E[0, k], label=label)
        ax[0, j].legend(ncol=3, fontsize=8)
        ax[0, j].set_title(["Standing", "7.18 m/s"][j])
        ax[1, j].plot(time, E[:, 6], color=COL["D"])
        ax[0, j].set_ylabel("Energy (J)")
        ax[1, j].set_ylabel("Residual (J)")
        ax[1, j].set_xlabel("Time (s)")
    finish(pdf, fig, "balance", "D   /   Tower A   /   Structural energy and accumulated work")
    rows = list(csv.DictReader((OUT / "amplification.csv").open()))
    fig, ax = plt.subplots(2, 2, figsize=(11, 6), layout="constrained")
    for panel, k, title in zip(
        ax.flat,
        ["L", "c3", "guy", "base"],
        ["Inward travel", "Brace stress", "Second upper guy", "Vertical reaction"],
    ):
        for j, c in enumerate("BD"):
            values = [
                float(r[k + "_nonlinear"])
                for r in rows
                if r["config"] == c and r["case"] in NAMES[:3]
            ]
            panel.bar(np.arange(6) + (j - 0.5) * 0.37, values, 0.36, color=COL[c], label=c)
        panel.set_xticks(np.arange(6), [f"{i}\n{x}" for i in LABEL for x in "AB"])
        panel.set_title(title)
        panel.axhline(1, color=INK, ls="--")
        panel.legend(ncol=2)
    finish(
        pdf,
        fig,
        "amplification",
        "Peak increments    /    Nonlinear transient divided by tangent static",
    )


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    t = models("D")[3, "A"]
    with PdfPages(FIG / "study.pdf") as pdf:
        frequency(pdf)
        fields(pdf, t)
        histories(pdf, t)
