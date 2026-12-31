"""Vector figure book and high-resolution standalone panels."""

import csv

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

from ..dynamics.loads import RUNS as OLD
from .results import read, spectral
from .verify import OUT

FIG = OUT / "figures"
NAVY = "#132f46"
BLUE = "#106b96"
ORANGE = "#c35725"
GREEN = "#008377"
GOLD = "#b58423"
GREY = "#647687"


def sheet(title, rows=2, cols=2):
    fig, ax = plt.subplots(rows, cols, figsize=(12, 3 * rows + 1), layout="constrained")
    fig.suptitle(title, fontsize=17, fontweight="bold", color=NAVY)
    for a in ax.flat:
        a.grid(axis="y", lw=0.6, color="#dce4e9")
        a.set_axisbelow(True)
        a.margins(x=0)
    return fig, ax


def series(a, title, unit, t, pairs, xlabel="Time (s)"):
    for values, label, color in pairs:
        a.plot(t, values, lw=1 if len(t) < 2000 else 0.78, label=label, color=color)
    a.set(title=title, ylabel=unit, xlabel=xlabel)
    if len(pairs) > 3:
        a.legend(frameon=False, fontsize=8, ncol=3, loc="upper left")
        lo, hi = a.get_ylim()
        a.set_ylim(lo, hi + 0.28 * (hi - lo))
    else:
        a.legend(frameon=False, fontsize=9, ncol=2)


def main():
    FIG.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update(
        {
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.titlelocation": "left",
            "axes.titleweight": "bold",
            "axes.titlecolor": NAVY,
            "axes.edgecolor": GREY,
            "text.color": NAVY,
            "font.size": 10,
            "pdf.fonttype": 42,
        }
    )
    with PdfPages(FIG / "study.pdf") as book:

        def save(fig, name):
            book.savefig(fig)
            fig.savefig(FIG / (name + ".png"), dpi=185)
            plt.close(fig)

        for tag, replay, label, old in (
            ("standing", "replay", "Standing release", "standing"),
            ("bounce", "entry_replay", "5 m/s entry", "b150"),
        ):
            _, line, _, x = read(tag)
            _, _, _, r = read(replay)
            t = x["time"]
            fig, ax = sheet(label + "   /   Attachment loads and frequency content")
            for j, s in enumerate("AB"):
                with np.load(OLD / ("D" + s + "_" + old + ".npz")) as z:
                    force = z["force"]
                traces = [
                    (force, "FEM 3.2", GREY),
                    (r["mean"], "Matched replay", ORANGE),
                    (x["mean"], "Coupled", BLUE),
                ]
                for k, (y, key, color) in enumerate(traces):
                    y = y if k == 0 else y[:, j]
                    a = ax[0, j]
                    a.plot(t, np.linalg.norm(y, axis=1) * 0.001, color=color, label=key, lw=0.62)
                    a.set(title="Tower " + s, ylabel="Pull (kN)", xlabel="Time (s)")
                    f, amp = spectral(y[1:], x["dt"][1:])
                    a = ax[1, j]
                    a.loglog(f[1:], amp[1:], lw=0.83, color=color, label=key)
                    a.set(
                        xlim=(0.16, 400),
                        ylim=(0.05, 1500),
                        title="Tower " + s + "   ·   Hann spectrum",
                        xlabel="Frequency (Hz)",
                        ylabel="Vector amplitude (N)",
                    )
                for a in ax[:, j]:
                    a.legend(frameon=False, ncol=3, fontsize=8)
            save(fig, tag + "_forces")
            fig, ax = sheet(label + "   /   Motion and signed stress", 3)

            def history(a, title, unit, coupled, one, t=t):
                series(
                    a, title, unit, t, [(one, "Matched replay", ORANGE), (coupled, "Coupled", BLUE)]
                )

            history(
                ax[0, 0],
                "Walker and ring elevations",
                "Relative to initial exit A (m)",
                x["z"][:, 0],
                r["z"][:, 0],
            )
            ax[0, 0].plot(t, x["z"][:, 1], color=GREEN, label="Coupled ring", lw=0.6)
            ax[0, 0].legend(frameon=False, fontsize=8, ncol=3)
            history(ax[0, 1], "Leash tension", "Force (kN)", x["leash"] / 1000, r["leash"] / 1000)
            for j, s in enumerate("AB"):
                with (
                    np.load(OUT / "runs" / tag / (s + ".npz")) as c,
                    np.load(OUT / "runs" / replay / (s + ".npz")) as o,
                ):
                    history(
                        ax[1, j],
                        s + "   ·   Longitudinal head displacement",
                        "Inward (mm)",
                        c["head"][:, 0],
                        o["head"][:, 0],
                    )
                    history(
                        ax[2, j],
                        s + "   ·   FEM 3.2 standing range fibre",
                        "Signed normal stress (MPa)",
                        c["range"],
                        o["range"],
                    )
            save(fig, tag + "_motion")
            if tag != "standing":
                continue
            reflections(save, line, x, r)
            fig, ax = sheet("Standing release   /   Exchange at the eccentric attachments")
            for j, s in enumerate("AB"):
                a = ax[0, j]
                series(
                    a,
                    s + "   ·   Instantaneous power",
                    "Power (kW)",
                    t,
                    [
                        (x["power"][:, j] / 1000, "Into plate", BLUE),
                        (x["support"][:, j] / 1000, "Into line", ORANGE),
                    ],
                )
                series(
                    ax[1, j],
                    s + "   ·   Cumulative work",
                    "Work (J)",
                    t,
                    [
                        (x[k][:, j], key, c)
                        for k, key, c in (
                            ("received", "Received", BLUE),
                            ("returned", "Returned", GREEN),
                            ("to_plate", "Net", NAVY),
                        )
                    ]
                    + [(r["to_plate"][:, j], "Replay net", ORANGE)],
                )
            save(fig, "exchange")
            fig, ax = sheet("Standing release   /   Stored energy, losses and closure", 3)
            L = x["line_J"]
            S = x["structure_J"].sum(1)

            def energy(a, title, items, unit="Energy change (J)", t=t):
                series(
                    a,
                    title,
                    unit,
                    t,
                    [
                        (v - v[0], k, c)
                        for (k, v), c in zip(items.items(), (BLUE, ORANGE, GREEN, GOLD, NAVY))
                    ],
                )

            energy(
                ax[0, 0],
                "Walker and line",
                {
                    "Walker": L[:, :2].sum(1),
                    "Line + ring K,G": L[:, 2:6].sum(1),
                    "Webbing": L[:, 6],
                    "Rubber": L[:, 7],
                    "Leash + leg": L[:, 10:].sum(1),
                },
            )
            energy(
                ax[0, 1],
                "Structural storage",
                {
                    "Frames": S[:, [0, 2, 3]].sum(1),
                    "Guys": S[:, [1, 4, 5]].sum(1),
                    "Foundations": S[:, 6],
                },
            )
            energy(
                ax[1, 0],
                "Physical losses",
                {"Rayleigh": x["damping"].sum(1), "Sliding": x["friction"].sum(1)},
            )
            energy(
                ax[1, 1],
                "Signed global error",
                {
                    "Combined": x["global_error"],
                    "Line": x["line_error"],
                    "Structure": x["tower_error"].sum(1),
                    "Projection": x["projection"].sum(1),
                },
                "Residual (J)",
            )
            energy(
                ax[2, 0],
                "Interface work cancellation",
                {
                    "A": 1e12 * (x["to_plate"] + x["to_line"])[:, 0],
                    "B": 1e12 * (x["to_plate"] + x["to_line"])[:, 1],
                },
                "Residual (pJ)",
            )
            energy(
                ax[2, 1],
                "Global linear momentum",
                {s: 1e6 * x["momentum_error"][:, i] for i, s in enumerate("ENU")},
                "Residual (µN s)",
            )
            save(fig, "balance")
            fig, ax = sheet("Standing release   /   Deformed geometry and restraint")
            paths = [0, 3, 5, 7, 9]
            for a, stop in zip(ax[0], (0.10, 1.7)):
                for fraction, color in ((0, GREY), (0.5, GREEN), (1, BLUE)):
                    i = abs(t - stop * fraction).argmin()
                    p = (x["position"][i] - line.origin) @ line.basis.T
                    for k in paths + [4, 8]:
                        g = p[line.nodes[k]]
                        a.plot(
                            g[:, 0],
                            g[:, 2],
                            color=color,
                            lw=1.5 if k in paths else 0.6,
                            label=f"{t[i]:.2f} s" if k == 0 else None,
                        )
                a.set(
                    title="Centreline and outer backups",
                    xlabel="Along span (m)",
                    ylabel="Elevation from A (m)",
                )
                a.legend(frameon=False, ncol=3)
            for j, s in enumerate("AB"):
                with (
                    np.load(OUT / "runs" / tag / (s + ".npz")) as c,
                    np.load(OUT / "runs" / replay / (s + ".npz")) as o,
                ):
                    history(
                        ax[1, j],
                        s + "   ·   Corner lift",
                        "Lift (mm)",
                        c["lift"] * 1000,
                        o["lift"] * 1000,
                    )
            save(fig, "geometry")
        convergence(save)
        controls(save)


def reflections(save, line, x, r):
    fig, ax = sheet("First reflections   /   Moving minus fixed exits")
    t = x["time"][:501] * 1000
    delta = (x["position"][: len(t)].astype(float) - r["position"][: len(t)]) @ line.basis.T
    paths = [0, 3, 5, 7, 9]
    ids = np.r_[np.concatenate([line.nodes[k, :-1] for k in paths]), line.nodes[9, -1]]
    for j, key in enumerate(("Along span", "Transverse")):
        a = ax[0, j]
        y = 1000 * delta[:, ids, j]
        cap = np.percentile(abs(y), 98)
        im = a.pcolormesh(
            t,
            np.arange(len(ids)) / line.n,
            y.T,
            vmin=-cap,
            vmax=cap,
            cmap="RdBu_r",
            rasterized=True,
            shading="nearest",
        )
        a.set_yticks(range(6), ["A", "Junction", "Centre in", "Centre out", "Junction", "B"])
        a.set(xlabel="Time after release (ms)", title=key + "   ·   backbone motion")
        fig.colorbar(im, ax=a, label="Difference (mm)", extend="both")
    series(
        ax[1, 0],
        "A   ·   Difference in mean pull",
        "Vector norm (N)",
        t,
        [(np.linalg.norm((x["mean"] - r["mean"])[: len(t), 0], axis=1), "A", BLUE)],
    )
    series(
        ax[1, 1],
        "Ring   ·   Difference in upward speed",
        "Velocity (m/s)",
        t,
        [((x["speed"] - r["speed"])[: len(t), 1], "Ring", GREEN)],
    )
    for a in ax[1]:
        a.set(xlabel="Time after release (ms)")
        a.axvline(96.938, color=GREY, ls="--", lw=1, label="First engagement")
        a.legend(frameon=False, fontsize=8)
    save(fig, "reflections")


def controls(save):
    fig, ax = sheet("Zero Rayleigh damping   /   Detecting false work at guy slackening")
    for name, color, label in (
        ("undamped", ORANGE, "500 µs"),
        ("adaptive", GREEN, "Adaptive"),
        ("undamped250", GOLD, "250 µs"),
        ("undamped100", BLUE, "100 µs"),
    ):
        with np.load(OUT / "runs" / name / "ledger.npz") as x:
            t = x["time"]
            for a, title, unit, y in (
                (ax[0, 0], "Combined energy error", "Residual (J)", x["global_error"]),
                (ax[0, 1], "Exit work projection at A", "Residual (J)", x["projection"][:, 0]),
                (ax[1, 0], "Tower A guy kinetic energy", "Energy (J)", x["structure_J"][:, 0, 1]),
                (
                    ax[1, 1],
                    "Single-step structural error at A",
                    "Absolute change (J)",
                    abs(np.diff(x["tower_error"][:, 0], prepend=0)),
                ),
            ):
                a.plot(t, y, color=color, lw=0.8, label=label)
                a.set(title=title, ylabel=unit, xlabel="Time (s)")
    ax[1, 1].set_yscale("log")
    ax[1, 1].set_ylim(bottom=1e-8)
    for a in ax.flat:
        a.legend(frameon=False, fontsize=8, ncol=1)
    save(fig, "control")
    fig, ax = sheet("Standing release   /   Material branches and guy loading")
    for name, color, label in (
        ("coarse", NAVY, "Elastic"),
        ("rubber", ORANGE, "Rubber"),
        ("web", GREEN, "Webbing"),
        ("both", BLUE, "Both"),
    ):
        with (
            np.load(OUT / "runs" / name / "ledger.npz") as x,
            np.load(OUT / "runs" / name / "A.npz") as a,
        ):
            t = x["time"]
            total = x["rubber"] + x["web"] + (x["damping"] + x["friction"]).sum(1)
            for panel, title, unit, y in (
                (ax[0, 0], "Cumulative physical dissipation", "Loss (J)", total),
                (ax[0, 1], "Net work into both towers", "Work (J)", x["to_plate"].sum(1)),
                (ax[1, 0], "Upper A2 at tower", "Tension (N)", a["guys"][:, 2]),
                (ax[1, 1], "Intermediate A2 at tower", "Tension (N)", a["guys"][:, 7]),
            ):
                panel.plot(t, y, color=color, lw=0.7, label=label)
                panel.set(title=title, ylabel=unit, xlabel="Time (s)")
    for a in ax.flat:
        lo, hi = a.get_ylim()
        a.set_ylim(lo, hi + 0.18 * (hi - lo))
        a.legend(frameon=False, fontsize=8, ncol=4, loc="upper left")
    save(fig, "materials")


def convergence(save):
    def rows(name):
        with (OUT / (name + ".csv")).open() as f:
            return list(csv.DictReader(f))

    fig, ax = sheet("Numerical sensitivity   /   Standing release")
    for m, c in zip((0.01, 1, 100), (GREEN, BLUE, ORANGE)):
        data = [
            r for r in rows("oscillator") if float(r["stiffness"]) == 1 and float(r["mass"]) == m
        ]
        ax[0, 0].loglog(
            [float(r["resolution"]) for r in data],
            [float(r["position"]) for r in data],
            "o-",
            color=c,
            label=f"Mass {m:g}",
        )
    ax[0, 0].set(
        title="Two-mass oscillator",
        xlabel="Steps per fast period",
        ylabel="Max. displacement error",
    )
    ax[0, 0].legend(frameon=False)
    ax[0, 0].set_xticks([50, 100, 200], ["50", "100", "200"])
    ax[0, 0].xaxis.set_minor_locator(plt.NullLocator())
    names = ["coarse", "micro", "half", "group", "window", "standing", "fine"]
    index = np.arange(len(names))
    for k, f, key, title, unit in [
        (1, "balance", "global_error", "Global closure", "Max. error (J)"),
        (2, "response", "vm", "Tower A", "Peak stress (MPa)"),
    ]:
        a = ax.flat[k]
        a.bar(
            index,
            [float(next(r[key] for r in rows(f) if r["case"] == n)) for n in names],
            color=BLUE,
        )
        a.set(title=title, ylabel=unit)
    bottom = np.zeros(len(names))
    for field, c in zip(("line", "structure", "other"), (BLUE, ORANGE, GREEN)):
        values = [
            float(next(r[field] for r in rows("performance") if r["case"] == n)) for n in names
        ]
        ax[1, 1].bar(index, values, bottom=bottom, color=c, label=field)
        bottom += values
    ax[1, 1].set(title="Six simulated seconds", ylabel="Elapsed time (s)")
    ax[1, 1].legend(frameon=False, ncol=3)
    for a in list(ax.flat)[1:]:
        a.margins(x=0.04)
        a.set_xticks(index, names, rotation=25)
    save(fig, "convergence")


if __name__ == "__main__":
    main()
