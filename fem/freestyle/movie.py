"""Orthographic projections of computed frame, guy and line coordinates."""

import sys

import numpy as np
from matplotlib import colormaps
from PIL import Image, ImageDraw

from ..dynamics.figures import geometry, projection
from ..dynamics.movie import text
from .results import OUT, history, norm

INK = "#172d43"
GRAY = "#9bafbf"
GREEN = "#007f78"
RED = "#c95131"
GOLD = "#da9022"
PALETTE = [
    tuple(x)
    for x in colormaps["inferno"](np.linspace(0.1, 0.94, 61), bytes=True)[:, :3]
]


def path(draw, xy, color, width=1):
    draw.line(list(map(tuple, xy)), fill=color, width=width)


def tubes(t, q):
    m = t.unpack(t.evaluate(q.astype(float), t.force, t.history)[2])[0]
    A, I, J, r = t.props
    return (
        np.hypot(
            abs(m[:, 0, None]) / A[:, None] + m[:, [4, 8]] * (r / I)[:, None],
            np.sqrt(3) * m[:, [3, 7]] * (r / J)[:, None],
        ).max(1)
        / 1e6
    )


def overview(im, data, k):
    towers, m, d, _ = data
    canvas = ImageDraw.Draw(im)
    # Oblique camera rotates through an 18 degree arc, equal physical scales.
    angle = 0.25 + 0.16 * np.sin(d["frames"][k] * 1.3)
    x, y, z = m.basis
    matrix = np.stack(
        (
            x * np.cos(angle) + y * np.sin(angle),
            0.984 * z + 0.178 * (y * np.cos(angle) - x * np.sin(angle)),
        ),
        axis=1,
    )

    def project(p):
        return ((p - m.origin) @ matrix - [25, -6]) * [11.6, -11.6] + [539, 191]

    for i in np.arange(-15, 71, 5):
        path(
            canvas,
            project(m.origin + i * x + np.outer([-15, 15], y) - 12 * z),
            "#dbe6ed",
        )
    for i in np.arange(-15, 16, 5):
        path(
            canvas,
            project(m.origin + i * y + np.outer([-15, 70], x) - 12 * z),
            "#dbe6ed",
        )
    for j, t in enumerate(towers):
        beams, guys = geometry(t, d["q"][k, j])
        for a, p in enumerate(project(guys + t.base)):
            path(canvas, p, GREEN if a >= 6 else "#6d8398", 1)
        for p in project(beams + t.base):
            path(canvas, p, INK)
        u, v = project(t.X[0] + t.u[0] + d["head"][5 * k, j, :3])
        text(canvas, u - 8, v - 25, t.side, 15, INK, True)
    points = project(m.origin + d["x"][k] @ m.basis)
    for a in [4, 8, 0, 9, 3, 7, 5]:
        path(
            canvas,
            points[m.nodes[a]],
            GOLD if a in (4, 8) else RED if a in (0, 9) else GREEN,
            2,
        )
    path(canvas, points[[m.ring, -1]], RED, 2)
    u, v = points[-1]
    canvas.ellipse((u - 5, v - 5, u + 5, v + 5), fill=RED)
    for j, (key, c) in enumerate(
        [("Main + centre", GREEN), ("Backup", GOLD), ("Rubber / COM", RED)]
    ):
        text(canvas, 30 + j * 154, 330, key, 15, c, True)


def tower(im, t, q, x, top, height, mag):
    panel = im.crop((x - 89, top, x + 89, top + height))
    d = ImageDraw.Draw(panel)
    peak = tubes(t, q)
    ref = geometry(t, t.q0)[0]
    now = ref + mag * (geometry(t, q)[0] - ref)
    for field, c in [(ref, GRAY), (now, None)]:
        xy = (field @ projection(t)) * [(height - 14) / 12, -(height - 14) / 12] + [
            89,
            height - 7,
        ]
        for i, p in enumerate(xy):
            path(d, p, c or PALETTE[min(60, round(peak[i] * 2))], 1 if c else 3)
    im.paste(panel, (x - 89, top))
    return peak.max()


def spark(d, x, y, w, h, series, idx, lo, hi, title):
    text(d, x, y, title, 15, INK, True)
    d.rectangle((x, y + 25, x + w, y + 25 + h), fill="#eaf0f5")
    for a, c in series:
        xx = np.linspace(x, x + w, len(a))
        yy = y + 25 + h * (hi - a) / (hi - lo)
        path(d, np.c_[xx, yy], c, 2)
    d.line((xx[idx], y + 25, xx[idx], y + 25 + h), fill=INK, width=2)
    for num, v in [(hi, y + 21), (lo, y + 15 + h)]:
        text(d, x + w + 5, v, str(num), 12)


def record(label="stand", slow=False):
    a, c = [history(method + label) for method in ("AB", "C")]
    ts, _, d, _ = c
    ref = a[2]
    slip = {"stand": 0, "ascent": 9.8, "seat": 10.82}[label]
    start = round(slip * 100)
    frames = []
    for k in range(start, start + (90 if slow else 500), 1 if slow else 5):
        t = d["frames"][k]
        i = k * 5
        im = Image.new("RGB", (1080, 680), "#f9fbfd")
        draw = ImageDraw.Draw(im)
        draw.rectangle((0, 0, 1080, 58), fill=INK)
        title = {
            "stand": "Standing release",
            "ascent": "Ascent release",
            "seat": "Upper turn and remount",
        }[label]
        text(draw, 24, 13, title, 23, "white", True)
        text(
            draw,
            685,
            18,
            f"{'0.2× speed' if slow else 'Real time'}    /    {t:05.2f} s    /    FEM 3.4",
            17,
            "white",
        )
        if not slow:
            overview(im, c, k)
            for j, tt in enumerate(ts):
                x = 115 + 220 * j
                vm = tower(im, tt, d["q"][k, j], x, 372, 265, 90)
                text(draw, x - 85, 640, f"{tt.side}    {vm:4.1f} MPa", 16, INK, True)
            text(
                draw,
                494,
                330,
                "Coupled   /   real scale above   /   motion ×90 below",
                15,
            )
            end = slice(start * 5, start * 5 + 2500)
            for n, (title, key, lo, hi) in enumerate(
                [
                    ("A traction   /   kN", "load", 0, 4),
                    ("A peak von Mises   /   MPa", "stress", 10, 30),
                ]
            ):

                def values(data, key=key, end=end):
                    v = data[key][end, 0]
                    return norm(v) / 1000 if key == "load" else v

                spark(
                    draw,
                    490,
                    373 + n * 126,
                    525,
                    77,
                    [(values(ref), GOLD), (values(d), GREEN)],
                    i - start * 5,
                    lo,
                    hi,
                    title,
                )
            text(draw, 490, 627, "Fixed line / one-way", 15, GOLD, True)
            text(draw, 702, 627, "Coupled", 15, GREEN, True)
            text(draw, 875, 627, "Window   5 s", 15)
        else:
            for j, (name, model) in enumerate(
                [("A   Fixed exits", a), ("B   One-way", a), ("C   Coupled", c)]
            ):
                x = j * 360
                tt, m, b, _ = model
                text(draw, x + 26, 77, name, 19, INK, True)
                text(
                    draw,
                    x + 26,
                    108,
                    f"A pull   {norm(b['load'][i, 0]):.0f} N",
                    15,
                    GREEN,
                )
                if j == 0:
                    # Identical A and B line, view the centre six metres.
                    canvas = im.crop((15, 144, 344, 555))
                    panel = ImageDraw.Draw(canvas)
                    points = (b["x"][k][:, [0, 2]] - [25.3, -4]) * [51, -51] + [
                        164,
                        182,
                    ]
                    for node in (3, 4, 7, 8, 5):
                        path(
                            panel,
                            points[m.nodes[node]],
                            GOLD if node in (4, 8) else GREEN,
                            3,
                        )
                    u, v = points[-1]
                    path(panel, points[[m.ring, -1]], RED, 3)
                    panel.ellipse((u - 8, v - 8, u + 8, v + 8), fill=RED)
                    im.paste(canvas, (15, 144))
                    text(draw, 24, 557, f"Leash   {b['leash'][i]:.0f} N", 16)
                else:
                    for side, tow in enumerate(tt):
                        pos = x + 90 + side * 178
                        vm = tower(im, tow, b["q"][k, side], pos, 140, 408, 90)
                        text(
                            draw,
                            pos - 68,
                            557,
                            f"{tow.side}   {vm:4.1f} MPa",
                            16,
                            INK,
                            True,
                        )
            for x in (357, 717):
                draw.line((x, 73, x, 589), fill="#bbcddd")
            text(
                draw,
                24,
                602,
                "Centre elevation at left   /   tower motion ×90 from grey preload   /   von Mises in MPa",
                16,
            )
        for n, color in enumerate(PALETTE):
            x = 490 + n * 8
            draw.rectangle((x, 655, x + 8, 666), fill=color)
        text(draw, 471, 650, "0", 13)
        text(draw, 986, 650, "30 MPa", 13)
        frames.append(im.quantize(128, dither=Image.Dither.NONE))
    suffix = "_slow" if slow else ""
    frames[0].save(
        OUT / (label + suffix + ".gif"),
        save_all=True,
        append_images=frames[1:],
        duration=50,
        loop=0,
    )


if __name__ == "__main__":
    for label in sys.argv[1:] or ("stand", "ascent", "seat"):
        record(label)
    record("stand", True)
