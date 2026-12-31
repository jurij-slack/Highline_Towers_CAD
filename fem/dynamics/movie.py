"""Orthographic structural playback. Straight segments between computed nodes."""

import argparse
import subprocess
from functools import lru_cache

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from .figures import FIG, INK, geometry, projection
from .loads import RUNS
from .results import mapped
from .transient import models

W, H = 1280, 800
ORANGE = "#c55330"
BLUE = "#2879ae"


@lru_cache(None)
def font(size, bold):
    return ImageFont.truetype("DejaVuSans" + ("-Bold" if bold else "") + ".ttf", size)


def text(canvas, x, y, s, size=18, c=INK, bold=False):
    canvas.text((x, y), s, font=font(size, bold), fill=c)


def record(ffmpeg, name, frames):
    args = [
        ffmpeg,
        "-loglevel",
        "error",
        "-y",
        "-f",
        "rawvideo",
        "-pix_fmt",
        "rgb24",
        "-s",
        f"{W}x{H}",
        "-r",
        "30",
        "-i",
        "-",
        "-c:v",
        "libx264",
        "-threads",
        "3",
        "-pix_fmt",
        "yuv420p",
        "-crf",
        "17",
        "-movflags",
        "+faststart",
        str(FIG / (name + ".mp4")),
    ]
    with subprocess.Popen(args, stdin=subprocess.PIPE) as pipe:
        for i, frame in enumerate(frames):
            if i == 132:
                frame.save(FIG / (name + "_frame.png"))
            pipe.stdin.write(frame.tobytes())
        pipe.stdin.close()
        if pipe.wait():
            raise ArithmeticError("Encoder failed")


def view(canvas, t, x, origin, scale, color, guys=True, static=False):
    b, g = x

    def project(p):
        return p @ projection(t) * [scale, -scale] + origin

    if guys:
        for i, path in enumerate(project(g)):
            canvas.line(list(map(tuple, path)), fill="#8da7b7" if i < 6 else "#60a79d", width=2)
    for a, end in project(b):
        canvas.line([tuple(a), tuple(end)], fill=color, width=1 if static else 2)


def setup(t, title, description, labels):
    im = Image.new("RGB", (W, H), "#f9fafb")
    d = ImageDraw.Draw(im)
    d.rectangle((0, 0, W, 90), fill=INK)
    text(d, 30, 12, title, 27, "white", True)
    text(d, 31, 53, description, 17, "#c9e6ef")
    for x, label in zip((22, 470, 820), labels):
        text(d, x, 110, label, 18, INK, True)
    for z in range(0, 13, 2):
        y = 740 - z * 48
        d.line((27, y, 780, y), fill="#dbe4e9")
        text(d, 5, y - 10, str(z), 14)
    text(d, 30, 760, "m above base     /     Tube and webbing widths schematic", 15)
    return im


def frame(im, t, ref, now, magnification):
    d = ImageDraw.Draw(im)
    # Clip guy paths to the left viewport.
    left = im.crop((25, 140, 455, 753))
    view(ImageDraw.Draw(left), t, now, (205, 600), 48, INK)
    im.paste(left, (25, 140))
    view(d, t, ref, (610, 740), 48, "#acbeca", False, True)
    scaled = tuple(a + magnification * (b - a) for a, b in zip(ref, now))
    view(d, t, scaled, (610, 740), 48, ORANGE, False)
    return d


def transient(t, key):
    file = RUNS / (key + ".npz")
    q = mapped(file, "state")[:, 0]
    with np.load(RUNS / (key + "_summary.npz")) as a:
        x = a["head"][:, 0]
        stress = a["brace"]
        area = a["area"]
    base = setup(
        t,
        key[0]
        + "   /   Tower A    •    "
        + ("Standing" if "standing" in key else "7.18 m/s entry"),
        "Nonlinear one-way replay     /     ¼ speed     /     Upper guys in blue-grey, intermediate in teal",
        ("Physical geometry  ×1", "Motion from rest  ×18", "Head and lower X34V panel"),
    )
    ref = geometry(t, q[0])
    d = ImageDraw.Draw(base)
    charts = [
        (x, 0, 120, 240, "Inward (mm)"),
        (stress, -65, 30, 440, "Chord 3 (MPa)"),
        (100 * area, 0, 100, 640, "Contact (%)"),
    ]
    for data, lo, hi, y, label in charts:
        d.rectangle((820, y, 1240, y + 100), fill="#eaf0f3")
        points = np.column_stack(
            (np.linspace(820, 1240, len(q)), y + 100 * (hi - data) / (hi - lo))
        )
        d.line(list(map(tuple, points)), fill=BLUE, width=1)
    for k in np.rint(np.linspace(0, len(q) - 1, 721)).astype(int):
        im = base.copy()
        d = frame(im, t, ref, geometry(t, q[k]), 18)
        text(d, 820, 151, f"{k / 2000:5.3f} s", 26, ORANGE, True)
        for data, lo, hi, y, label in charts:
            text(d, 820, y - 34, label)
            text(d, 1110, y - 34, f"{data[k]:+.2f}", 20, ORANGE, True)
            a = 820 + 420 * k / (len(q) - 1)
            d.line((a, y, a, y + 100), fill=ORANGE, width=2)
        yield im


def modal(t):
    with np.load(RUNS / "DA3.npz") as a:
        w, P, B, q0 = a["w"], a["P"], a["B"], a["q0"]
        ids = [
            0,
            np.argmax(abs(B[1]) / w),
            np.argmax(abs(B[0]) / w),
            np.argmax(a["twist"] / w),
            np.argmax(abs(B[2]) / w),
            np.flatnonzero(a["label"] == "local")[0],
        ]
    ref = geometry(t, q0)
    for k, title in zip(
        ids, ["Guy", "Transverse sway", "Longitudinal sway", "Twist", "Vertical", "Local truss"]
    ):
        dx = tuple((b - a) / 1e-6 for a, b in zip(ref, geometry(t, q0 + 1e-6 * P[:, k])))
        mag = max(np.linalg.norm(d, axis=-1).max() for d in dx)
        mult = 0.75 * mag / np.linalg.norm(dx[0], axis=-1).max() / 0.01
        base = setup(
            t,
            "D   /   Tower A    •    " + title + f"     {w[k] / 2 / np.pi:.3f} Hz",
            "Standing tangent     /     Two seconds per cycle     /     Arbitrary reference amplitude",
            ("10 mm peak at any node  ×1", f"Frame motion  ×{mult:.0f}", "Full guy fan  ×1"),
        )
        for j in range(120):
            z = np.sin(np.pi * j / 30)
            now = tuple(a + 0.01 * z * b / mag for a, b in zip(ref, dx))
            im = base.copy()
            d = frame(im, t, ref, now, mult)
            view(d, t, now, (1035, 520), 12, INK)
            text(
                d,
                820,
                610,
                f"Mode {k + 1}     /     Period {2 * np.pi / w[k]:.4f} s",
                20,
                INK,
                True,
            )
            text(d, 820, 655, "Grey shows equilibrium. Orange shows", 17)
            text(d, 820, 683, "the magnified modal displacement.", 17)
            yield im


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ffmpeg", default="ffmpeg")
    ffmpeg = p.parse_args().ffmpeg
    FIG.mkdir(exist_ok=True)
    for c in "DB":
        towers = models(c)
        if c == "D":
            record(ffmpeg, "modes", modal(towers[3, "A"]))
        for name in ("standing", "b300"):
            key = c + "A_" + name
            record(ffmpeg, key, transient(towers[3 if name == "standing" else 2, "A"], key))
