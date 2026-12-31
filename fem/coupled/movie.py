"""Orthographic standing release and magnified frame displacements."""

import argparse
import subprocess
from functools import lru_cache

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from ..dynamics.figures import geometry
from .results import read
from .verify import OUT

FIG = OUT / "figures"
INK = "#142e43"
BLUE = "#146694"
GREEN = "#008275"
RED = "#cf5323"
W, H = 1600, 1000


@lru_cache(None)
def font(size, bold):
    return ImageFont.truetype("DejaVuSans" + ("-Bold" if bold else "") + ".ttf", size)


def text(d, x, y, s, size=18, color=INK, bold=False):
    d.text((x, y), s, font=font(size, bold), fill=color)


def path(d, points, color, width=2):
    d.line(list(map(tuple, points)), fill=color, width=width, joint="curve")


def frames():
    towers, l, _, x = read("standing")
    basis = l.basis[[0, 2]].T
    refs = [geometry(t, q) for t, q in zip(towers, x["q"][0])]
    ext = np.vstack(
        [
            (a.reshape(-1, 3) + t.base - l.origin) @ basis
            for t, pair in zip(towers, refs)
            for a in pair
        ]
    )
    lo, hi = ext.min(0), ext.max(0)
    hi[1] += 2
    scale = min(1500 / (hi - lo)[0], 350 / (hi - lo)[1])

    def screen(points):
        return ((points - l.origin) @ basis - (hi + lo) / 2) * [scale, -scale] + [800, 294]

    background = Image.new("RGB", (W, H), "#f7fafb")
    d = ImageDraw.Draw(background)
    d.rectangle((0, 0, W, 80), fill=INK)
    text(d, 36, 13, "Standing leashfall   /   configuration D", 29, "white", True)
    text(
        d,
        38,
        51,
        "FEM 3.3a     •     Coupled transient     /     ¼ speed     /     Orthographic elevation",
        17,
        "#cfe1ec",
    )
    text(d, 35, 94, "Physical geometry   ×1", 19, INK, True)
    text(d, 1100, 95, "Widths and walker marker enlarged for visibility", 17)
    path(d, [(48, 457), (48 + 5 * scale, 457)], INK, 4)
    text(d, 48, 430, "5 m", 16)
    d.rectangle((0, 493, W, H), fill="white")
    for j in range(2):
        text(d, 50 + j * 1130, 512, f"Tower {'AB'[j]}    /    motion ×20", 21, INK, True)
        text(d, 50 + j * 1130, 545, "Grey shows release position", 16)
    text(d, 452, 530, "Net work into the towers", 22, INK, True)
    for j, c in enumerate((BLUE, RED)):
        text(d, 455 + 315 * j, 574, f"Tower {'AB'[j]}", 19, c, True)
    t = x["time"]
    work = x["to_plate"]
    low = np.floor(work.min() / 25) * 25
    high = np.ceil(work.max() / 25) * 25

    def ordinate(a):
        return 913 - 260 * (a - low) / (high - low)

    for v in np.arange(low, high + 1, 50):
        y = ordinate(v)
        path(d, [(490, y), (1090, y)], "#acbdc8" if v == 0 else "#e1e9ee")
        text(d, 409, y - 11, f"{v:4.0f} J", 15)
    for i in range(7):
        text(d, 480 + i * 100, 928, f"{i} s", 16)
    text(d, 456, 965, "A falling curve indicates energy returned to the line.", 16)
    for k in range(721):
        i = abs(t - k / 120).argmin()
        im = background.copy()
        d = ImageDraw.Draw(im)
        text(d, 1370, 21, f"{t[i]:5.3f} s", 30, "white", True)
        for j, tower in enumerate(towers):
            beams, guys = geometry(tower, x["q"][i, j])
            for n, g in enumerate(screen(guys + tower.base)):
                path(d, g, "#819aac" if n < 6 else GREEN, 2)
            for beam in screen(beams + tower.base):
                path(d, beam, INK, 1)
            center = 220 + j * 1130
            axis = 0.88 * tower.axis + 0.475 * tower.axes[1]
            proj = np.stack((axis, [0, 0, 1.0]), axis=1)
            ref = refs[j][0]
            for a, c in ((ref, "#c1cdd4"), (ref + 20 * (beams - ref), INK)):
                for beam in a @ proj * [33, -33] + [center, 976]:
                    path(d, beam, c, 2)
            color = (BLUE, RED)[j]
            text(d, 455 + 315 * j, 600, f"{work[i, j]:+.1f} J", 26, color, True)
            path(d, np.column_stack([490 + 100 * t[: i + 1], ordinate(work[: i + 1, j])]), color, 2)
        xy = screen(x["position"][i])
        for j, c in (
            (4, "#73a8cb"),
            (8, "#73a8cb"),
            (3, BLUE),
            (7, BLUE),
            (5, GREEN),
            (0, RED),
            (9, RED),
        ):
            path(d, xy[l.nodes[j]], c, 4 if c == RED else 3)
        r = xy[l.ring]
        a, b = xy[-1]
        harness = [a, b + 0.05 * scale]
        path(d, [r, harness], RED if x["leash"][i] > 0 else "#998470", 2)
        d.ellipse((r[0] - 4, r[1] - 4, r[0] + 4, r[1] + 4), fill=RED)
        path(d, [(a, b - 0.42 * scale), (a, b + 0.14 * scale)], INK, 6)
        for sign in (-1, 1):
            path(d, [(a, b - 0.32 * scale), (a + sign * 0.5 * scale, b - 0.15 * scale)], INK, 3)
            path(d, [(a, b + 0.12 * scale), (a + sign * 0.14 * scale, b + 0.95 * scale)], INK, 4)
        d.ellipse((a - 4, b - 0.64 * scale - 4, a + 4, b - 0.64 * scale + 4), fill=INK)
        yield im


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ffmpeg", default="ffmpeg")
    a = p.parse_args()
    FIG.mkdir(exist_ok=True, parents=True)
    args = [
        a.ffmpeg,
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
        str(FIG / "standing.mp4"),
    ]
    with subprocess.Popen(args, stdin=subprocess.PIPE) as pipe:
        for i, im in enumerate(frames()):
            if i == 195:
                im.save(FIG / "frame.png")
            pipe.stdin.write(im.tobytes())
        pipe.stdin.close()
        if pipe.wait():
            raise ArithmeticError("Film encoding failed")


if __name__ == "__main__":
    main()
