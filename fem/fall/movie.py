"""Orthographic elevation and moving detail from integration snapshots."""

import argparse
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from ..installation import endpoints, snapshot
from .model import OUT, baseline, settings

BG, INK, SOFT, RULE = "#fbfcfa", "#112e43", "#526d7e", "#d9e3e7"
MAIN, BACK, END, LEASH, RING = "#087a70", "#687fb5", "#db8524", "#c94124", "#086574"
S = 2


@lru_cache(None)
def font(size, bold):
    name = "Bold" if bold else "Regular"
    try:
        return ImageFont.truetype(f"Lato-{name}.ttf", size*S)
    except OSError:
        return ImageFont.truetype(f"DejaVuSans{'-Bold' if bold else ''}.ttf", size*S)


class Panel:
    def __init__(self, width, height, color=BG):
        self.image = Image.new("RGB", (width*S, height*S), color)
        self.draw = ImageDraw.Draw(self.image)

    def label(self, x, y, text, size=21, color=INK, bold=False, anchor="lm"):
        self.draw.text((x*S, y*S), text, color, font(size, bold), anchor=anchor)

    def line(self, xy, color, width=2):
        self.draw.line([(x*S, y*S) for x,y in xy], color, round(width*S), joint="curve")

    def dot(self, xy, r, color, fill=True):
        x, y = xy
        self.draw.ellipse([(x-r)*S, (y-r)*S, (x+r)*S, (y+r)*S],
                          fill=color if fill else None, outline=color, width=2*S)


class Elevation:
    def __init__(self, folder):
        h = np.load(folder/"history.npz")
        self.c = settings(folder/"summary.json")["config"]
        self.time = h["time_s"]
        self.lines = dict(zip(h["paths"], h["path_nodes"]))
        self.ring = int(h["ring_index"])
        self.leash = h["leash_N"]/1000
        self.pulls = np.array([h["A_N"], h["B_N"]]).T/1000
        p = h["position_m"]
        origin = p[0, -3]
        axis = p[0, -2]-origin
        axis[2] = 0
        axis /= np.linalg.norm(axis)
        basis = np.array([axis, [0., 0, 1.]]).T
        self.p = (p-origin) @ basis
        geometry = snapshot(baseline()["source"]["config"])
        self.base = (endpoints(geometry["lines"]["AB"]["bases"])-origin) @ basis
        self.scale = 1710/self.p[0, -2, 0]
        self.speed = h["com_v_m_s"]
        h.close()

    def draw_rig(self, a, i, scale, origin):
        c = self.c
        def point(xz):
            return origin + np.array([scale, -scale])*xz

        q = self.p[i]
        for name, ids in self.lines.items():
            kind = name.split("_")[-1]
            if kind in ("internal", "external") or name=="centre_backup":
                continue
            color, width = {"rubber": (END, 7), "main": (MAIN, 3.5), "backup": (BACK, 2)}[kind]
            a.line([point(r) for r in q[ids]], color, width)
        for end in ("end_A_rubber", "end_B_rubber"):
            for node in self.lines[end][[0, -1]]:
                a.dot(point(q[node]), 5, INK)
        body, ring = q[-1], q[self.ring]
        feet = body-[0., c["com_m"]]
        harness = feet+[0., c["harness_m"]]
        def limb(points, width):
            a.line([point(feet+np.array([x, y])*c["height_m"]) for x,y in points],
                   INK, max(2.5, width*scale))
        limb([(0,.85), (0,.51)], .13)
        for sign in (-1, 1):
            limb([(0,.52), (sign*.04,.27), (sign*.05,.02), (sign*.096,.02)], .063)
            limb([(0,.79), (sign*.145,.66), (sign*.20,.52)], .052)
        a.dot(point(feet+[0., .932*c["height_m"]]), scale*c["height_m"]*.067, INK)
        a.dot(point(body), max(2.5, scale*.028), "white")
        # A two-leg length-preserving slack symbol, with no rope inertia.
        d = ring-harness
        r = np.linalg.norm(d)
        normal = np.array([d[1], -d[0]])/max(r, 1e-12)
        if normal[0] < 0:
            normal *= -1
        bend = (ring+harness)/2 + normal*.5*np.sqrt(max(0., c["leash_m"]**2-r**2))
        a.line([point(harness), point(bend), point(ring)], LEASH, max(2.5, scale*c["diameter_m"]))
        a.dot(point(harness), max(2.5, scale*.027), LEASH)
        radius = max(4., scale*c["ring_ID_m"]/2+1)
        a.dot(point(ring), radius+2, "white", False)
        a.dot(point(ring), radius, RING, False)

    def layout(self, end, rate):
        p = Panel(1920, 1080)
        p.label(57, 48, "FEM 3.1    /    FreestyleV1", 32, INK, True)
        p.label(493, 49, "Rigid heads     ·     72 kg     ·     1.20 m elastic leash", 24, SOFT)
        p.label(1855, 49, rate, 25, MAIN, True, "rm")
        p.line([(55, 87), (1865, 87)], RULE)
        for x, label, color in [(490,"Main + centre",MAIN), (765,"Outer backups",BACK),
                                (1040,"Bungees",END), (1260,"Leash",LEASH)]:
            p.line([(x, 553), (x+44, 553)], color, 5)
            p.label(x+58, 553, label, 21, SOFT)
        for j, (base, top) in enumerate(zip(self.base, self.p[0,-3:-1])):
            x, y = [105, 172]-top*[-self.scale, self.scale]
            bx, by = [105, 172]-base*[-self.scale, self.scale]
            p.label(x, y-35, "AB"[j], 25, INK, True, "mm")
            tx, ty = np.linspace(x, bx, 25), np.linspace(y, by, 25)
            for dx in (-6, 6):
                p.line([(x+dx, y), (bx+dx, by)], SOFT, 2)
            p.line(list(zip(tx+6*(-1.)**np.arange(25), ty)), SOFT, 1.5)
            p.line([(bx-18, by), (bx+18, by)], INK, 4)
        p.line([(55, 608), (1865, 608)], RULE)
        p.line([(605, 635), (605, 1040)], RULE)
        p.label(650, 657, "TENSION  /  RESULTANTS   (kN)", 20, SOFT, True)
        p.label(1850, 657, "Time from release (s)", 20, SOFT, False, "rm")
        for y in (741, 873, 1005):
            p.line([(1030, y), (1845, y)], RULE, 1)
        for k in range(5):
            x = 1030+815*k/4
            p.label(x, 1031, f"{end*k/4:.2f}", 18, SOFT, False, "mm")
        mask = self.time<=end+1e-10
        x = self.time[mask]/end*815+1030
        for y, label, values, color in [(741,"Leash",self.leash,LEASH),
                                        (873,"Tower A",self.pulls[:,0],MAIN),
                                        (1005,"Tower B",self.pulls[:,1],BACK)]:
            p.label(650, y-45, label, 24, color, True)
            p.line(list(zip(x, y-22*values[mask])), color, 1.5)
        return p

    def frame(self, template, i, end):
        a = Panel(1,1)
        a.image = template.image.copy()
        a.draw = ImageDraw.Draw(a.image)
        self.draw_rig(a, i, self.scale, np.array([105., 172.]))
        detail = Panel(560, 420, "#eef4f3")
        body = self.p[i, -1]
        self.draw_rig(detail, i, 142, [280, 228]+body*[-142, 142])
        detail.label(18, 24, "COM FRAME", 17, SOFT, True)
        detail.label(540, 24, "Taut" if self.leash[i]>0 else "Slack", 20, LEASH, True, "rm")
        detail.label(18, 390, f"v  {self.speed[i]:+.2f} m/s", 19, INK, True)
        detail.line([(398, 390), (469, 390)], INK)
        detail.label(478, 390, "0.5 m", 18)
        a.image.paste(detail.image, (25*S, 633*S))
        a.label(1480, 49, f"{self.time[i]:.3f} s", 32, INK, True, "rm")
        x = 1030+815*self.time[i]/end
        a.line([(x, 685), (x,1005)], INK, 1.5)
        for y, value, color in zip((741,873,1005), [self.leash[i], *self.pulls[i]], (LEASH, MAIN, BACK)):
            a.label(975, y-45, f"{value:.2f}", 32, color, True, "rm")
            a.dot((x, y-22*value), 5, INK)
        return a.image.resize((1920, 1080), Image.Resampling.BILINEAR)

    def encode(self, path, end, factor, ffmpeg):
        fps = 50
        title = "Real time" if factor==1 else f"Slow motion   /   1:{factor}"
        template = self.layout(end, title)
        cmd = [ffmpeg, "-y", "-loglevel", "error", "-f", "rawvideo", "-s", "1920x1080",
               "-pix_fmt", "rgb24", "-r", str(fps), "-i", "-", "-c:v", "libx264",
               "-threads", "4", "-preset", "fast", "-crf", "17", "-pix_fmt", "yuv420p",
               "-movflags", "+faststart", str(path)]
        with subprocess.Popen(cmd, stdin=subprocess.PIPE) as encoder:
            for t in np.linspace(0, end, round(end*factor*fps)+1):
                i = round(t/self.time[1])
                encoder.stdin.write(self.frame(template, i, end).tobytes())
            encoder.stdin.close()
            if encoder.wait():
                raise RuntimeError("Video encoding failed")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--ffmpeg", default="ffmpeg")
    args = parser.parse_args()
    view = Elevation(args.output)
    view.encode(args.output/"fall.mp4", view.time[-1], 1, args.ffmpeg)
    view.encode(args.output/"catch.mp4", .24, 20, args.ffmpeg)
    view.encode(args.output/"arrest.mp4", 1.9, 4, args.ffmpeg)
