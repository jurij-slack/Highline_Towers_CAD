"""Fixed material stress histories, cycle counts, maxima and matched controls."""

import itertools
import zipfile

import numpy as np
from scipy.spatial.transform import Rotation

from ..beam import rotate
from .loads import NAMES, RUNS, source
from .modal import table
from .refine import STUDIES, path
from .transient import models


def mapped(file, name):
    """Memory-map a large C-order member of an uncompressed np.savez archive."""
    with zipfile.ZipFile(file) as z, open(file, "rb") as f:
        info = z.getinfo(name + ".npy")
        if info.compress_type != zipfile.ZIP_STORED:
            raise ValueError("Need uncompressed archive")
        f.seek(info.header_offset + 26)
        offset = sum(int.from_bytes(f.read(2), "little") for _ in range(2))
        f.seek(offset, 1)
        if np.lib.format.read_magic(f) != (1, 0):
            raise ValueError("Unexpected npy version")
        shape, order, dtype = np.lib.format.read_array_header_1_0(f)
        assert not order
        return np.memmap(file, dtype, "r", f.tell(), shape)


def rainflow(x):
    """Three-point stack, counting the two open ends as half cycles."""
    x = x[np.r_[True, np.diff(x) != 0]]
    if len(x) < 2:
        return
    stack = []
    for a in x[np.r_[True, np.diff(x)[:-1] * np.diff(x)[1:] < 0, True]]:
        stack.append(a)
        while len(stack) >= 3:
            p, q, r = stack[-3:]
            if abs(r - q) < abs(q - p):
                break
            half = len(stack) == 3
            yield abs(q - p), (p + q) / 2, 0.5 if half else 1.0
            if half:
                stack.pop(0)
            else:
                del stack[-3:-1]
    for p, q in itertools.pairwise(stack):
        yield abs(q - p), (p + q) / 2, 0.5


def stresses(t, m):
    """Section extrema are continuous. Search 16 fixed generators for ranges."""
    area, I, J, r = t.props
    n = m[:, :, 0]
    scale = np.float32((r / I) / 1e6)
    normal = n * np.float32(1e-6 / area)
    vm = np.zeros((t.nb, 2))
    bounds = np.empty((t.nb, 2, 16, 2))
    high, low = -np.inf, np.inf
    for end in (0, 1):
        a, b, torque, bend = [m[:, :, 1 + 4 * end + j].copy() for j in range(4)]
        b *= scale * (1 - 2 * end)
        a *= scale * (2 * end - 1)
        bend *= scale
        high = max(high, (normal + bend).max())
        low = min(low, (normal - bend).min())
        vm[:, end] = np.sqrt(
            ((abs(normal) + bend) ** 2 + 3 * (torque * np.float32(r / J / 1e6)) ** 2).max(0)
        )
        for k in range(16):
            angle = np.float32(k * np.pi / 8)
            stress = normal + b * np.cos(angle) + a * np.sin(angle)
            bounds[:, end, k, 0] = stress.min(0)
            bounds[:, end, k, 1] = stress.max(0)
    return vm, np.ptp(bounds, axis=3) / 2, high, low


def trace(t, m, i, end, k):
    area, I, _, r = t.props
    angle = k * np.pi / 8
    u, v = m[:, i, 1 + 4 * end : 3 + 4 * end].T
    return (
        m[:, i, 0] / area[i] + (1 - 2 * end) * (v * np.cos(angle) - u * np.sin(angle)) * r[i] / I[i]
    ) / 1e6


def norm(v):
    return np.linalg.norm(v, axis=-1)


def analyse(t, file, meta, summary, locations, guys, anchors, amplification, energy, ref=False):
    rate = int(mapped(file, "rate"))
    state, y, E = (mapped(file, k) for k in ("state", "output", "energy"))
    m, g, p, soil = t.unpack(y)
    vm, amp, high, low = stresses(t, m)
    key = file.stem
    critical = np.unravel_index(amp.argmax(), amp.shape)
    peak = np.unravel_index(vm.argmax(), vm.shape)
    i, end = peak
    section = m[:, i]
    A, I, J, r = t.props[:, i]
    extremum = (
        np.hypot(
            abs(section[:, 0]) / A + section[:, 4 + end * 4] * r / I,
            np.sqrt(3) * section[:, 3 + end * 4] * r / J,
        )
        / 1e6
    )
    frame = extremum.argmax()
    N = section[frame, 0]
    u, v = section[frame, 1 + 4 * end : 3 + 4 * end]
    sign = (1 - 2 * end) * np.sign(N or 1)
    angle = np.arctan2(-sign * u, sign * v) % (2 * np.pi)
    probes = {"range": critical, "peak": (i, end, angle * 8 / np.pi)}
    for name, seg, end in [("brace", "1", 1), ("seat", "2_above", 0), ("top", "12", 1)]:
        ids = [i for i, e in enumerate(t.elements) if e.endswith("X34V_5000_3_Chord_3_seg_" + seg)]
        probes[name] = (ids[-1 if end else 0], end, 0)
    traces = {}
    cycles = {}
    for name, (i, end, k) in probes.items():
        x = traces[name] = trace(t, m, i, end, k)
        z = cycles[name + "_cycles"] = np.array(list(rainflow(x)))
        locations.append(
            dict(
                **meta,
                probe=name,
                element=t.elements[i],
                end=end,
                deg=k * 22.5,
                initial=x[0],
                min=x.min(),
                max=x.max(),
                range=np.ptp(x),
                amplitude=np.ptp(x) / 2,
                mean=(x.min() + x.max()) / 2,
                tmin=x.argmin() / rate,
                tmax=x.argmax() / rate,
                cycles=z[:, 2].sum(),
                over5=z[z[:, 0] >= 5, 2].sum(),
                largest_cycle=z[:, 0].max(),
            )
        )
    q = state[:, 0]
    u = (t.u[0] + q[:, :3]) @ t.axes.T * 1000
    rotation = Rotation.from_matrix(rotate(q[:, 3:6]) @ t.R[0]).as_rotvec()
    a = state[:, 2, :3] @ t.axes.T
    i = 6 * t.foot
    ub = t.u[t.foot] + q[:, i : i + 3]
    R = rotate(q[:, i + 3 : i + 6]) @ t.R[t.foot]
    tilt = np.arccos(np.clip(R[:, 2, 2], -1, 1))
    lift = np.maximum(
        0, ub[:, 2] + t.thickness * (1 - R[:, 2, 2]) + t.width / 2 * abs((R @ t.Q)[:, 2, :2]).sum(1)
    )
    forces = {}
    for j, k in enumerate(t.names):
        x = g[:, j, 0]
        guys.append(
            dict(
                **meta,
                guy=k,
                min_N=x.min(),
                max_N=x.max(),
                slack_s=(x == 0).sum() / rate,
                any_slack_s=(g[:, j, : t.ns] == 0).any(1).sum() / rate,
            )
        )
        anchor = t.anchors[j]
        # Recover the eliminated mass row. Damping acts on reduced DOFs only.
        stop = 6 * t.nn + 3 * (j + 1) * (t.ns - 1)
        inertia = (t.inputs[4][j, 6] / 6) * state[:, 2, stop - 3 : stop]
        forces[anchor] = forces.get(anchor, 0) + g[:, j, -3:] + inertia
    for k, F in forces.items():
        j = norm(F).argmax()
        anchors.append(
            dict(**meta, id=k, time=j / rate, peak_N=norm(F[j]), E=F[j, 0], N=F[j, 1], U=F[j, 2])
        )
    total = max(norm(f).max() for f in forces.values())
    area = (p > 0).mean(1)
    peakP = p.max(1) / 1000
    energy.append(
        dict(
            **meta,
            max_K=E[:, 0].max(),
            max_elastic=E[:, 1].max(),
            delta_G=E[-1, 2] - E[0, 2],
            damping=E[-1, 3],
            friction=E[-1, 4],
            work=E[-1, 5],
            max_error=abs(E[:, 6]).max(),
            max_residual=E[:, 8].max(),
        )
    )
    result = dict(
        **meta,
        peak_s=frame / rate,
        L_mm=abs(u[:, 0]).max(),
        T_mm=abs(u[:, 1]).max(),
        U_mm=abs(u[:, 2]).max(),
        rot_mrad=norm(rotation).max() * 1000,
        acc=norm(a).max(),
        compression_N=-m[:, :, 0].min(),
        bend_Nm=m[:, :, [4, 8]].max(),
        max_MPa=high,
        min_MPa=low,
        vm=vm.max(),
        amp=amp.max(),
        brace_amp=np.ptp(traces["brace"]) / 2,
        peak=t.elements[peak[0]],
        min_guy_N=g[:, :, 0].min(),
        slack_s=(g[:, :, 0] == 0).any(1).sum() / rate,
        anchor_N=total,
        lift_mm=lift.max() * 1e3,
        tilt_mrad=tilt.max() * 1e3,
        drift_mm=norm(ub[:, :2]).max() * 1e3,
        slip_mm=E[:, 9].max() * 1e3,
        kPa=peakP.max(),
        contact=area.min(),
        gap_mm=soil[:, 6].min() * 1e3,
    )
    summary.append(result)
    print(key, *[round(float(result[k]), 3) for k in ("L_mm", "vm", "amp", "kPa")], flush=True)
    np.savez(
        RUNS / (key + "_summary.npz"),
        peak_frame=frame,
        vm=vm,
        amp=amp,
        head=u,
        acc=a,
        tilt=tilt,
        area=area,
        pressure=peakP,
        rotation=rotation,
        lift=lift,
        guys=g[:, :, 0],
        anchors=list(forces),
        reactions=np.array(list(forces.values())),
        **traces,
        **cycles,
    )
    if ref:
        return
    with np.load(RUNS / (key + "_linear.npz")) as data:
        row = dict(**meta)
        qs, lin = data["qs"], data["y"]
        for k, x, j in [
            ("L", u[:, 0] / 1000, 0),
            ("c3", traces["brace"], 3),
            ("guy", g[:, 1, 0], 7),
            ("base", soil[:, 2], 8),
        ]:
            control = abs(qs[:, j]).max()
            row[k + "_qs"] = control
            row[k + "_linear"] = abs(lin[:, j]).max() / control
            row[k + "_nonlinear"] = abs(x - x[0]).max() / control
        amplification.append(row)


def main():
    towers = {c: models(c) for c in "BD"}
    tables = {k: [] for k in ("response", "fibres", "guys", "anchors", "amplification", "energy")}
    for name in NAMES:
        stage = source(name)[2]
        for c, s in ("BA", "BB", "DA", "DB"):
            analyse(
                towers[c][stage, s],
                RUNS / f"{c}{s}_{name}.npz",
                {"case": name, "config": c, "side": s},
                *tables.values(),
            )
    for rate, band, mesh in STUDIES:
        t = towers["D"][3, "A"] if mesh == 1 else models("D", mesh)[3, "A"]
        analyse(
            t,
            path(rate, band, mesh),
            {"case": f"{rate}_{band}_{mesh}", "config": "D", "side": "A"},
            *tables.values(),
            ref=True,
        )
    for k, v in tables.items():
        table(k, v)


if __name__ == "__main__":
    main()
