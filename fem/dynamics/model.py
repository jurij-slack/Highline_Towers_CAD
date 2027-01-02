"""One independent tower block, including dynamic guy coordinates."""

import ctypes as ct
import os
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import block_diag
from scipy.optimize._numdiff import group_columns
from scipy.sparse.linalg import spsolve

from ..beam import rotate, spin
from ..fall.model import intervals
from ..installation import Installation, transform
from ..study import stages
from ..study21 import configurations


@lru_cache(None)
def kernel():
    headers = os.environ.get(
        "EIGEN_INCLUDE_DIR", Path.home() / "miniconda3/envs/freecad_env/include/eigen3"
    )
    with tempfile.TemporaryDirectory() as d:
        so = Path(d) / "tower.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-shared",
                "-fPIC",
                "-I" + str(headers),
                "-I/usr/include/eigen3",
                Path(__file__).with_name("residual.cpp"),
                Path(__file__).with_name("guy.cpp"),
                "-o",
                so,
            ],
            check=True,
        )
        lib = ct.CDLL(str(so))
        fn = lib.evaluate
        fn.guy_step = lib.guy_step
        fn.guy_step.argtypes = [ct.c_void_p] * 10
        fn.guy_step.restype = ct.c_int
    fn.argtypes = [ct.c_void_p] * 14 + [ct.c_int, ct.c_void_p]
    fn.restype = ct.c_double
    return fn


def installations(config, refinement=1, *, custom=None):
    cfg = custom if custom is not None else configurations()[config][0]
    if custom is None:
        cfg["mesh"].update(beam=refinement, guy=8 * refinement)
    m = Installation(cfg)
    for name, stage, args in stages("normal", 72):
        if "mass" in args:
            m.rig.c["walker_kg"] = args.pop("mass")
        state, _ = m.solve(stage, **args)
        if name in ("LC1", "LC2", "LC3"):
            yield stage, m, state


def beam_mass(n, L, mass, inertia_area):
    """Integrate axial linear, transverse Hermite and linear rotary inertia."""
    eye = np.eye(3)
    axial = np.outer(n, n)
    rotary = inertia_area * (eye + axial)
    M = np.zeros((12, 12))
    points, weights = np.polynomial.legendre.leggauss(4)
    for t, w in zip(0.5 * (1 + points), weights / 2):
        N, R = np.zeros((3, 12)), np.zeros((3, 12))
        for i, a, h, k in (
            (0, 1 - t, 1 - 3 * t * t + 2 * t**3, t * (1 - t) ** 2),
            (6, t, 3 * t * t - 2 * t**3, t * t * (t - 1)),
        ):
            N[:, i : i + 3] = a * axial + h * (eye - axial)
            N[:, i + 3 : i + 6] = -k * L * spin(n)
            R[:, i + 3 : i + 6] = a * eye
        M += mass * w * (N.T @ N + R.T @ rotary @ R)
    return M


def cable_mass(m):
    return m / 6 * np.kron([[2, 1], [1, 2]], np.eye(3))


class Tower:
    def __init__(self, m, state, side, hardware=0.10):
        self.side = side
        j = "AB".index(side)
        self.stage_force = np.array(state["line"]["pulls_N"][j] if state["line"] else np.zeros(3))
        self.base = m.base[side]
        self.axis = m.ends[1] - m.ends[0]
        self.axis[2] = 0
        self.axis *= (1 - 2 * j) / np.linalg.norm(self.axis)
        self.axes = np.array([self.axis, np.cross([0, 0, 1], self.axis), [0, 0, 1.0]])
        idx = np.array([i for i, (e, _, _) in enumerate(m.records) if e["tower_id"] == side])
        nodes = np.unique(m.pair[idx])
        local = np.full(len(m.X), -1)
        local[nodes] = np.arange(len(nodes))
        self.pair = local[m.pair[idx]]
        head, base = self.head, self.foot = local[m.head[j]], local[m.legs[side][0]]
        assert head == 0
        self.elements = [m.records[i][0]["element_id"] for i in idx]
        self.X, self.u, self.R = m.X[nodes], m.u[nodes].copy(), m.R[nodes].copy()
        self.offset = m.offset[idx]
        self.X0 = m.X0[idx]
        self.arm = m.line_arm[j]
        b = m.beams
        self.props = np.array([b.area[idx], b.I[idx], b.J[idx], b.radius[idx]])
        delta = np.diff((self.X + self.u)[self.pair], axis=1)[:, 0]
        beams = np.column_stack(
            [
                self.pair,
                self.offset.reshape(len(idx), 6),
                delta,
                b.L[idx],
                b.n[idx],
                b.u[idx],
                b.axial[idx],
                b.bend[idx],
                b.twist[idx],
                b.mass[idx],
            ]
        )
        f = m.feet[side]
        s = f.soil
        self.Q, self.width, self.thickness = f.Q, f.width, f.thickness
        self.history = np.column_stack([f.ref, f.last_gap, f.distance])
        cfg = np.r_[
            m.g, s["normal_N_m3"], s["tangent_N_m3"], s["mu"], f.area, self.arm, self.u[base]
        ]
        w = m.walls[side]
        wall = np.column_stack(
            [
                local[w.pair],
                w.weights,
                w.offset.reshape(len(w.pair), 6),
                w.normal,
                w.gap,
                w.scale,
                np.einsum("ni,nij->nj", w.weights, w.reference) - self.base,
            ]
        )
        wall[:, 13] -= np.sum(w.normal * np.einsum("ni,nij->nj", w.weights, m.u[w.pair]), axis=1)
        wall[:, 15:] += np.einsum("ni,nij->nj", w.weights, m.u[w.pair])
        assert (wall[:, :2] >= 0).all()
        # Connector allowance per chord at the two internal splices.
        levels = np.round(self.X[:, 2] - self.base[2], 6)
        self.splice = np.flatnonzero(np.isin(levels, [3, 7]))
        assert len(self.splice) == 8
        node = np.column_stack([self.R.reshape(-1, 9), np.zeros((len(nodes), 4))])
        node[head, 9:] = np.r_[m.plate_mass, m.cg]
        node[base, 9] = m.bottom_mass
        gl = m.guys
        ns = self.ns = gl.n
        self.names, self.anchors, strands, xyz = [], [], [], []
        poly = np.zeros((1, 6))
        for i, (name, k, _) in enumerate(gl.records):
            if k != side:
                continue
            self.names.append(name)
            guy = state["guys"][name]
            self.anchors.append(guy["anchor_id"])
            x = guy["nodes_m"].copy()
            xyz.append(x.copy())
            x[0] = m.X[m.gh[i]] + m.u[m.gh[i]]
            EA = getattr(gl.laws[i], "EA_N", 0.0)
            if not EA:
                poly = intervals(gl.laws[i])
            strands.append(
                np.r_[
                    local[m.gh[i]],
                    m.guy_arm[i],
                    gl.rest[i] / ns,
                    EA,
                    gl.mass[i] / ns,
                    np.diff(x, axis=0).ravel(),
                ]
            )
        self.xyz = np.array(xyz)
        self.ng, self.nb, self.nn = len(strands), len(beams), len(nodes)
        self.nd = 6 * self.nn + 3 * self.ng * (ns - 1)
        self.nc = len(f.points)
        size = np.array(
            [self.nn, self.nb, self.ng, ns, self.nc, len(wall), len(poly), head, base], np.int32
        )
        self.inputs = [size] + [
            np.ascontiguousarray(a, float)
            for a in (cfg, node, beams, strands, poly, f.points, wall)
        ]
        self.zero = np.zeros(self.nd)
        self.outsize = self.nb * 9 + self.ng * (ns + 3) + self.nc + 13
        self.static_error = np.max(abs(self.evaluate(self.zero, self.stage_force, self.history)[0]))
        self.inputs[2][self.splice, 9] = hardware
        self.M = self.mass()
        self.q0 = self.zero.copy()
        self.S = self.pattern()

    def evaluate(self, q, force, history, freeze=False, detailed=True, *, parts=None):
        """Return residual, trial history and packed section, cable, soil and work outputs."""
        if q.shape != (self.nd,) or force.shape != (3,) or history.shape != (self.nc, 4):
            raise ValueError("Check coordinate, force and contact dimensions")
        q, force, history = (
            np.require(x, dtype=float, requirements=["C", "A"]) for x in (q, force, history)
        )
        r, new = np.empty_like(self.zero), np.empty_like(history)
        out = np.empty(self.outsize) if detailed else None
        args = [*self.inputs, q, force, history, new, r, out]
        if parts is not None and (parts.shape != (4,) or parts.dtype != float
                                  or not parts.flags.c_contiguous or not parts.flags.writeable):
            raise ValueError("Expected writable float64 beam U,G and guy U,G buffer")
        energy = kernel()(*(x.ctypes.data if x is not None else None for x in args), freeze,
                          None if parts is None else parts.ctypes.data)
        if not np.isfinite(energy):
            raise ArithmeticError("Invalid trial geometry or guy outside tensile chart")
        return r, new, out

    def guy_step(self, start, end, audit=False):
        """Twice the DG correction, mean anchor correction and optional interval work."""
        q0, q1 = (np.ascontiguousarray(q, float) for q in (start, end))
        if q0.shape != (self.nd,) or q1.shape != (self.nd,):
            raise ValueError("Check guy coordinate dimensions")
        change, anchor = np.empty(self.nd), np.empty(3)
        data = np.empty((self.ng, self.ns, 5)) if audit else None
        size, cfg, nodes, _, guys, poly, *_ = self.inputs
        args = size, cfg, nodes, guys, poly, q0, q1, change, anchor, data
        if kernel().guy_step(*(x.ctypes.data if x is not None else None for x in args)):
            raise ArithmeticError("Invalid guy geometry or strain")
        return change, anchor, data

    def unpack(self, y):
        a, b = 9 * self.nb, self.ng * (self.ns + 3)
        return (
            y[..., :a].reshape(*y.shape[:-1], self.nb, 9),
            y[..., a : a + b].reshape(*y.shape[:-1], self.ng, self.ns + 3),
            y[..., a + b : -13],
            y[..., -13:],
        )

    def mass(self, *, frame_only=False):
        M = np.zeros((self.nd, self.nd))
        _, _, node, beams, guys, *_ = self.inputs
        for e, pair in enumerate(self.pair):
            dofs = (6 * pair[:, None] + np.arange(6)).ravel()
            T = block_diag(*transform(np.einsum("nij,nj->ni", self.R[pair], self.offset[e])))
            a = beams[e]
            block = beam_mass(a[12:15], a[11], a[21], self.props[1, e] / self.props[0, e])
            M[np.ix_(dofs, dofs)] += T.T @ block @ T
        for i in np.flatnonzero(node[:, 9]):
            t = transform(self.R[i] @ node[i, 10:])[:3]
            block = t.T @ t
            if i in (self.head, self.foot):
                width = 0.350 if i == self.head else self.width
                block[3:, 3:] += np.diag([1, 1, 2]) * width**2 / 12
            M[6 * i : 6 * i + 6, 6 * i : 6 * i + 6] += node[i, 9] * block
        if frame_only:
            return sparse.csc_matrix(M)
        for i, a in enumerate(guys):
            j = int(a[0])
            T = transform(self.R[j] @ a[1:4])[:3]
            off = 6 * self.nn + 3 * i * (self.ns - 1)
            for s in range(self.ns):
                first = s == 0
                ids = np.r_[6 * j : 6 * j + 6] if first else np.arange(off + 3 * s - 3, off + 3 * s)
                right = s + 1 < self.ns
                if right:
                    ids = np.r_[ids, off + 3 * s : off + 3 * s + 3]
                B = block_diag(T if first else np.eye(3), np.eye(3) if right else np.zeros((3, 0)))
                M[np.ix_(ids, ids)] += B.T @ cable_mass(a[6]) @ B
        return sparse.csc_matrix(M)

    def pattern(self):
        # Dense 6x6 blocks also at unloaded orientations, including wall pairs.
        p = self.M.toarray() != 0
        for a, b in np.vstack([self.pair, self.inputs[-1][:, :2].astype(int)]):
            p[6 * a : 6 * a + 6, 6 * b : 6 * b + 6] = True
        for i, guy in enumerate(self.inputs[4]):
            j = int(guy[0])
            off = self.nn * 6 + i * (self.ns - 1) * 3
            p[6 * j : 6 * j + 6, off : off + 3] = True
            for s in range(self.ns - 1):
                k = off + s * 3
                p[k : k + 3, k : min(k + 6, off + 3 * (self.ns - 1))] = True
        for j in range(self.nn):
            p[6 * j : 6 * j + 6, 6 * j : 6 * j + 6] = True
        p |= p.T.copy()
        row, col = np.nonzero(p)
        color = group_columns(sparse.csc_matrix(p))
        return [
            (np.flatnonzero(color == i), row[color[col] == i], col[color[col] == i])
            for i in range(color.max() + 1)
        ]

    def tangent(self, q, force, history, freeze=True, h=3e-7, *, guy_start=None):
        K = np.zeros((self.nd, self.nd))
        for ids, row, col in self.S:
            d = self.zero.copy()
            d[ids] = h
            pos = self.evaluate(q + d, force, history, freeze, False)[0]
            neg = self.evaluate(q - d, force, history, freeze, False)[0]
            if guy_start is not None:
                # Differentiate the whole doubled mean residual, including
                # moving attachment transport. The old endpoint is fixed.
                pos += self.guy_step(guy_start, q + d)[0]
                neg += self.guy_step(guy_start, q - d)[0]
            K[row, col] = (pos[row] - neg[row]) / (2 * h)
        if freeze and guy_start is None:
            self.asymmetry = np.max(abs(K - K.T)) / np.max(abs(K))
            K = (K + K.T) / 2
        return sparse.csc_matrix(K)

    def equilibrate(self, force):
        q = self.q0.copy()
        for i in range(35):
            r, h, y = self.evaluate(q, force, self.history)
            if np.max(abs(r)) < 2e-5:
                self.history, self.q0, self.force, self.y0 = h, q, force.copy(), y
                return
            A = self.tangent(q, force, self.history, False, 2e-8)
            q += spsolve(A, -r)
        raise ArithmeticError(("Equilibrium", np.max(abs(r))))

    def prepare(self, force):
        self.equilibrate(force)
        self.K = self.tangent(self.q0, self.force, self.history)
        self.port = np.zeros((3, self.nd))
        arm = self.y0[-3:] - self.q0[:3]
        self.port[:, :3] = np.eye(3)
        for i, d in enumerate(1e-6 * np.eye(3)):
            theta = self.q0[3:6]
            self.port[:, 3 + i] = (
                (rotate(theta + d) - rotate(theta - d)) @ self.R[0] @ self.arm / 2e-6
            )
        np.testing.assert_allclose(arm, rotate(self.q0[3:6]) @ self.R[0] @ self.arm)

    def interface(self, q, v, a):
        """Absolute trial kinematics in ENU for a future line substep. No commit."""

        def left(theta):
            x = np.linalg.norm(theta)
            S = spin(theta)
            if x < 1e-4:
                b, c = 0.5 - x * x / 24, 1 / 6 - x * x / 120
            else:
                b, c = (1 - np.cos(x)) / x**2, (x - np.sin(x)) / x**3
            return np.eye(3) + b * S + c * S @ S

        theta, rate = q[3:6], v[3:6]
        arm = rotate(theta) @ self.R[0] @ self.arm
        J = left(theta)
        omega = J @ rate
        h = 1e-5 / max(1, np.linalg.norm(rate))
        Jdot = (left(theta + h * rate) - left(theta - h * rate)) / (2 * h)
        alpha = J @ a[3:6] + Jdot @ rate
        velocity = np.cross(omega, arm)
        return (
            self.X[0] + self.u[0] + q[:3] + arm,
            v[:3] + velocity,
            a[:3] + np.cross(alpha, arm) + np.cross(omega, velocity),
        )
