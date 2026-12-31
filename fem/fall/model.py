"""Static preparation and transient integration for the installed D inventory."""

import ctypes as ct
import gzip
import json
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.interpolate import PPoly

from ..materials import ROOT
from ..rig import Rig

HERE = Path(__file__).parent
OUT = ROOT / "fem/results31"
SOURCE = ROOT / "fem/results21/D.json.gz"
COLUMNS = (
    "distance_m leash_N leash_J guide_E_N guide_N_N com_z_m com_v_m_s com_a_m_s2 "
    "ring_z_m ring_v_m_s A_E_N A_N_N A_U_N B_E_N B_N_N B_U_N A_N B_N "
    "line_K_J line_G_J P_E_Ns P_N_Ns P_U_Ns walker_K_J walker_G_J ring_net_U_N"
).split()


def settings(path=HERE / "default.json"):
    return json.loads(Path(path).read_text())


def baseline():
    with gzip.open(SOURCE) as f:
        return json.load(f)


def intervals(curve):
    """Export FEM polynomials with continuous primitive and terminal tangent."""
    x = curve.x
    p = curve.pchip or PPoly([np.diff(curve.y)/np.diff(x), curve.y[:-1]], x)
    c = np.zeros((len(x), 4))
    c[:-1, -len(p.c):] = p.c.T
    c[-1, 2:] = p(x[-1], 1), curve.y[-1]
    return np.column_stack((x, c, p.antiderivative()(x)))


@lru_cache(maxsize=1)
def kernel():
    with tempfile.TemporaryDirectory() as temp:
        so = Path(temp) / "step.so"
        subprocess.run(["g++", "-std=c++17", "-O3", "-fPIC", "-shared",
                        str(HERE / "step.cpp"), "-o", str(so)], check=True)
        fn = ct.CDLL(str(so)).advance
    fn.argtypes = [ct.c_int]*6 + [ct.c_double]*5 + [ct.c_int] + [ct.c_void_p]*10
    fn.restype = ct.c_int
    return fn


class Model:
    """Local horizontal AB, transverse, up with origin at A. The final three nodes are A, B and COM."""

    def __init__(self, config, *, reference=False):
        self.c = c = config.copy()
        if not all(np.isfinite(v) and v > 0 for v in c.values()):
            raise ValueError("Positive finite physical and numerical inputs required")
        if c["harness_m"] > c["leash_m"] or max(c["harness_m"], c["com_m"]) > c["height_m"]:
            raise ValueError("Invalid standing geometry")
        d = baseline()
        lc2 = d["states"]["LC2"]["line"]
        cfg = d["source"]["config"]
        cfg["mesh"]["line"] = self.n = c["elements"]
        cfg["gravity_m_s2"] = c["gravity_m_s2"]
        rig = self.rig = Rig(cfg)
        ends = np.array(lc2["ends_m"])
        cut = lc2["cut_m"]
        ring = c["ring_kg"]
        if reference:  # bare 50 m FreestyleV1 comparison only
            ends = np.array([[0., 0, 0], [50., 0, 0]])
            cut = rig.solve(ends)[0]["cut_m"]
            ring = 0.
        self.origin = ends[0]
        axis = ends[1] - ends[0]
        axis[2] = 0
        axis /= np.linalg.norm(axis)
        self.basis = np.array([axis, [-axis[1], axis[0], 0], [0., 0, 1]])
        rig.c["walker_kg"] = ring
        self.unloaded = rig.solve(ends, cut)[0]
        rig.c["walker_kg"] += c["walker_kg"]
        self.standing = rig.solve(ends, cut)[0]
        self._mesh(ring)

    def _mesh(self, ring):
        n, rig = self.n, self.rig
        # First number the continuous backbone, then each independent loop.
        count = 5*n+1 + 2*(n-1) + 1
        spine = np.arange(5*n+1)-1
        spine[[0, -1]] = count-3, count-2
        self.ring = spine[5*n//2]
        self.mass = np.zeros(count)
        self.q = np.zeros((count, 3))
        self.q0 = np.zeros_like(self.q)
        self.names, nodes, laws, table = [], [], [], []
        self.curves = []
        starts = dict(end_A=0, outer_A=1, loop_A=1, centre=2, outer_B=3, loop_B=3, end_B=4)
        for key, section in self.standing["sections"].items():
            start = starts[key]*n
            ids = spine[start:start+n+1].copy()
            if key.startswith("loop"):
                i = 5*n-1 + (n-1)*(key=="loop_B")
                ids[1:-1] = np.arange(i, i+n-1)
            for q, state in ((self.q, self.standing), (self.q0, self.unloaded)):
                q[ids] = state["sections"][key]["nodes_m"] - self.origin
            self.mass[ids[:-1]] += section["mass_kg"]/(2*n)
            self.mass[ids[1:]] += section["mass_kg"]/(2*n)
            for path, data in section["paths"].items():
                if key.startswith("end"):
                    curve = rig.end[path][0]
                elif key=="centre":
                    curve = rig.centre[path][0]
                else:
                    curve = getattr(rig, path)
                coeff = intervals(curve)
                laws.append((len(table), len(table)+len(coeff)-1, data["rest_m"]/n))
                table.extend(coeff)
                nodes.append(ids)
                self.names.append(key+"_"+path)
                self.curves.append(curve)
        # Preserve the invariant vertical plane exactly, even through slack phases.
        for q in (self.q, self.q0):
            q[:] = q @ self.basis.T
            q[:, 1] = 0.
        self.mass[spine[[n, 4*n]]] += rig.hardware
        self.mass[self.ring] += ring
        self.mass[-1] = self.c["walker_kg"]
        self.q[-1] = self.q[self.ring] + [0, 0, self.c["com_m"]]
        self.laws = np.array(laws, dtype="i4,i4,f8")
        self.table = np.array(table)
        self.nodes = np.array(nodes, np.int32)
        self.columns = COLUMNS + [name+"_"+unit for name in self.names
                                  for unit in ("min_N", "max_N", "m", "J", "below")]

    def integrate(self, q, v, steps, stride=None, *, hold=False, heads=None):
        """Advance q and v in place, keeping samples synchronized.

        Optional heads has shape (steps+1, 3, 2, 3), with position, velocity
        and acceleration of A and B in the same fixed local axes as q and v.
        Returned forces act on the towers in site ENU. Rerun trials on copies.
        """
        c = self.c
        count, paths = len(self.mass), len(self.names)
        if steps < 0 or steps > 10000000 or (stride is not None and stride < 1):
            raise ValueError("Invalid integration block")
        for x in (q, v):
            if (x.shape != self.q.shape or x.dtype != np.float64 or
                    not x.flags.c_contiguous or not x.flags.writeable):
                raise ValueError("Expected writable contiguous double node vectors")
        rows = np.empty((steps+1, len(self.columns)))
        states = tension = None
        if stride:
            samples = steps//stride+1
            states = np.empty((samples, 2, count, 3))
            tension = np.empty((samples, paths, self.n))
        if heads is not None:
            heads = np.ascontiguousarray(heads, dtype=np.float64)
            if heads.shape != (steps+1, 3, 2, 3) or not np.isfinite(heads).all():
                raise ValueError("Expected finite head motion samples including both endpoints")
        arrays = (self.mass, self.nodes, self.laws, self.table, q, v, rows, states, tension, heads)
        error = kernel()(
            count, self.ring, self.n, paths, steps, stride or 1,
            c["step_us"]*1e-6, self.rig.g, c["harness_m"]-c["com_m"],
            c["leash_m"], c["EA_N"]/c["leash_m"], hold,
            *(None if x is None else x.ctypes.data for x in arrays))
        if error >= 0 or not np.isfinite(rows).all():
            raise ArithmeticError(f"Collapsed element or non-finite trajectory at step {error}")
        for i in (3, 10, 13, 20):
            width = 2 if i==3 else 3
            rows[:, i:i+width] = rows[:, i:i+width] @ self.basis[:width, :width]
        history = dict(zip(self.columns, rows.T))
        if heads is not None:
            pulls = rows[:, 10:16].reshape(-1, 2, 3)
            history["support_W"] = -(pulls*(heads[:, 1] @ self.basis)).sum(axis=(1, 2))
        return history, states, tension
