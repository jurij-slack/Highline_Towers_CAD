"""Rigid FreestyleV1. SI units except integration and recording intervals in µs."""
import ctypes as ct
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

from ..fall.model import COLUMNS, Model, baseline, settings
from ..rig import Rig

HERE = Path(__file__).parent
OUT = HERE.parent/"results31b"
CONTROL = ("duration incoming leg_k leg_start stroke push rise rubber_K rubber_tau "
           "web_K web_tau gauge").split()
EXTRA = ("foot_N leg_J drive_m_s rubber_branch_J web_branch_J rubber_W web_W "
         "cell_A_N cell_B_N muscle_W foot_com_W").split()
PATHS = ("end_A_rubber end_A_internal end_A_external outer_A_main loop_A_backup "
         "centre_main centre_backup outer_B_main loop_B_backup end_B_rubber "
         "end_B_internal end_B_external").split()


def defaults():
    return settings() | settings(HERE/"default.json")


@lru_cache(None)
def kernel():
    with tempfile.TemporaryDirectory() as temp:
        so = Path(temp)/"bounce.so"
        subprocess.run(["g++", "-std=c++17", "-O3", "-fPIC", "-shared",
                        str(HERE/"step.cpp"), "-o", str(so)], check=True)
        fn = ct.CDLL(str(so)).bounce
    fn.argtypes = ([ct.c_int]*6 + [ct.c_double]*5 + [ct.c_int] + [ct.c_void_p]*16
                   + [ct.c_int] + [ct.c_void_p]*2 + [ct.c_double] + [ct.c_void_p]*2)
    fn.restype = ct.c_int
    return fn


class Run:
    """Own mutable integration state and reuse FEM 3.1's exact mesh builder."""
    _mesh = Model._mesh

    def __init__(self, c, *, fixed_rig=None):
        for k in settings():
            if not np.isfinite(c[k]) or c[k] <= 0:
                raise ValueError(f"Expected positive finite {k}")
        if (c["harness_m"]>c["leash_m"] or c["com_m"]>c["height_m"] or
                not 0<c["leg_start"]<=c["leg_start"]+c["stroke"]<=c["height_m"] or
                c["leg_start"]+c["stroke"]+c["harness_m"]-c["com_m"]>c["leash_m"] or
                c["bandwidth_Hz"]<=0):
            raise ValueError("Check body, leg, leash and instrument parameters")
        self.c = c.copy()
        inst = c["installation"]
        self.n = c["elements"]
        if fixed_rig is None:
            d = baseline()
            lc2, cfg = d["states"]["LC2"]["line"], d["source"]["config"]
            cfg["mesh"]["line"] = self.n
            cfg["gravity_m_s2"] = c["gravity_m_s2"]
            cfg["rig"].update(inst.get("rig", {}))
            rig = Rig(cfg)
            ends = np.array(inst.get("ends_m", lc2["ends_m"]), float)
            cut = inst.get("cut_m", lc2["cut_m"])
        else:
            # Explicit inventory and supports, independent of tower installation files.
            rig = fixed_rig
            if rig.n != self.n or rig.g != c["gravity_m_s2"]:
                raise ValueError("Inconsistent mesh or gravity")
            ends, cut = np.array(inst["ends_m"], float), inst["cut_m"]
        self.rig = rig
        if c.get("split") and self.n < 4:
            raise ValueError("Need interior nodes to split the centre")
        if cut is None:
            cut = rig.solve(ends)[0]["cut_m"]
        self.origin = ends[0]
        axis = ends[1]-ends[0]
        axis[2] = 0
        axis /= np.linalg.norm(axis)
        self.basis = np.array([axis, [-axis[1], axis[0], 0], [0., 0, 1]])
        rig.c["walker_kg"] = c["ring_kg"]
        self.unloaded = rig.solve(ends, cut)[0]
        rig.c["walker_kg"] += c["walker_kg"]
        self.standing = rig.solve(ends, cut)[0]
        self._mesh(c["ring_kg"])
        if self.names != PATHS:
            raise ValueError("Expected standard FreestyleV1 path ordering")
        self.dt = c["step_us"]*1e-6
        self.control = np.array([c[key] for key in CONTROL], float)
        if (not np.isfinite(self.control).all() or self.control.min()<0 or
                min(c["leg_k"], c["rise"], c["gauge"], c["tail"], self.dt)<=0 or
                min(c["web_tau"], c["rubber_tau"]) <= self.dt or
                not 0 <= c["spread"] <= 1 or self.mass.min()<=0 or
                (c["incoming"] and c["duration"])):
            raise ValueError("Invalid contact, mass, dissipation or numerical settings")
        for law, curve in zip(self.laws, self.curves):
            if curve is rig.main or curve is rig.centre["backup"][0] or curve is rig.backup:
                self.table[law["f1"], 3] *= c["tail"]
        # Optional mass quadrature probe. Preserve mass and material centroid.
        dm = c["spread"]*c["ring_kg"]
        self.mass[self.ring-1:self.ring+2] += np.array([.5,-1,.5])*dm
        if c.get("split") or dm:
            from .probes import equilibrate, split_centre
            if c.get("split"):
                split_centre(self)
            equilibrate(self, self.q, c["walker_kg"])
            equilibrate(self, self.q0, 0.)
            self.q[-1] = self.q[self.ring]+[0.,0.,c["com_m"]]
        self.v = np.zeros_like(self.q)
        if c["incoming"]:
            self.q[:-1] = self.q0[:-1]
            self.q[-1] = self.q[self.ring]+[0.,0.,c["leg_start"]]
            self.v[-1,2] = -c["incoming"]
        self.columns = COLUMNS + [name+"_"+unit for name in self.names
                                  for unit in ("min_N","max_N","m","J","below","index","gauge_N")] + EXTRA
        self.memory = np.zeros((len(PATHS),self.n,2))
        self.off = np.array([-1. if c["incoming"] else c["duration"]])
        self.start = 0

    def advance(self, steps, stride=None, *, heads=None, pump=None):
        """Optional moving boundaries use the same local convention as Model.integrate."""
        if heads is not None:
            heads = np.ascontiguousarray(heads, dtype=float)
            if heads.shape != (steps+1, 3, 2, 3) or not np.isfinite(heads).all():
                raise ValueError("Check prescribed head histories")
        c = self.c
        if self.mass[-1] <= 0 and not (self.mass[-1] == 0 and getattr(self,"empty",False) and pump is None):
            raise ValueError("Cannot advance a static-only unloaded mesh")
        if not 0 <= steps <= 1000000 or (stride is not None and stride<1):
            raise ValueError("Invalid step count or stride")
        rows = np.empty((steps+1, len(self.columns)))
        states = tension = None
        if stride:
            samples = steps//stride+1
            states = np.empty((samples, 2, *self.q.shape))
            tension = np.empty((samples, len(PATHS), self.n))
        drive = None
        if pump is not None:
            pump = np.ascontiguousarray(pump, dtype=float)
            if (pump.shape != (7,) or not np.isfinite(pump).all() or
                    min(pump[:4]) <= 0 or pump[4] < 0 or pump[5] <= 0 or
                    pump[1]*2 > pump[0] or not 0 <= pump[6] < c["leg_start"] or
                    c["incoming"] or c["duration"]):
                raise ValueError("Invalid periodic leg control")
            drive = np.empty((steps+1, 2))
        shear = c.get("foot_shear_N_m", -1.)
        if "foot_shear_N_m" in c and (pump is None or shear < 0 or not np.isfinite(shear)):
            raise ValueError("Lateral walker requires pump and nonnegative shear stiffness")
        tapes = getattr(self, 'tapes', None)
        eyes = 0 if tapes is None else len(tapes)
        contact = np.zeros((steps+1, 5)) if eyes else None
        arrays = (self.mass, self.nodes, self.laws, self.table, self.q, self.v,
                  rows, states, tension, self.control, self.memory, self.off, heads, pump, drive,
                  getattr(self, "rest", None))
        mount = getattr(self, "mount", None)
        if mount is not None:
            if pump is None or shear < 0:
                raise ValueError("Remount requires lateral pumping model")
            state = mount.checked(self)
            support = np.zeros((steps+1, 9))
        error = kernel()(len(self.mass), self.ring, self.n, len(PATHS), steps, stride or 1,
                         self.dt, self.rig.g, c["harness_m"]-c["com_m"],
                         c["leash_m"], c["EA_N"]/c["leash_m"], self.start,
                         *(None if x is None else x.ctypes.data for x in arrays), eyes,
                         tapes.ctypes.data if eyes else None, contact.ctypes.data if eyes else None, shear,
                         state.ctypes.data if mount is not None else None,
                         support.ctypes.data if mount is not None else None)
        if error >= 0 or not np.isfinite(rows).all():
            raise ArithmeticError(f"Bad trajectory in block starting at {self.start}, step {error}")
        self.start += steps
        for i in (3,10,13,20):
            width = 2 if i==3 else 3
            rows[:,i:i+width] = rows[:,i:i+width] @ self.basis[:width,:width]
        history = dict(zip(self.columns, rows.T))
        if drive is not None:
            if not np.isfinite(drive).all():
                raise ArithmeticError("Invalid pump state")
            history["reach_m"], history["release_W"] = drive.T
        if eyes:
            if not np.isfinite(contact).all():
                raise ArithmeticError("Invalid tape state")
            history.update(zip(("tape_J", "slip_loss", "main_work", "backup_work",
                                "tape_N"), contact.T))
        if mount is not None:
            if not np.isfinite(support).all():
                raise ArithmeticError("Invalid hand or seat state")
            history.update(zip(("hand_N", "seat_N", "seat_J", "pull_W", "grip_W",
                                "cushion_W", "active_N", "seat_y_N", "lateral_W"), support.T))
        return history, states, tension
