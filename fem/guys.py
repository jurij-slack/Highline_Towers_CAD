"""Static condensation of lumped-weight nonlinear guy trusses."""

import numpy as np

from .materials import Guy, Library
from .rig import UP


class Guys:
    def __init__(self, cfg, records, initial, loops=None):
        self.n = cfg["mesh"]["guy"]
        self.records = records
        self.anchor = np.array([a for _, _, a in records])
        loops = loops or {}
        self.options = []
        self.laws = []
        self.curves = {}
        lib = None
        for key, _, _ in records:
            defaults = cfg["guy"]
            if key in loops:
                defaults = {"webbing_id": loops[key], "anchor_N_m": None} | cfg["intermediate"]
            o = defaults | cfg["guy_overrides"].get(key, {})
            if "webbing_id" in o:
                if lib is None:
                    lib = Library()
                wid = o["webbing_id"]
                if wid not in self.curves:
                    self.curves[wid] = (lib.webbing(wid), [])
                law, indices = self.curves[wid]
                indices.append(len(self.laws))
                o["kg_m"] = law.kg_m
            else:
                law = Guy(o["EA_N"], o["kg_m"])
            self.options.append(o)
            self.laws.append(law)
        if self.n < 2 or any(
            o["preload_N"] < 0 or (o["anchor_N_m"] is not None and o["anchor_N_m"] <= 0)
            for o in self.options
        ):
            raise ValueError("Check guy mesh, preload or spring")
        self.flex = np.array(
            [0 if o["anchor_N_m"] is None else 1 / o["anchor_N_m"] for o in self.options]
        )
        self.linear_compliance = np.array([1/m.EA_N if isinstance(m, Guy) else 0.
                                           for m in self.laws])[:, None]
        lengths = np.linalg.norm(self.anchor - initial, axis=1)
        nominal = np.array([o["preload_N"] for o in self.options], float)
        strain, _ = self.extension(nominal[:, None])
        self.rest = lengths / (1 + strain[:, 0])
        for i, o in enumerate(self.options):
            if "rest_m" in o:
                self.rest[i] = o["rest_m"]
        if not np.all(np.isfinite(self.rest) & (self.rest > 0)):
            raise ValueError("Invalid guy rest length")
        self.mass = self.rest * np.array([m.kg_m for m in self.laws])
        self.weight = self.mass[:, None] * cfg["gravity_m_s2"] * UP
        self.t = (np.arange(self.n) + 0.5) / self.n - 0.5
        self.seed = None

    def extension(self, tension):
        """Engineering strain and inverse tangent, grouped by material."""
        e = tension * self.linear_compliance
        de = np.broadcast_to(self.linear_compliance, e.shape).copy()
        for law, rows in self.curves.values():
            e[rows], _ = law.strain(tension[rows])
            de[rows] = 1 / law.pchip(e[rows], 1)
        return e, de

    def evaluate(self, heads):
        # p = force at middle material coordinate, oriented head to ground.
        # Integrate the inverse constitutive law and enforce endpoint closure.
        dx = self.anchor - heads
        if self.seed is None:
            self.seed = (
                dx
                / np.linalg.norm(dx, axis=1)[:, None]
                * np.maximum(50.0, [o["preload_N"] for o in self.options])[:, None]
            )
        p = self.seed.copy()
        # With no distributed load a slack strand has indeterminate shape.
        # Use a straight zero-force representative and zero endpoint stiffness.
        length = np.linalg.norm(dx, axis=1)
        slack = (self.weight[:, 2] == 0) & (length <= self.rest)
        p[slack] = dx[slack]
        eye = np.eye(3)

        def response(p):
            F = p[:, None, :] + self.t[None, :, None] * self.weight[:, None, :]
            T = np.linalg.norm(F, axis=2)
            n = F / T[:, :, None]
            e, de = self.extension(T)
            increments = n * (1 + e[:, :, None]) * self.rest[:, None, None] / self.n
            anchor_u = -(p + 0.5 * self.weight) * self.flex[:, None]
            error = increments.sum(1) - dx - anchor_u
            error[slack] = 0
            return error, n, T, increments, anchor_u, e, de

        for iteration in range(60):
            err, n, T, inc, ua, e, de = response(p)
            axial = n[:, :, :, None] * n[:, :, None, :]
            D = (eye - axial) * ((1+e)/T)[:, :, None, None] + axial * de[:, :, None, None]
            flexibility = D.mean(1) * self.rest[:, None, None] + self.flex[:, None, None] * eye
            K = np.linalg.inv(flexibility)
            norm = np.linalg.norm(err, axis=1)
            if max(norm) < 1e-11:
                break
            step = np.einsum("nij,nj->ni", K, err)
            for _ in range(30):
                bad = np.linalg.norm(response(p - step)[0], axis=1) > np.maximum(norm, 1e-12)
                if not bad.any():
                    break
                step[bad] *= 0.5
            p -= step
        else:
            raise ArithmeticError(("Guy closure failed", norm))
        p[slack] = 0
        K[slack] = 0
        ua[slack] = 0
        T[slack] = 0
        inc[slack] = dx[slack, None, :] / self.n
        self.seed = np.where(slack[:, None], dx, p)
        reports = {}
        for i, (name, _, _) in enumerate(self.records):
            nodes = np.vstack([heads[i], heads[i] + inc[i].cumsum(0)])
            length = np.linalg.norm(inc[i], axis=1).sum()
            reports[name] = {
                "nodes_m": nodes,
                "rest_m": self.rest[i],
                "mass_kg": self.mass[i],
                "elongation_m": length - self.rest[i],
                "tension_N": T[i],
                "anchor_reaction_N": p[i] + 0.5 * self.weight[i],
                "anchor_u_m": ua[i],
                "head_pull_N": p[i] - 0.5 * self.weight[i],
                "closure_m": norm[i],
                "iterations": iteration + 1,
                "slack": bool(slack[i]),
            }
        for law, rows in self.curves.values():
            for i in rows:
                reports[self.records[i][0]]["regime"] = law.regime(np.zeros(self.n) if slack[i] else e[i]).tolist()
        return p - 0.5 * self.weight, K, reports
