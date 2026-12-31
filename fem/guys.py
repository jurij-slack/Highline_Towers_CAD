"""Static condensation of lumped-weight nonlinear guy trusses."""

import numpy as np

from .materials import Guy
from .rig import UP


class Guys:
    def __init__(self, cfg, records, initial):
        self.n = cfg["mesh"]["guy"]
        self.records = records
        self.anchor = np.array([a for _, _, a in records])
        self.options = [cfg["guy"] | cfg["guy_overrides"].get(k, {}) for k, _, _ in records]
        self.laws = [Guy(o["EA_N"], o["kg_m"]) for o in self.options]
        if self.n < 2 or any(
            o["preload_N"] < 0 or (o["anchor_N_m"] is not None and o["anchor_N_m"] <= 0)
            for o in self.options
        ):
            raise ValueError("Check guy mesh, preload or spring")
        self.flex = np.array(
            [0 if o["anchor_N_m"] is None else 1 / o["anchor_N_m"] for o in self.options]
        )
        self.EA = np.array([m.EA_N for m in self.laws])
        lengths = np.linalg.norm(self.anchor - initial, axis=1)
        self.rest = lengths / (
            1 + np.array([m.strain(o["preload_N"]) for m, o in zip(self.laws, self.options)])
        )
        self.mass = self.rest * np.array([m.kg_m for m in self.laws])
        self.weight = self.mass[:, None] * cfg["gravity_m_s2"] * UP
        self.t = (np.arange(self.n) + 0.5) / self.n - 0.5
        self.seed = None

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
        slack = (self.mass == 0) & (length <= self.rest)
        p[slack] = dx[slack]
        eye = np.eye(3)

        def response(p):
            F = p[:, None, :] + self.t[None, :, None] * self.weight[:, None, :]
            T = np.linalg.norm(F, axis=2)
            n = F / T[:, :, None]
            increments = (n + F / self.EA[:, None, None]) * self.rest[:, None, None] / self.n
            anchor_u = -(p + 0.5 * self.weight) * self.flex[:, None]
            error = increments.sum(1) - dx - anchor_u
            error[slack] = 0
            return error, n, T, increments, anchor_u

        for iteration in range(60):
            err, n, T, inc, ua = response(p)
            D = (eye - n[:, :, :, None] * n[:, :, None, :]) / T[:, :, None, None]
            flexibility = (D.mean(1) + eye / self.EA[:, None, None]) * self.rest[
                :, None, None
            ] + self.flex[:, None, None] * eye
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
        return p - 0.5 * self.weight, K, reports
