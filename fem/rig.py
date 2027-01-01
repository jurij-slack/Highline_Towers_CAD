"""Force-based, geometrically exact truss chains in the vertical span plane."""

import numpy as np
from scipy.optimize import root

from .materials import Library

UP = np.array([0.0, 0.0, 1.0])


def parallel(t, paths):
    """Common current length per unit section fraction for locked paths."""
    law, rest = next(iter(paths.values()))
    if len(paths) == 1:
        return rest * (1 + law.strain(t)[0]), {next(iter(paths)): t}
    # Bound trial elongation by the first domain endpoint of any path.
    upper = min(cut * (1 + mat.x[-1]) for mat, cut in paths.values())
    length = np.minimum(upper, rest * (1 + law.strain(np.minimum(t, law.y[-1]))[0]))
    for _ in range(20):
        forces, stiffness = [], 0.0
        for material, cut in paths.values():
            force, tangent, _ = material.evaluate(np.minimum(length / cut - 1, material.x[-1]))
            forces.append(force)
            stiffness += tangent / cut
        residual = sum(forces) - t
        if max(abs(residual)) < 1e-8:
            return length, dict(zip(paths, forces))
        if np.any((length >= upper) & (residual < -1e-8)):
            raise ValueError("Parallel load beyond tabulated range")
        length = np.minimum(upper, length - residual / stiffness)
    raise ArithmeticError("Parallel section inversion failed")


class Rig:
    def __init__(self, cfg):
        c = self.c = cfg["rig"]
        self.g, self.n = cfg["gravity_m_s2"], cfg["mesh"]["line"]
        if self.n < 2 or self.n % 2:
            raise ValueError("Even mesh required at fixed midpoint")
        if (
            min(self.g, c["pretension_N"], c["internal_m"], c["external_m"], c["centre_m"]) <= 0
            or min(c["walker_kg"], c["assembly_kg"], c["backup_extra"], *c["hardware_kg"].values())
            < 0
        ):
            raise ValueError("Check rig lengths, gravity, masses and pretension")
        lib = Library()
        b = self.bungee = lib.bungee(c["run"], c["assembly_kg"])
        limiter = lib.webbing(c["limiter"])
        self.end = {
            "rubber": (b, b.rest_m),
            "internal": (limiter, c["internal_m"]),
            "external": (limiter, c["external_m"]),
        }
        self.end_mass = c["assembly_kg"] + limiter.kg_m * c["external_m"]
        self.centre = {
            k: (lib.webbing(c["centre_" + k]), c["centre_m"]) for k in ("main", "backup")
        }
        self.centre_mass = c["centre_m"] * (
            sum(p.kg_m for p, _ in self.centre.values()) + sum(map(lib.density, c["sleeves"]))
        )
        self.main, self.backup = (lib.webbing(c["outer_" + k]) for k in ("main", "backup"))
        self.hardware = sum(c["hardware_kg"].values())

    def solve(self, ends, cut=None, seed=None, target=None, *, end_B=None):
        """Close all three chains. Missing cut selects the unloaded inverse problem."""
        a, b = np.asarray(ends)
        dx = b - a
        span = np.linalg.norm(dx[:2])
        along = (dx - dx[2] * UP) / span
        basis = np.array([along, UP])
        controlled = target is not None
        if controlled and (cut is None or target > self.bungee.y[-1]):
            raise ValueError("Fixed inventory and in-domain end target required")
        target = target if controlled else self.c["pretension_N"]
        walker = 0 if cut is None else self.c["walker_kg"]
        n, g = self.n, self.g
        fractions = (np.arange(n) + 0.5) / n
        middle = n // 2

        def evaluate(q, report=False):
            H, V, ha, va, hb, vb = q[:6]
            length = q[6] if cut is None else cut
            person = q[6] if controlled else walker
            extra = length * (1 + self.c["backup_extra"])
            if min(length, extra, H, ha, hb) <= 0 or H <= max(ha, hb):
                raise ValueError("Nonpositive chain length or horizontal tension")
            sections = {}
            weights = []
            mismatch = []
            start = np.zeros(2)
            v = V

            def chain(name, paths, mass, h, z, point=0.0):
                # z includes the left half element weight. The element force
                # changes by each intervening nodal weight, positive upward.
                vertical = z + g * (mass * fractions + point * (fractions > 0.5))
                t = np.hypot(h, vertical)
                sizes, forces = parallel(t, paths)
                increments = np.column_stack([np.full(n, h), vertical]) * (sizes / t / n)[:, None]
                if report:
                    pos = a + (start + np.vstack([np.zeros(2), increments.cumsum(0)])) @ basis
                    w = np.full(n + 1, mass / n)
                    w[[0, -1]] *= 0.5
                    w[middle] += point
                    weights.append((pos, w))
                    profiles = {}
                    for key, (law, rest) in paths.items():
                        e = sizes / rest - 1
                        profiles[key] = {
                            "rest_m": rest,
                            "strain": e,
                            "tension_N": forces[key],
                            "regime": law.regime(e).tolist(),
                        }
                    sections[name] = {
                        "nodes_m": pos,
                        "length_m": sizes.mean(),
                        "mass_kg": mass,
                        "paths": profiles,
                        "tension_N": t,
                    }
                return increments.sum(0), t

            def advance(delta, mass, hardware=False):
                nonlocal start, v
                start = start + delta
                v += g * mass
                if hardware:
                    v += g * self.hardware
                    if report:
                        weights.append(((a + start @ basis)[None, :], np.array([self.hardware])))

            def outer(side, h, z):
                m, mb = length * self.main.kg_m, extra * self.backup.kg_m
                d, _ = chain("outer_" + side, {"main": (self.main, length)}, m, H - h, v - z)
                other, _ = chain("loop_" + side, {"backup": (self.backup, extra)}, mb, h, z)
                mismatch.extend(other - d)
                advance(d, m + mb, side == "B")

            d, left = chain("end_A", self.end, self.end_mass, H, v)
            advance(d, self.end_mass, True)
            outer("A", ha, va)
            d, _ = chain("centre", self.centre, self.centre_mass, H, v, person)
            advance(d, self.centre_mass + person)
            outer("B", hb, vb)
            d, right = chain("end_B", self.end if end_B is None else end_B, self.end_mass, H, v)
            advance(d, self.end_mass)
            error = [*(start - [span, dx[2]]), *mismatch]
            if cut is None or controlled:
                error.append((left[0] - target) / 1000)
            if not report:
                return error
            pulls = np.array([[H, V], [-H, -v]]) @ basis
            centre = sections["centre"]["nodes_m"][middle]

            def sag(nodes):
                return a[2] + ((nodes - a) @ along) * dx[2] / span - nodes[..., 2]

            main_nodes = np.vstack(
                [s["nodes_m"] for k, s in sections.items() if not k.startswith("loop")]
            )
            nodal = np.zeros((5 * n + 1, 3))
            for key, idx in zip(
                ("end_A", "outer_A", "loop_A", "centre", "outer_B", "loop_B", "end_B"),
                (0, 1, 1, 2, 3, 3, 4),
            ):
                section = sections[key]
                nodes = section["nodes_m"]
                edge = np.diff(nodes, axis=0)
                force = sum(p["tension_N"] for p in section["paths"].values())
                f = edge * (force / np.linalg.norm(edge, axis=1))[:, None]
                residual = np.vstack([f, np.zeros(3)]) - np.vstack([np.zeros(3), f])
                residual[:, 2] -= g * section["mass_kg"] / n
                residual[[0, -1], 2] += 0.5 * g * section["mass_kg"] / n
                if key.startswith("loop"):
                    # Backup interior nodes are independent.
                    nodal[[idx * n, (idx + 1) * n]] += residual[[0, -1]]
                    section["interior_residual_N"] = abs(residual[1:-1]).max()
                else:
                    nodal[idx * n : (idx + 1) * n + 1] += residual
            nodal[[n, 4 * n], 2] -= self.hardware * g
            nodal[2 * n + middle, 2] -= g * person
            nodal[[0, -1]] -= pulls
            max_residual = max(
                abs(nodal).max(),
                sections["loop_A"]["interior_residual_N"],
                sections["loop_B"]["interior_residual_N"],
            )
            return {
                "nodal_residual_N": max_residual,
                "cut_m": length,
                "ends_m": np.array(ends),
                "pulls_N": pulls,
                "axial_N": [left[0], right[-1]],
                "sag_m": sag(centre),
                "max_sag_m": max(sag(main_nodes)),
                "sections": sections,
                "walker_kg": person,
                "mass_kg": sum(sum(w) for _, w in weights),
                "closure_m": max(abs(np.array(error[:6]))),
                "target_error_N": None if cut is not None and not controlled else left[0] - target,
            }, weights

        if seed is None:
            half = (np.linalg.norm(dx) - self.c["centre_m"]) / 2
            guess = half - self.bungee.rest_m * (1 + self.bungee.strain(target)[0])
            h = target + walker * g * 0.6
            slope = dx[2] / span
            w = self.backup.kg_m * guess * g
            loop = w / np.sqrt(24 * max(0.001, self.c["backup_extra"] - 0.003))
            seed = [
                h,
                slope * h - g * (walker + 10) / 2,
                loop,
                loop * (slope - walker * g / (2 * h)) - w / 2,
                loop,
                loop * (slope + walker * g / (2 * h)) - w / 2,
            ]
            if cut is None:
                seed.append(guess)
            if controlled:
                seed[0] = target
                seed.append(walker)
        result = root(evaluate, seed, tol=1e-11)
        data, weights = evaluate(result.x, True)
        data["evaluations"] = result.nfev
        if data["walker_kg"] < -1e-5:
            raise ValueError("Upward midpoint load required")
        if not np.max(abs(result.fun)) < 1e-9:
            raise ArithmeticError((result.message, result.fun))
        return data, weights, result.x
