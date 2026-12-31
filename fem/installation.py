"""Sparse incremental equilibrium on the resolved installation graph."""

import csv
import itertools
from hashlib import sha256

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial.transform import Rotation

from .beam import Beams, rotate, spin
from .foundation import Foot, Walls
from .guys import Guys
from .materials import ROOT, Aluminium, read
from .rig import UP, Rig


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def snapshot(cfg):
    geo = read(cfg["installation"] + "/resolved_geometry.json")
    if sha256((ROOT / geo["source"]).read_bytes()).hexdigest() != geo["configuration_sha256"]:
        raise ValueError("Stale installation export")
    return geo


def endpoints(line):
    return np.array([line["start_mm"], line["end_mm"]]) / 1000


def transform(r):
    """Rigid offset map from master spatial increment to end increment."""
    T = np.broadcast_to(np.eye(6), (*r.shape[:-1], 6, 6)).copy()
    T[..., :3, 3:] = -spin(r)
    return T


def balance(weights, supports, g):
    """External wrench about the local site origin in the current geometry."""
    F, M = np.zeros(3), np.zeros(3)
    for xyz, mass in weights:
        w = -g * mass[:, None] * UP
        F += w.sum(0)
        M += np.cross(xyz, w).sum(0)
    for xyz, f, m in supports:
        F += f
        M += np.cross(xyz, f) + m
    return {"force_N": F, "moment_Nm": M}


class Installation:
    def __init__(self, cfg):
        geo = self.geo = snapshot(cfg)
        directory = ROOT / cfg["installation"]
        nodes = rows(directory / "structural_nodes.csv")
        elements = rows(directory / "structural_elements.csv")
        sections = {s["section_id"]: s for s in rows(ROOT / "models/exports/cross_sections.csv")}
        materials = read("models/config/materials.json")
        xyz = {r["node_id"]: np.array([float(r[k + "_mm"]) for k in "xyz"]) / 1000 for r in nodes}
        names = {r["legacy_references"]: r["node_id"] for r in nodes}
        heads = [names[k + "_Plate_Reference"] for k in "AB"]
        slaves = {
            e["start_node"]: e["end_node"]
            for e in elements
            if e["element_type"] == "rigid_link" and e["end_node"] in heads
        }
        if len(slaves) != 8:
            raise ValueError("Expected four plate-to-chord links per tower")
        self.feet = {}
        self.walls = {}
        self.plate = geo["configuration"].get("bottom_plate")
        self.bottom_mass = self.plate["mass_kg"] if self.plate else 0.0
        for k in "AB":
            if cfg["bases"][k] == "recessed":
                if self.plate is None:
                    raise ValueError("Recessed support needs bottom plate geometry")
                for j in range(1, 5):
                    slaves[names[f"{k}_Base_Chord_{j}"]] = names[k + "_Base_Centre"]
        self.ids, self.records, pairs, offsets, props = {}, [], [], [], []

        def index(key):
            return self.ids.setdefault(key, len(self.ids))

        self.head = np.array([index(k) for k in heads])
        count = cfg["mesh"]["beam"]
        if not isinstance(count, int) or count < 1:
            raise ValueError("Positive beam subdivision required")
        for e in elements:
            if e["element_type"] == "rigid_link":
                continue
            if (
                e["element_type"] != "beam"
                or "6082" not in materials[e["material_id"]]["description"]
            ):
                raise ValueError(e["element_id"])
            s = sections[e["cross_section_id"]]
            assert s["Iy_mm4"] == s["Iz_mm4"]
            a, b = e["start_node"], e["end_node"]
            if (
                abs(np.linalg.norm(xyz[b] - xyz[a]) * 1000 - float(e["geometric_length_mm"]))
                > 0.001
            ):
                raise ValueError("Inconsistent beam and node snapshots")
            keys = [a]
            for j in range(1, count):
                key = e["element_id"] + f"#{j}"
                xyz[key] = xyz[a] + (xyz[b] - xyz[a]) * j / count
                keys.append(key)
            keys.append(b)
            for j, ends in enumerate(itertools.pairwise(keys)):
                masters = [slaves.get(k, k) for k in ends]
                pairs.append([index(k) for k in masters])
                offsets.append([xyz[k] - xyz[m] for k, m in zip(ends, masters)])
                props.append(
                    [
                        float(s["area_mm2"]) * 1e-6,
                        float(s["Iy_mm4"]) * 1e-12,
                        float(s["J_mm4"]) * 1e-12,
                        float(s["outside_diameter_mm"]) * 0.0005,
                    ]
                )
                self.records.append((e, j, ends))
        self.X = np.array([xyz[k] for k in self.ids])
        self.u = np.zeros_like(self.X)
        self.R = np.tile(np.eye(3), (len(self.X), 1, 1))
        self.pair, self.offset = np.array(pairs), np.array(offsets)
        self.dofs = (self.pair[:, :, None] * 6 + np.arange(6)).reshape(-1, 12)
        self.X0 = self.X[self.pair] + self.offset
        self.delta = self.X0[:, 1] - self.X0[:, 0]
        al = Aluminium(**cfg["aluminium"])
        self.beams = Beams(self.delta, al, *np.array(props).T)
        self.g = cfg["gravity_m_s2"]
        self.legs, self.base = {}, {}
        locked = np.zeros((len(self.X), 6), bool)
        for k in "AB":
            self.base[k] = xyz[names[k + "_Base_Centre"]]
            if cfg["bases"][k] == "recessed":
                self.legs[k] = [self.ids[names[k + "_Base_Centre"]]]
                tower = next(t for t in geo["configuration"]["towers"] if t["id"] == k)
                foot = self.feet[k] = Foot(
                    self.plate, cfg["foundation"], np.deg2rad(tower["rotation_deg"])
                )
                depth = geo["terrain_z_mm"][k] / 1000 - self.base[k][2]
                self.walls[k] = Walls(self, k, foot, depth)
                continue
            legs = self.legs[k] = [self.ids[names[f"{k}_Base_Chord_{j}"]] for j in range(1, 5)]
            locked[legs, : {"pin_each": 3, "fixed": 6}[cfg["bases"][k]]] = True
        self.free = ~locked.ravel()
        plate = read("models/config/geometry.json")["plate"]
        x, y, z = np.array(plate["size_mm"]) / 1000
        self.plate_mass = (
            al.plate_density_kg_m3
            * z
            * (x * y - len(plate["holes_mm"]) * np.pi * (plate["hole_diameter_mm"] / 2000) ** 2)
        )
        self.cg = np.array([0.0, 0.0, -z / 2])
        self.rig = Rig(cfg)
        self.ends = endpoints(geo["lines"]["AB"])
        self.line_arm = self.ends - self.X[self.head]
        gs = geo["configuration"]["guy_lines"]
        upper = [s for s in gs if "loop" not in s]
        if len(upper) != 12 or len({s["anchor_id"] for s in upper}) != 12:
            raise ValueError("Expected twelve upper guys")
        if not cfg.get("intermediate", {}).get("enabled", True):
            gs = upper
        self.connections = {s["id"]: s for s in gs}
        if set(cfg["guy_overrides"]) - self.connections.keys():
            raise ValueError("Unknown guy override")
        loops, records, nodes, arms = {}, [], [], []
        for s in gs:
            key, k = s["id"], s["tower_id"]
            start, end = endpoints(geo["lines"][key])
            if "loop" in s:
                assoc = geo["structural_associations"][k][s["attachment_id"]]
                node = self.ids[assoc["mechanical_association"]]
                if not np.allclose(self.X[node], start, rtol=0, atol=1e-9):
                    raise ValueError("Loop must act directly at a chord node")
                loops[key] = s["loop"]["webbing_id"]
            else:
                node = self.head["AB".index(k)]
            nodes.append(node)
            arms.append(start - self.X[node] if key not in loops else np.zeros(3))
            records.append((key, k, end))
        self.gh = np.array(nodes)
        self.guy_arm = np.array(arms)
        self.guys = Guys(cfg, records, self.X[self.gh] + self.guy_arm, loops)
        shared = {s["anchor_id"] for s in gs if "loop" in s}
        for s, o in zip(gs, self.guys.options):
            if s["anchor_id"] in shared and o["anchor_N_m"] is not None:
                raise ValueError("Shared anchors require fixed ground positions")
        self.cut = None
        self.last_line = None

    def solve(self, case, *, prescribed=None, target=None):
        history, seed = [], None
        if target is not None and self.last_line is not None:
            seed = self.last_line
        if case == 3 and self.cut is None:
            raise ValueError("LC2 inventory required")
        for _ in range(55):
            X = self.X + self.u
            R = self.R[self.pair]
            r = np.einsum("neij,nej->nei", R, self.offset)
            du = self.u[self.pair] + r - self.offset
            delta = self.delta + du[:, 1] - du[:, 0]
            forces = self.beams.forces(delta, R)
            load = forces.reshape(-1, 2, 6).copy()
            load[:, :, 2] += self.beams.mass[:, None] * self.g / 2
            resid = np.zeros((len(X), 6))
            correction = np.zeros((len(X), 6, 6))

            def accumulate(indices, arm, f, m=0.0, K=None, resid=resid, correction=correction):
                # Include force transport and its geometric tangent.
                np.add.at(resid[:, :3], indices, f)
                np.add.at(resid[:, 3:], indices, np.cross(arm, f) + m)
                np.add.at(correction[:, 3:, 3:], indices, spin(f) @ spin(arm))
                if K is not None:
                    T = transform(arm)[:, :3]
                    np.add.at(correction, indices, T.transpose(0, 2, 1) @ K @ T)

            accumulate(self.pair, r, load[:, :, :3], load[:, :, 3:])
            cg = self.R[self.head] @ self.cg
            accumulate(self.head, cg, np.tile(self.plate_mass * self.g * UP, (2, 1)))
            contact, states, wall_K = {}, {}, []
            for k, legs in self.legs.items():
                resid[legs, 2] += self.g * self.bottom_mass / len(legs)
                if k in self.feet:
                    j = legs[0]
                    wrench, tangent, info, states[k] = self.feet[k].evaluate(self.u[j], self.R[j])
                    resid[j] += wrench
                    correction[j] += tangent
                    Ks, side = self.walls[k].evaluate(self, resid, correction)
                    wall_K.append(Ks)
                    info.update(side)
                    info["reaction_N"] = -wrench[:3] + info["side_force_N"]
                    info["moment_Nm"] = (
                        -wrench[3:] - np.cross(self.u[j], wrench[:3]) + info["side_moment_Nm"]
                    )
                    contact[k] = info
            guys, line, weights = {}, None, []
            applied = []
            if case >= 1:
                ga = np.einsum("nij,nj->ni", self.R[self.gh], self.guy_arm)
                pull, K, guys = self.guys.evaluate(X[self.gh] + ga)
                accumulate(self.gh, ga, -pull, K=K)
            if prescribed is not None:
                la = np.einsum("nij,nj->ni", self.R[self.head], self.line_arm)
                ends = X[self.head] + la
                axis = ends[1] - ends[0]
                axis /= np.linalg.norm(axis)
                # Chord-following component plus equal downward end loads.
                vertical = prescribed["vertical_fraction"]
                along = prescribed["force_N"] * np.sqrt(1 - vertical**2) * axis
                pulls = np.array([along, -along]) - UP * prescribed["force_N"] * vertical
                accumulate(self.head, la, -pulls)
                applied = [(p, f, 0.0) for p, f in zip(ends, pulls)]
            elif case >= 2:
                la = np.einsum("nij,nj->ni", self.R[self.head], self.line_arm)
                line, weights, seed = self.rig.solve(
                    X[self.head] + la, self.cut if case == 3 else None, seed, target=target
                )
                accumulate(self.head, la, -line["pulls_N"])
            free = resid.ravel()[self.free]
            history.append(float(np.max(abs(free))))
            if not np.isfinite(history[-1]) or np.max(abs(self.u)) > 2:
                raise ArithmeticError("Divergent frame or loss of restraint")
            if history[-1] < 1e-5:
                break
            K = self.beams.tangent(delta, R)
            T = np.zeros_like(K)
            T[:, :6, :6], T[:, 6:, 6:] = transform(r[:, 0]), transform(r[:, 1])
            K = T.transpose(0, 2, 1) @ K @ T
            dofs = self.dofs
            I, J = np.broadcast_arrays(dofs[:, :, None], dofs[:, None, :])
            A = coo_matrix((K.ravel(), (I.ravel(), J.ravel())), shape=(resid.size,) * 2).tocsr()
            for ks in wall_K:
                A += ks
            ii, jj, kk = correction.nonzero()
            A += coo_matrix(
                (correction[ii, jj, kk], (6 * ii + jj, 6 * ii + kk)), shape=A.shape
            ).tocsr()
            step = np.zeros_like(resid)
            step.ravel()[self.free] = spsolve(A[self.free][:, self.free], -free)
            self.u += step[:, :3]
            self.R = rotate(step[:, 3:]) @ self.R
        else:
            raise ArithmeticError(("Frame solve failed", history))
        if line:
            self.last_line = np.r_[seed[:6], line["walker_kg"]]
        if case == 2 and line:
            self.cut = line["cut_m"]
        weights.extend(
            [
                (X[self.head] + cg, np.full(2, self.plate_mass)),
                ((self.X0 + du).reshape(-1, 3), np.repeat(self.beams.mass / 2, 2)),
            ]
        )
        supports = list(applied)
        if self.bottom_mass:
            weights.append(
                (
                    np.array([X[legs].mean(0) for legs in self.legs.values()]),
                    np.full(2, self.bottom_mass),
                )
            )
        anchors = {}
        for i, (key, guy) in enumerate(guys.items()):
            spec = self.connections[key]
            aid = spec["anchor_id"]
            guy["attachment_u_m"] = self.u[self.gh[i]] + ga[i] - self.guy_arm[i]
            guy["anchor_id"] = aid
            guy["level"] = "intermediate" if "loop" in spec else "upper"
            anchors.setdefault(aid, np.zeros(3))
            anchors[aid] += guy["anchor_reaction_N"]
            nodes = guy["nodes_m"]
            weights.append(
                (
                    nodes,
                    np.r_[0.5, np.ones(len(nodes) - 2), 0.5] * guy["mass_kg"] / (len(nodes) - 1),
                )
            )
            supports.append((nodes[-1], guy["anchor_reaction_N"], 0.0))
        towers, members = self.recover(delta, forces, du)
        for i, k in enumerate("AB"):
            legs = self.legs[k]
            f = resid[legs, :3].sum(0)
            m = (resid[legs, 3:] + np.cross(X[legs] - self.base[k], resid[legs, :3])).sum(0)
            if k in contact:
                f, m = contact[k]["reaction_N"], contact[k]["moment_Nm"]
                contact[k]["local_force_residual_N"] = resid[legs[0], :3]
                contact[k]["local_moment_residual_Nm"] = resid[legs[0], 3:]
            supports.append((self.base[k], f, m))
            towers[k].update(
                base_m=self.base[k],
                base_force_N=f,
                base_moment_Nm=m,
                head_u_m=self.u[self.head[i]].copy(),
                head_m=X[self.head[i]],
                rotation_rad=Rotation.from_matrix(self.R[self.head[i]]).as_rotvec(),
                AB_u_m=self.u[self.head[i]] + (self.R[self.head[i]] - np.eye(3)) @ self.line_arm[i],
            )
        check = balance(weights, supports, self.g)
        if (
            np.max(abs(check["force_N"])) > 1e-4
            or np.max(abs(check["moment_Nm"])) > 0.02
            or (line and line["nodal_residual_N"] > 1e-5)
            or any(t["contact_residual_Pa"] > 1e-5 for t in contact.values())
        ):
            raise ArithmeticError(("Equilibrium check failed", check))
        for k, state in states.items():
            self.feet[k].commit(state)
        return {
            "contact": contact,
            "applied": applied,
            "towers": towers,
            "guys": guys,
            "anchor_reactions_N": anchors,
            "line": line,
            "balance": check,
            "free_residual_history": history,
            "total_kg": sum(sum(m) for _, m in weights),
        }, members

    def recover(self, delta, forces, du):
        N, M, T, vm = self.beams.recover(delta, forces)
        towers, members = {}, []
        # Signed normal stress on a fixed material generator of the tube.
        # Spatial fibre direction follows each end section.
        radial = np.einsum("neij,nj->nei", self.R[self.pair], self.beams.u)
        axis = np.einsum("neij,nj->nei", self.R[self.pair], self.beams.n)
        normal = N / self.beams.area
        bend = (
            (np.cross(M, radial) * axis).sum(2)
            * np.array([-1.0, 1.0])
            * (self.beams.radius / self.beams.I)[:, None]
        )
        for i, (e, j, ends) in enumerate(self.records):
            kind = (
                "chord"
                if "_Chord_" in e["element_id"]
                else ("diagonal" if "Diagonal" in e["element_id"] else "end_brace")
            )
            k = e["tower_id"]
            towers.setdefault(k, {})
            members.append(
                {
                    "tower": k,
                    "element": e["element_id"],
                    "member": e["member_id"],
                    "part": j,
                    "kind": kind,
                    "section": e["cross_section_id"],
                    "nodes": ends,
                    "reference_m": self.X0[i],
                    "u_m": du[i],
                    "axial_N": N[i],
                    "axial_Pa": normal[i],
                    "fibre_bending_Pa": bend[i],
                    "fibre_normal_Pa": normal[i] + bend[i],
                    "end_forces_N": forces[i].reshape(2, 6)[:, :3],
                    "bending_Nm": M[i],
                    "torsion_Nm": T[i],
                    "vm_Pa": vm[i],
                }
            )
        for k, tower in towers.items():
            group = [m for m in members if m["tower"] == k]
            tower["cuts"] = section_cuts(
                group,
                self.base[k],
                forces,
                np.array([e["tower_id"] == k for e, _, _ in self.records]),
            )
            worst = max(group, key=lambda m: max(m["vm_Pa"]))
            end = np.argmax(worst["vm_Pa"])
            tower["peak"] = {
                "vm_Pa": worst["vm_Pa"][end],
                "element": worst["element"],
                "node": worst["nodes"][end],
                "xyz_m": (worst["reference_m"] + worst["u_m"])[end],
            }
            for kind in ("chord", "diagonal", "end_brace"):
                values = [m["axial_N"] for m in group if m["kind"] == kind]
                tower[kind + "_range_N"] = [min(values), max(values)]
            tower["member_bending_max_Nm"] = max(
                np.linalg.norm(m["bending_Nm"], axis=1).max() for m in group
            )
        return towers, members


def section_cuts(group, base, forces, mask):
    """Resultants exerted on upper portion at each half panel, spatial axes."""
    X0 = np.array([m["reference_m"] for m in group])
    X = X0 + np.array([m["u_m"] for m in group])
    z = X0[:, :, 2] - base[2]
    levels = np.unique(np.round(z, 8))
    chords = np.array([m["kind"] == "chord" for m in group])
    wrenches = forces[mask].reshape(-1, 2, 6)
    cuts = []
    for h in (levels[1:] + levels[:-1]) / 2:
        i = np.where((z.min(1) < h) & (z.max(1) > h))[0]
        upper = z[i].argmax(1)
        ratio = (h - z[i, 0]) / (z[i, 1] - z[i, 0])
        centre = (X[i, 0] + ratio[:, None] * (X[i, 1] - X[i, 0]))[chords[i]].mean(0)
        f = -wrenches[i, upper, :3]
        m = -wrenches[i, upper, 3:] + np.cross(X[i, upper] - centre, f)
        cuts.append({"height_m": h, "centre_m": centre, "force_N": f.sum(0), "moment_Nm": m.sum(0)})
    return cuts
