"""Distributed unilateral springs and displacement-history Coulomb contact."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.spatial.transform import Rotation

from .beam import rotate, spin


class Foot:
    def __init__(self, plate, soil, yaw=0.0):
        self.soil = soil
        self.Q = rotate(np.array([0.0, 0.0, yaw]))
        self.width = plate["width_mm"] / 1000
        self.thickness = plate["plate_mm"] / 1000
        n = soil["cells"]
        if (
            n < 2
            or soil["depth_cells"] < 1
            or min(soil["mu"], soil["gap_m"], soil["lateral_N_m3"]) < 0
            or min(soil["normal_N_m3"], soil["tangent_N_m3"], soil["effective_width_m"]) <= 0
        ):
            raise ValueError("Invalid soil/contact properties")
        self.area = (self.width / n) ** 2
        # Square bearing footprint. Rounded corner area neglected.
        s = self.width * ((np.arange(n) + 0.5) / n - 0.5)
        self.points = (
            np.column_stack(
                [np.array(np.meshgrid(s, s)).reshape(2, -1).T, np.full(n * n, -self.thickness)]
            )
            @ self.Q.T
        )
        self.ref = np.zeros((n * n, 2))
        self.distance = np.zeros(n * n)
        self.last_gap = np.zeros(n * n)

    def evaluate(self, u, R):
        """Return resisting wrench, spatial tangent and trial state. No history updates."""
        arm = self.points @ R.T
        d = u + arm - self.points
        kn = self.soil["normal_N_m3"]
        kt = self.soil["tangent_N_m3"]
        mu = self.soil["mu"]
        z = d[:, 2]
        p = kn * np.maximum(-z, 0.0)
        # On reclosure interpolate the first touch within the displacement
        # increment. Free tangential motion during flight cannot generate slip.
        landing = (self.last_gap > 0) & (z < 0)
        ref = self.ref.copy()
        through = self.last_gap[landing] - z[landing]
        alpha = self.last_gap[landing] / through
        travel = d[landing, :2] - ref[landing]
        ref[landing] += alpha[:, None] * travel
        trial = kt * (d[:, :2] - ref)
        mag = np.linalg.norm(trial, axis=1)
        direction = trial / np.maximum(mag, 1e-30)[:, None]
        limit = mu * p
        slide = mag > limit
        shear = np.where(slide[:, None], direction * limit[:, None], trial)
        f = self.area * np.column_stack([shear, -p])
        # Semismooth active-set tangent. Use the closed derivative on first touch.
        D = np.zeros((len(z), 3, 3))
        D[:, 2, 2] = kn
        D[:, :2, :2] = kt * np.eye(2)
        D[slide, :2, :2] = (kt * limit[slide] / mag[slide])[:, None, None] * (
            np.eye(2) - direction[slide, :, None] * direction[slide, None, :]
        )
        D[slide, :2, 2] = -mu * kn * direction[slide]
        # Derivative of the elastic trial motion after interpolated touch.
        D[landing, :2, 2] -= (
            np.einsum("nij,nj->ni", D[landing, :2, :2], travel) * (alpha / through)[:, None]
        )
        D[landing, :2, :2] *= (1 - alpha)[:, None, None]
        D[z > 0] = 0
        if not mu:
            D[:, :2] = 0
        B = np.concatenate((np.broadcast_to(np.eye(3), D.shape), -spin(arm)), axis=2)
        K = self.area * (B.transpose(0, 2, 1) @ D @ B).sum(0)
        K[3:, 3:] += (spin(f) @ spin(arm)).sum(0)
        wrench = np.r_[f.sum(0), np.cross(arm, f).sum(0)]
        new_ref = d[:, :2] - shear / kt
        slip = np.where((p > 0) & slide, np.linalg.norm(new_ref - ref, axis=1), 0)
        distance = self.distance + slip
        # Contact centre in initial plate coordinates. Corner extrema from the plane.
        cop = (p @ self.points @ self.Q)[:2] / p.sum() if p.sum() else None
        edges = (R @ self.Q)[2, :2]
        edge_z = u[2] + self.thickness * (1 - R[2, 2]) + self.width / 2 * abs(edges).sum()
        residual = max(
            np.max(abs(p - kn * np.maximum(-z, 0))),
            np.max(np.maximum(0, np.linalg.norm(shear, axis=1) - limit)),
            np.max(abs(np.minimum(p, kn * z + p))),
        )
        info = {
            "pressure_Pa": p.reshape((self.soil["cells"], -1)),
            "area_m2": self.area * (p > 0).sum(),
            "cop_local_m": cop,
            "max_uplift_m": max(0.0, edge_z),
            "rotation_rad": Rotation.from_matrix(R).as_rotvec(),
            "u_m": u.copy(),
            "friction_N": -wrench[:2],
            "normal_N": -wrench[2],
            "peak_Pa": p.max(),
            "sliding_area_m2": self.area * ((p > 0) & slide).sum(),
            "max_slip_m": distance.max(),
            "increment_slip_m": slip.max(),
            "slip_distance_m": distance.reshape(p.shape[0] // self.soil["cells"], -1),
            "shear_Pa": -shear.reshape(self.soil["cells"], -1, 2),
            "contact_residual_Pa": residual,
            "separated": bool(not np.any(p > 0)),
            "active_changes": int(np.count_nonzero((p > 0) != (self.last_gap < 0))),
        }
        return wrench, K, info, (new_ref, distance, z.copy())

    def commit(self, state):
        self.ref, self.distance, self.last_gap = state


class Walls:
    """Normal forces at depth samples along the four actual chord centrelines."""

    def __init__(self, model, key, foot, depth):
        s = foot.soil
        self.gap = s["gap_m"]
        n = s["depth_cells"]
        self.scale = s["lateral_N_m3"] * s["effective_width_m"] * depth / n
        self.origin = model.base[key]
        # Map each sample to the two adjacent chord nodes, one of which
        # may be a slave of the foot master. Force interpolation is adjoint.
        heights = (np.arange(n) + 0.5) * depth / n
        pairs = []
        offsets = []
        factors = []
        normals = []
        for corner in range(1, 5):
            idx = [
                i
                for i, (e, _, _) in enumerate(model.records)
                if e["tower_id"] == key and e["member_id"].endswith("_Chord_" + str(corner))
            ]
            for h in heights:
                i = next(
                    i
                    for i in idx
                    if model.X0[i, 0, 2] - self.origin[2] <= h < model.X0[i, 1, 2] - self.origin[2]
                )
                a, b = model.X0[i] - self.origin
                t = (h - a[2]) / (b[2] - a[2])
                xy = (a @ foot.Q)[:2]
                for j in (0, 1):
                    pairs.append(model.pair[i])
                    factors.append([1 - t, t])
                    offsets.append(model.offset[i])
                    normals.append(np.sign(xy[j]) * foot.Q[:, j])
        self.pair = np.array(pairs)
        self.weights = np.array(factors)
        self.offset = np.array(offsets)
        self.normal = np.array(normals)
        self.reference = model.X[self.pair] + self.offset
        self.dofs = (self.pair[:, :, None] * 6 + np.arange(6)).reshape(-1, 12)

    def evaluate(self, model, resid, correction):
        r = np.einsum("neij,nej->nei", model.R[self.pair], self.offset)
        displacement = model.u[self.pair] + r - self.offset
        dx = np.einsum("ne,nej->nj", self.weights, displacement)
        closure = (dx * self.normal).sum(1) - self.gap
        active = closure > 0
        f = self.scale * np.maximum(closure, 0)[:, None] * self.normal
        pos = dx + np.einsum("ne,nej->nj", self.weights, self.reference)
        forces = f[:, None, :] * self.weights[:, :, None]
        np.add.at(resid[:, :3], self.pair, forces)
        np.add.at(resid[:, 3:], self.pair, np.cross(r, forces))
        np.add.at(correction[:, 3:, 3:], self.pair, spin(forces) @ spin(r))
        normal = self.weights[:, :, None] * self.normal[:, None, :]
        B = np.concatenate([normal, np.cross(r, normal)], axis=2).reshape(-1, 12)[active]
        ids = self.dofs[active]
        ii, jj = np.broadcast_arrays(ids[:, :, None], ids[:, None, :])
        K = coo_matrix(
            ((self.scale * B[:, :, None] * B[:, None, :]).ravel(), (ii.ravel(), jj.ravel())),
            shape=(resid.size,) * 2,
        )
        data = {
            "side_force_N": -f.sum(0),
            "side_moment_Nm": -np.cross(pos - self.origin, f).sum(0),
            "side_active": int(active.sum()),
            "side_max_closure_m": max(0.0, closure.max()),
            "side_samples_N": -f,
            "side_positions_m": pos,
        }
        return K, data
