"""Objective two-node spatial beams for round tubes, small elastic strains."""

import numpy as np
from scipy.spatial.transform import Rotation


def spin(v):
    """Matrices for cross product with v."""
    return np.cross(v[..., None, :], np.eye(3)).swapaxes(-1, -2)


def rotate(r):
    return Rotation.from_rotvec(r.reshape(-1, 3)).as_matrix().reshape(*r.shape[:-1], 3, 3)


def dot(a, b):
    return (a * b).sum(-1)


class Beams:
    def __init__(self, vector, aluminium, area, inertia, polar, radius):
        self.L = np.linalg.norm(vector, axis=1)
        self.n = vector / self.L[:, None]
        self.area, self.I, self.J, self.radius = area, inertia, polar, radius
        self.axial = aluminium.E_Pa * area / self.L
        self.bend = 2 * aluminium.E_Pa * inertia / self.L
        self.twist = aluminium.G_Pa * polar / self.L
        self.mass = aluminium.density_kg_m3 * area * self.L
        # Any right-handed transverse pair for the circular sections.
        u = np.cross(self.n, np.eye(3)[np.argmin(abs(self.n), axis=1)])
        self.u = u / np.linalg.norm(u, axis=1)[:, None]
        self.v = np.cross(self.n, self.u)

    def forces(self, delta, R):
        """Energy gradient in spatial translation and incremental rotation."""
        l = np.linalg.norm(delta, axis=1)
        n = delta / l[:, None]
        d, u, v = (np.einsum("neij,nj->nei", R, x) for x in (self.n, self.u, self.v))
        diff = d - n[:, None, :]
        M = self.bend[:, None, None] * np.cross(d, 2 * diff + diff[:, ::-1])
        sine = 0.5 * (dot(v[:, 0], u[:, 1]) - dot(u[:, 0], v[:, 1]))
        torque = (0.5 * self.twist * sine)[:, None] * (
            np.cross(v[:, 0], u[:, 1]) - np.cross(u[:, 0], v[:, 1])
        )
        M[:, 0] += torque
        M[:, 1] -= torque
        N = self.axial * (l - self.L)
        f = N[:, None] * n + np.cross(n, M.sum(1)) / l[:, None]
        return np.column_stack([-f, M[:, 0], f, M[:, 1]])

    def tangent(self, delta, R):
        # Linearize only nine independent increments. Translations enter
        # through the chord difference. Spatial rotation increments act left.
        K = np.empty((len(delta), 12, 12))
        h = 2e-6
        for j, e in enumerate(h * np.eye(3)):
            K[:, :, 6 + j] = (self.forces(delta + e, R) - self.forces(delta - e, R)) / (2 * h)
            Q = rotate(e)
            for i in range(2):
                plus, minus = R.copy(), R.copy()
                plus[:, i] = Q @ R[:, i]
                minus[:, i] = Q.T @ R[:, i]
                K[:, :, 6 * i + 3 + j] = (self.forces(delta, plus) - self.forces(delta, minus)) / (
                    2 * h
                )
        K[:, :, :3] = -K[:, :, 6:9]
        return K

    def recover(self, delta, forces):
        n = delta / np.linalg.norm(delta, axis=1)[:, None]
        N = dot(forces[:, 6:9], n)
        M = forces.reshape(-1, 2, 6)[:, :, 3:]
        T = dot(M, n[:, None, :])
        bending = M - T[:, :, None] * n[:, None, :]
        sigma = (abs(N) / self.area)[:, None] + np.linalg.norm(bending, axis=2) * (
            self.radius / self.I
        )[:, None]
        tau = T * (self.radius / self.J)[:, None]
        return N, bending, T, np.hypot(sigma, np.sqrt(3) * tau)
