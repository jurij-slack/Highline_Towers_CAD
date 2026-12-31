"""Prescribed deformation, load recovery and assembled equilibrium checks."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from .beam import rotate
from .foundation import Foot
from .installation import Installation, endpoints, snapshot
from .study import configurations


class Contact(unittest.TestCase):
    def setUp(self):
        self.cfg = configurations()["g600_400"][0]
        self.plate = snapshot(self.cfg)["configuration"]["bottom_plate"]
        self.s = self.cfg["foundation"]
        self.foot = Foot(self.plate, self.s)
        self.w = 0.31
        self.kn = self.s["normal_N_m3"]

    def test_vertical(self):
        for load in (1.0, 500.0, 24000.0):
            settlement = load / (self.w**2 * self.kn)
            f, K, d, _ = self.foot.evaluate([0, 0, -settlement], np.eye(3))
            assert_allclose(-f, [0, 0, load, 0, 0, 0], atol=1e-8)
            assert_allclose(d["pressure_Pa"], load / self.w**2)
            self.assertAlmostEqual(K[2, 2], self.w**2 * self.kn, places=5)
            assert_allclose(d["cop_local_m"], 0, atol=1e-14)

    def test_eccentric_compression(self):
        # Linear pressure p=kn*(s + x*sin(theta)), exact discrete moment.
        w = self.w
        theta = 0.001
        R = rotate(np.array([0.0, theta, 0.0]))
        foot = Foot(self.plate, self.s | {"mu": 0.0})
        s = 0.0005
        u = np.array([0.0, 0.0, -s - 0.005 * (1 - np.cos(theta))])
        f, _, d, _ = foot.evaluate(u, R)
        e = w * w / 12 * (1 - 1 / self.s["cells"] ** 2) * np.sin(theta) / s
        N = self.kn * s * w * w
        assert_allclose(d["cop_local_m"], [e, 0], atol=1e-13)
        assert_allclose(
            f, [0, 0, -N, 0, N * (e * np.cos(theta) - 0.005 * np.sin(theta)), 0], atol=1e-8
        )

    def test_rocking_partial_uplift_convergence(self):
        # A triangular half-width compression block gives e = width/3.
        errors = []
        for n in (6, 12, 24, 48):
            foot = Foot(self.plate, self.s | {"cells": n, "mu": 0})
            for sign in (-1, 1):
                a = sign * 0.004
                R = rotate(np.array([0.0, a, 0.0]))
                _, _, d, _ = foot.evaluate([0.0, 0.0, -0.005 * (1 - np.cos(a))], R)
                self.assertAlmostEqual(d["area_m2"], self.w**2 / 2)
                self.assertAlmostEqual(d["normal_N"], self.kn * abs(np.sin(a)) * self.w**3 / 8)
                self.assertAlmostEqual(d["max_uplift_m"], self.w / 2 * abs(np.sin(a)))
                self.assertEqual(np.sign(d["cop_local_m"][0]), sign)
            errors.append(abs(d["cop_local_m"][0] - self.w / 3))
        assert_allclose(np.array(errors[:-1]) / errors[1:], 4.0, rtol=1e-8)

    def test_friction_history_and_separation(self):
        kt = self.s["tangent_N_m3"]
        N = self.kn * 0.0002 * self.w**2
        cap = self.s["mu"] * N
        dx = cap / (self.w**2 * kt)

        def trial(x, z=-0.0002):
            return self.foot.evaluate([0.6 * x, 0.8 * x, z], np.eye(3))

        f, _, d, _ = trial(dx / 2)
        assert_allclose(f[:2], cap * np.array([0.3, 0.4]))
        self.assertAlmostEqual(d["max_slip_m"], 0.0)
        f, _, d, state = trial(2 * dx)
        assert_allclose(f[:2], cap * np.array([0.6, 0.8]))
        self.assertAlmostEqual(d["increment_slip_m"], dx)
        assert_allclose(self.foot.distance, 0)
        self.foot.commit(state)
        assert_allclose(trial(dx)[0][:2], 0, atol=1e-8)
        f, K, d, state = trial(0.0, 0.0001)
        self.assertTrue(d["separated"])
        assert_allclose(f, 0)
        assert_allclose(K, 0)
        self.foot.commit(state)
        assert_allclose(trial(0.0)[0][:2], 0)

    def test_reclosure(self):
        _, _, _, state = self.foot.evaluate([0.0, 0.0, 0.0009], np.eye(3))
        self.foot.commit(state)
        # Last 10% of the tangential increment occurs in contact.
        f, K, info, _ = self.foot.evaluate([0.0005, 0.0, -0.0001], np.eye(3))
        assert_allclose(f[0], 0.00005 * self.s["tangent_N_m3"] * self.w**2)
        assert_allclose(K[0, 0], 0.1 * self.s["tangent_N_m3"] * self.w**2)
        self.assertEqual(info["max_slip_m"], 0.0)

    def test_slip_tangent(self):
        u = np.array([0.0008, -0.00015, -0.0002])
        R = rotate(np.array([0.0002, -0.0003, 0.00001]))
        _, K, _, _ = self.foot.evaluate(u, R)
        for j, e in enumerate(1e-8 * np.eye(6)):

            def f(a):
                return self.foot.evaluate(u + a[:3], rotate(a[3:]) @ R)[0]

            assert_allclose(K[:, j], (f(e) - f(-e)) / 2e-8, atol=0.001, rtol=2e-6)

    def test_gap_and_wall_moment(self):
        m = Installation(self.cfg)
        wall = m.walls["A"]
        direction = m.feet["A"].Q[:, 0]
        for x in [0.009, 0.011, 0.008]:
            m.u[:] = x * direction
            r = np.zeros((len(m.X), 6))
            _, info = wall.evaluate(m, r, np.zeros((len(m.X), 6, 6)))
            force = -max(x - 0.01, 0) * 2 * 0.3 * 0.0483 * self.s["lateral_N_m3"] * direction
            assert_allclose(info["side_force_N"], force, atol=1e-8)
            assert_allclose(info["side_moment_Nm"], np.cross([0, 0, 0.15], force), atol=1e-8)
            assert_allclose(r[:, :3].sum(0), -force, atol=1e-8)
            moment = (r[:, 3:] + np.cross(m.X + m.u - wall.origin, r[:, :3])).sum(0)
            assert_allclose(moment, -info["side_moment_Nm"], atol=1e-8)


class Coupling(unittest.TestCase):
    def test_geometry(self):
        configs = configurations()
        old, new = (snapshot(configs[k][0]) for k in ("original", "g600_400"))
        for k, line in old["lines"].items():
            delta = endpoints(new["lines"][k]) - endpoints(line)
            assert_allclose(delta, [[0, 0, -0.3], [0, 0, -0.3 if k == "AB" else 0]], atol=1e-10)
        self.assertEqual(new["configuration"]["bottom_plate"]["mass_kg"], 1.597)

    def test_coupled_contact(self):
        cfg = configurations()["g600_400"][0]
        m = Installation(cfg)
        cases = [m.solve(i)[0] for i in range(4)]
        self.assertAlmostEqual(cases[3]["line"]["cut_m"], cases[2]["line"]["cut_m"])
        self.assertAlmostEqual(cases[2]["line"]["axial_N"][0], 2000.0)
        for case in cases:
            for foot in case["contact"].values():
                assert_allclose(case["balance"]["force_N"], 0, atol=1e-5)
                assert_allclose(case["balance"]["moment_Nm"], 0, atol=0.001)
                assert_allclose(foot["local_force_residual_N"], 0, atol=1e-5)
                assert_allclose(foot["local_moment_residual_Nm"], 0, atol=1e-5)
                self.assertTrue((foot["pressure_Pa"] >= 0).all())
                self.assertAlmostEqual(foot["pressure_Pa"].mean() * 0.31**2, foot["normal_N"])
                self.assertLessEqual(np.linalg.norm(foot["friction_N"]), 0.4 * foot["normal_N"])
        with self.assertRaises(ValueError):
            m.solve(3, target=6000)
