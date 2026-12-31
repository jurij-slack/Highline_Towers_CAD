"""Mechanics and regression checks independent of regenerated transient archives."""

import unittest
from types import SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.linalg import eigh

from .beam import Beams
from .dynamics.linear import response
from .dynamics.loads import condition
from .dynamics.modal import characteristics, modes
from .dynamics.model import beam_mass, cable_mass
from .dynamics.results import rainflow
from .dynamics.transient import integrate, models
from .materials import Aluminium


class Benchmarks(unittest.TestCase):
    def test_tube(self):
        mat = Aluminium(70e9, 27e9, 2700, 2810)
        A, I, L, n = 3e-4, 9e-8, 8, 12
        beam = Beams(
            np.array([[0.0, 0.0, L / n]]), mat, *[np.array([x]) for x in (A, I, 2 * I, 0.025)]
        )
        M = np.zeros((6 * (n + 1),) * 2)
        K = M.copy()
        k = beam.tangent(beam.n * beam.L, np.tile(np.eye(3), (1, 2, 1, 1)))[0]
        m = beam_mass(beam.n[0], L / n, beam.mass[0], I / A)
        for i in range(n):
            sl = slice(i * 6, i * 6 + 12)
            K[sl, sl] += k
            M[sl, sl] += m
        omega = np.sqrt(eigh(K[6:, 6:], M[6:, 6:], eigvals_only=True)[0])
        exact = 1.875104069**2 * np.sqrt(mat.E_Pa * I / (2700 * A)) / L**2
        self.assertAlmostEqual(omega / exact, 1, delta=2e-5)

    def test_string(self):
        n, L, mu, T = 64, 30, 0.035, 600
        K = np.zeros((n + 1, n + 1))
        M = K.copy()
        for i in range(n):
            sl = slice(i, i + 2)
            K[sl, sl] += T * n / L * np.array([[1, -1], [-1, 1]])
            M[sl, sl] += cable_mass(mu * L / n)[::3, ::3]
        f = np.sqrt(eigh(K[1:-1, 1:-1], M[1:-1, 1:-1], eigvals_only=True)[0]) / (2 * np.pi)
        self.assertAlmostEqual(f * 2 * L / np.sqrt(T / mu), 1, delta=0.00011)

    def test_free(self):
        # Excite one mode for one increment, then measure free vibration.
        omega = 10 * np.pi
        s = SimpleNamespace(
            M=sparse.eye(1),
            K=sparse.eye(1) * omega**2,
            zero=np.zeros(1),
            q0=np.zeros(1),
            history=np.zeros(1),
            force=np.zeros(1),
        )
        s.evaluate = lambda x, f, h: (omega**2 * x - f, None, None)
        for damping in (0.0, 0.01):
            f = np.zeros((1005, 1))
            f[1] = 1000
            steps = list(integrate(s, f, 1000, damping))
            u, v = np.array([(q[0], v[0]) for q, v, *_ in steps[2:]]).T
            e = (v**2 + (omega * u) ** 2) / 2
            if not damping:
                self.assertLess(np.ptp(e) / e.max(), 1e-8)
            else:
                self.assertAlmostEqual(
                    np.sqrt(e[1000] / e[0]), np.exp(-damping * omega), delta=0.0002
                )

    def test_filter(self):
        t = np.arange(20001) / 20000
        x = np.sin(2 * np.pi * 20 * t) + np.cos(2 * np.pi * 1980 * t)
        z = condition(x[:, None, None] * np.ones((2, 3)), 20000, 2000, 400)
        np.testing.assert_allclose(
            z[150:-150, 1, 2], np.sin(2 * np.pi * 20 * t[::10])[150:-150], atol=0.0002
        )
        with self.assertRaises(ValueError):
            condition(z, 2000, 2000, 900)

    def test_open_cycles(self):
        cycles = list(rainflow(np.array([0.0, 4.0, 4.0, 1.0, 3.0, 0.0])))
        self.assertEqual(cycles, [(2.0, 2.0, 1.0), (4.0, 2.0, 0.5), (4.0, 2.0, 0.5)])


class Installed(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.blocks = models("D")
        t = cls.t = cls.blocks[3, "A"]
        t.prepare(t.stage_force)

    def test_recovery(self):
        for t in self.blocks.values():
            self.assertLess(t.static_error, 2e-4)
        t = self.t
        _, _, out = t.evaluate(t.zero, t.stage_force, t.history, True)
        m = t.unpack(out)[0]
        A, I, J, r = t.props
        vm = np.hypot(
            abs(m[:, 0, None]) / A[:, None] + m[:, [4, 8]] * (r / I)[:, None],
            np.sqrt(3) * m[:, [3, 7]] * (r / J)[:, None],
        )
        self.assertAlmostEqual(vm.max() / 1e6, 19.754765, places=4)
        self.assertAlmostEqual(t.u[0, 1] * 1000, 26.43, delta=0.01)

    def test_active_tangent_and_work(self):
        t = self.t
        direction = np.random.default_rng(42).standard_normal(t.nd)
        direction[3:6] += 2
        h = 2e-8
        pos, neg = (t.evaluate(t.q0 + h * s * direction, t.force, t.history, True) for s in (1, -1))
        fd = (pos[0] - neg[0]) / (2 * h)
        self.assertLess(np.linalg.norm(t.K @ direction - fd) / np.linalg.norm(fd), 1e-7)
        np.testing.assert_allclose(
            (pos[2][-3:] - neg[2][-3:]) / (2 * h), t.port @ direction, rtol=1e-7
        )

        # Work derivative away from equilibrium, with the frozen foundation potential.
        def potential(y):
            return y[-6] + y[-5] - y[-3:] @ t.force

        x = t.q0 + 1e-6 * direction
        r = t.evaluate(x, t.force, t.history, True)[0]
        a, b = (
            potential(t.evaluate(x + h * s * direction, t.force, t.history, True)[2])
            for s in (1, -1)
        )
        self.assertAlmostEqual((a - b) / (2 * h) / (r @ direction), 1.0, delta=1e-6)

    def test_interface(self):
        t = self.t
        v = np.linspace(0.7, -0.3, t.nd)
        a = v / 3
        q = t.q0 + v * 0.03
        _x, speed, accel = t.interface(q, v, a)
        h = 2e-5
        plus, minus = (t.interface(q + d * v + 0.5 * d * d * a, v + d * a, a) for d in (h, -h))
        np.testing.assert_allclose((plus[0] - minus[0]) / (2 * h), speed, rtol=1e-8)
        np.testing.assert_allclose((plus[1] - minus[1]) / (2 * h), accel, rtol=1e-8)
        np.testing.assert_allclose(t.interface(t.q0, v, a)[1], t.port @ v)

    def test_mass_and_modes(self):
        t = self.t
        w, P = modes(t)
        self.assertAlmostEqual(w[0] / (2 * np.pi), 2.37784, delta=0.0005)
        np.testing.assert_allclose(P.T @ (t.M @ P), np.eye(t.nd), atol=1e-10)
        np.testing.assert_allclose((P / w).T @ (t.K @ (P / w)), np.eye(t.nd), atol=1e-6)
        gamma = characteristics(t, P, w)[0]
        np.testing.assert_allclose((gamma**2).sum(1), 77.39625, atol=0.0001)

    def test_small_pulse(self):
        t = self.t
        w, P = modes(t)
        x = np.zeros((121, 3))
        x[:41, 0] = 4 * np.sin(np.linspace(0, np.pi, 41)) ** 2
        y, _ = response((w, t.axes @ t.port @ P, t.axes @ P[:3]), x, 2000)
        q = np.array([s[0][:3] for s in integrate(t, t.force + x @ t.axes, 2000)])
        self.assertLess(np.max(abs((q - q[0]) @ t.axes.T - y)), 0.003 * abs(y).max())

    def test_foot(self):
        t = self.t
        q = t.zero.copy()
        i = 6 * t.foot
        q[i : i + 2] = 0.002
        _, h, y = t.evaluate(q, t.force, t.history)
        self.assertGreater(y[-4], 0)
        self.assertTrue((h[:, 3] > t.history[:, 3]).any())
        q[i + 2] = 0.01
        self.assertFalse(t.unpack(t.evaluate(q, t.force, h)[2])[2].any())


if __name__ == "__main__":
    unittest.main()
