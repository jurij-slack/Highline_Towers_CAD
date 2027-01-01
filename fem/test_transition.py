"""Element work, event resolution and momentum tests for impulse Newmark."""
import unittest

import numpy as np

from .coupled.solver import Block, Options
from .coupled.transition import cable, distributed, oscillator, rotating
from .materials import Library


def resistance(t, p, q):
    r0 = t.evaluate(p, t.force, t.history)[0]
    r1 = t.evaluate(q, t.force, t.history)[0]
    return (r0+r1+t.guy_step(p, q)[0])*.5


class Element(unittest.TestCase):
    def test_crossings(self):
        for L, EA in ((.125, 4e5), (1., 1000.), (8., 5000.)):
            t = cable(L, EA)
            a, b = .003*L, .001*L
            p, q = t.zero.copy(), t.zero.copy()
            p[0], q[0] = a, -b
            for sign, start, end in [(1, p, q), (-1, q, p)]:
                old, dg, axial, switch, tension = t.guy_step(start, end, True)[2][0, 0]
                self.assertAlmostEqual(old, -sign*.5*(EA/L)*a*b, places=10)
                self.assertEqual(switch, sign)
                self.assertAlmostEqual(dg, 0., places=10)
                self.assertAlmostEqual(tension, EA*b*b/(2*L*(a+b)))
                self.assertAlmostEqual(-resistance(t, start, end)[0], tension)
            self.assertFalse(resistance(t, p, p/2).any())

    def test_rotation_and_chart(self):
        curve = Library().webbing("dyneemite")
        U = curve.pchip.antiderivative()
        t = cable(curve=curve)
        for a, b in [(-.003, .003), (.001, curve.x[-1]*.92), (.003, .003+1e-14), (.003, .003)]:
            p, q = t.zero.copy(), t.zero.copy()
            p[0], q[:2] = -a, [1., -1.-b]
            r = resistance(t, p, q)
            self.assertAlmostEqual(r@(q-p), U(b)-U(max(0., a)), places=9)
            np.testing.assert_allclose(r, resistance(t, q, p), atol=1e-10)
            if a == b:
                np.testing.assert_allclose(r[:2], -.5*curve.pchip(a), atol=1e-9)
        q[0] = -1.
        with self.assertRaises(ArithmeticError):
            t.guy_step(p, q)

    def test_arm_and_tangent(self):
        t = cable(n=3, arm=(.05, -.1, .2))
        t.inputs[1][0] = 9.81
        p = np.array([-.02, 0., 0., .3, -.1, .1, -.04, 0., .003, .03, -.003, .02])
        q = np.array([.003, 0., 0., -.2, .4, .1, .003, .003, 0., -.02, .02, 0.])
        def energy(x):
            return sum(t.evaluate(x, t.force, t.history)[2][-6:-4])
        self.assertAlmostEqual(resistance(t, p, q)@(q-p), energy(q)-energy(p), places=11)
        K = t.tangent(q, t.force, t.history, False, 3e-8, guy_start=p)
        d = np.random.default_rng(42).normal(size=t.nd)
        h = 2e-6
        fd = (resistance(t, p, q+h*d)-resistance(t, p, q-h*d))/(2*h)
        np.testing.assert_allclose(.5*(K@d), fd, rtol=2e-6, atol=2e-5)

    def test_event_reference(self):
        for m, k, v in ((1., 1000., 1.), (.1, 4e5, 5.), (12., 500., .25)):
            rows = [oscillator(n, mass=m, k=k, speed=v) for n in (50, 100, 200)]
            self.assertLess(max(r["max_drift_J"] for r in rows), 1e-8)
            self.assertLess(rows[-1]["max_error_m"], .09*rows[0]["max_error_m"])

    def test_free_pair(self):
        self.assertLess(max(rotating()), 1e-8)

    def test_chain(self):
        for n in (4, 8, 16):
            row = distributed(n)
            self.assertGreater(row["switches"], 4*n)
            self.assertLess(row["max_drift_J"], 1e-8)

    def test_long_drift(self):
        self.assertLess(oscillator(50, cycles=100)["max_drift_J"], 1e-7)
        self.assertGreater(oscillator(50, rule="trapezoid")["max_drift_J"], 1e-5)

    def test_chart_tangent(self):
        curve = Library().webbing("dyneemite")
        t = cable(curve=curve)
        U = curve.pchip.antiderivative()
        for a, b in ((-.002, .003), (.003, -.002), (.001, .005), (.003, .003)):
            p, q = t.zero.copy(), t.zero.copy()
            p[0] = -a
            n = np.array([.6, .8, 0.])
            d0 = np.array([1.+a, 0., 0.])
            d1 = (1.+b)*n
            q[:3] = [1., 0., 0.]-d1
            g = (d0+d1)/(2+a+b)
            if a == b:
                T, derivative = curve.pchip(b), .5*curve.pchip(b, 1)
            else:
                T = (U(max(b, 0.))-U(max(a, 0.)))/(b-a)
                derivative = (curve.pchip(max(b, 0.))-T)/(b-a)
            expected = T*np.eye(3)/(2+a+b) + (derivative-T/(2+a+b))*np.outer(g, n)
            K = t.tangent(q, t.force, t.history, False, 3e-8, guy_start=p)
            np.testing.assert_allclose(.5*K.toarray()[:3, :3], expected, atol=.005, rtol=2e-6)
