"""Mechanics and archive checks for FEM 3.1. No Line Solver runtime required."""
import unittest
from hashlib import sha256

import numpy as np
from numpy.testing import assert_allclose

from .fall.model import HERE, OUT, SOURCE, Model, baseline, settings
from .fall.study import balance, crossings, refinement


class Release(unittest.TestCase):
    def setUp(self):
        self.m = Model(settings() | dict(elements=8, step_us=4))
        self.q = self.m.q.copy()
        self.v = 0*self.q

    def test_inventory_and_static_hold(self):
        m = self.m
        d = baseline()["states"]["LC2"]["line"]
        self.assertEqual(m.standing["cut_m"], d["cut_m"])
        self.assertAlmostEqual(m.mass.sum(), d["mass_kg"]+.058+72)
        self.assertAlmostEqual(m.unloaded["axial_N"][0], 2000, delta=.2)
        assert_allclose(m.standing["ends_m"], d["ends_m"])
        assert_allclose(m.mass.sum(), m.standing["mass_kg"])
        paths = dict(zip(m.names, m.nodes))
        assert_allclose(paths["centre_main"], paths["centre_backup"])
        for side in "AB":
            outer, loop = paths[f"outer_{side}_main"], paths[f"loop_{side}_backup"]
            assert_allclose(outer[[0, -1]], loop[[0, -1]])
            self.assertFalse(set(outer[1:-1]) & set(loop[1:-1]))
        held, states, tension = m.integrate(self.q, self.v, 25000, 1000, hold=True)
        self.assertLess(abs(states[:, 0]-m.q).max(), 1e-8)
        self.assertLess(abs(states[:, 1]).max(), 1e-7)
        expected = [p["tension_N"] for section in m.standing["sections"].values()
                    for p in section["paths"].values()]
        assert_allclose(tension[0], expected, atol=1e-6)
        released, _, _ = m.integrate(m.q.copy(), 0*m.q, 0)
        for k in held:
            if k.endswith("_J"):
                self.assertEqual(released[k][0], held[k][0])
        self.assertAlmostEqual(released["ring_net_U_N"][0], 72*9.81, places=5)
        for side, pull in zip("AB", m.standing["pulls_N"]):
            assert_allclose([released[side+"_"+axis+"_N"][0] for axis in "ENU"], pull, atol=1e-6)

    def test_stationary_ring(self):
        # Reattach the same spring to the fixed node A with a standing harness above it.
        m = self.m
        m.ring = len(m.mass)-3
        self.q[-1] = self.q[m.ring]+[0., 0., .95]
        dt = 4e-6
        h, _, _ = m.integrate(self.q, self.v, 190000)
        events = []
        crossings(events, h, m.c, dt, 0)
        e = events[0]
        self.assertEqual(e["kind"], "engage")
        self.assertAlmostEqual(e["time_s"], np.sqrt(4.2/9.81), places=9)
        self.assertAlmostEqual(.95-e["com_z_m"], 2.10, places=8)
        self.assertAlmostEqual(-e["com_v_m_s"], np.sqrt(4.2*9.81), places=7)
        self.assertAlmostEqual(36*e["com_v_m_s"]**2, 1483.272, places=4)
        weight = 72*9.81
        peak = weight+np.sqrt(weight**2+2*(50000/1.2)*weight*2.1)
        self.assertAlmostEqual(h["leash_N"].max(), peak, delta=.001)

    def test_rebound_free_fall_transitions_and_conservation(self):
        m = self.m
        h, _, _ = m.integrate(self.q, self.v, 50000)
        balance(m, h, np.zeros(3))
        times = np.arange(50001)*4e-6
        taut = h["distance_m"] > 1.2
        changes = np.flatnonzero(np.diff(taut))
        self.assertGreaterEqual(len(changes), 3)
        t = times[:changes[0]+1]
        self.assertTrue(.09 < t[-1] < .11)
        assert_allclose(h["com_z_m"][:len(t)], m.q[-1, 2]-4.905*t*t, atol=1e-10, rtol=0)
        assert_allclose(h["com_v_m_s"][:len(t)], -9.81*t, atol=1e-10)
        assert_allclose(h["leash_N"], 50000/1.2*np.maximum(h["distance_m"]-1.2, 0))
        assert_allclose(h["leash_J"], .5*h["leash_N"]**2*1.2/50000)
        self.assertGreater(h["ring_z_m"][len(t)-1]-m.q[m.ring, 2], 2.)
        for axis in "ENU":
            self.assertLess(abs(h[f"residual_{axis}_Ns"]).max(), 1e-7)
        self.assertLess(abs(h["total_J"]-h["total_J"][0]).max(), .01)

    def test_limiter_and_energy_gradient(self):
        m = self.m
        # Manufactured extension in one end interval, just above the limiter cut.
        i, j = m.nodes[0, :2]
        self.q[j] = self.q[i]+[4.004/m.n, 0., 0.]
        h, _, tension = m.integrate(self.q, self.v, 0, 1)
        self.assertGreater(tension[0, 0, 0], m.rig.bungee.y[-1])
        self.assertGreater(tension[0, 1, 0], 0.)
        self.assertEqual(tension[0, 1, 0], tension[0, 2, 0])
        for path in (0, 1, 3, 5, 6):
            law = m.curves[path]
            for strain in (law.x[1]*.5, law.x[-1]*1.01):
                rest = m.laws["f2"][path]
                i, j = m.nodes[path, :2]
                energy = []
                for dx in (-1e-8, 0., 1e-8):
                    q = m.q.copy()
                    q[i] = q[j]-[rest*(1+strain)+dx, 0., 0.]
                    state, _, t = m.integrate(q, self.v, 0, 1)
                    if dx==0:
                        force = t[0, path, 0]
                    energy.append(state[m.names[path]+"_J"][0])
                # Moving the first node changes only the first interval in this path.
                self.assertGreater(force, 0.)
                assert_allclose((energy[2]-energy[0])/2e-8, force, rtol=1e-6)

    def test_prescribed_heads_work_and_terminal_inertia(self):
        m = self.m
        t = np.arange(5001)*4e-6
        heads = np.zeros((len(t), 3, 2, 3))
        heads[:, 0] = self.q[-3:-1]
        # Accelerate A along AB in the local frame and B out of plane.
        acc = np.array([[2., 0., 0.], [0., -3., 1.]])
        heads[:, 2] = acc
        heads[:, 1] = t[:, None, None]*acc
        heads[:, 0] += .5*t[:, None, None]**2*acc
        h, _, _ = m.integrate(self.q, self.v, len(t)-1, heads=heads)
        assert_allclose(self.q[-3:-1], heads[-1, 0])
        assert_allclose(self.v[-3:-1], heads[-1, 1])
        pulls = m.standing["pulls_N"]-m.mass[-3:-1, None]*(acc @ m.basis)
        for side, pull in zip("AB", pulls):
            assert_allclose([h[f"{side}_{axis}_N"][0] for axis in "ENU"], pull, atol=1e-6)
        balance(m, h, np.zeros(3))
        for axis in "ENU":
            self.assertLess(abs(h[f"residual_{axis}_Ns"]).max(), 1e-7)
        work = np.trapezoid(h["support_W"], t)
        self.assertAlmostEqual(h["total_J"][-1]-h["total_J"][0], work, delta=.002)

    def test_refine_early_event(self):
        data = [refinement(settings() | dict(elements=n, step_us=h, seconds=.13))
                for n,h in ((8, 4), (8, 2), (16, 2), (32, 2))]
        self.assertLess(abs(data[0]["engagement_s"]-data[1]["engagement_s"]), 1e-6)
        self.assertLess(abs(data[2]["engagement_s"]-data[3]["engagement_s"]), .002)
        self.assertLess(abs(data[2]["leash_N"]/data[3]["leash_N"]-1), .15)


class Archive(unittest.TestCase):
    def test_six_seconds(self):
        summary = settings(OUT/"summary.json")
        for p in (SOURCE, HERE/"step.cpp", HERE/"model.py", HERE/"study.py"):
            self.assertEqual(sha256(p.read_bytes()).hexdigest(), summary["sha256"][p.name])
        self.assertEqual(summary["config"], settings())
        e = summary["extrema"]
        self.assertLess(max(abs(v[0]) for v in e["error_J"].values()), .5)
        self.assertGreater(e["centre_backup_max_N"]["max"][0], 8000)
        self.assertEqual(e["end_A_internal_max_N"]["max"][0], 0.)
        with np.load(OUT/"history.npz") as h, np.load(OUT/"loads.npz") as d:
            loads = d["tower_N"]
            assert_allclose(h["time_s"], d["time_s"][::100], atol=1e-12)
            self.assertAlmostEqual(h["time_s"][-1], 6.)
            for i, side in enumerate("AB"):
                resultants = np.linalg.norm(loads[:, i], axis=1)
                assert_allclose(resultants[::100], h[side+"_N"], atol=1e-8)
                self.assertAlmostEqual(resultants.max(), e[side+"_N"]["max"][0], delta=2.)
            assert_allclose(h["leash_N"], h["extension_m"]*50000/1.2, atol=1e-8)
            self.assertLess(abs(h["residual_U_Ns"]).max(), 1e-7)
            self.assertAlmostEqual(h["com_z_m"][0]-h["com_z_m"].min(), 3.90127, places=4)
