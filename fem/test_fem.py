"""Small analytical checks and integration regressions, no CAD runtime."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from .__main__ import simulate
from .beam import Beams, rotate
from .installation import Installation, endpoints
from .materials import Aluminium, Guy, Library, read
from .rig import parallel


class Materials(unittest.TestCase):
    def test_runs_and_flags(self):
        lib = Library()
        self.assertEqual(len(lib.runs), 5)
        for key in lib.runs:
            b = lib.bungee(key, 2.88)
            points = b.source["run"]["points"]
            e = np.array([p["length_m"] / b.rest_m - 1 for p in points])
            f = np.array([p["force_N"] for p in points])
            assert_allclose(b.evaluate(e)[0], f)
            assert_allclose(b.strain(f)[0], e)
            assert_allclose(b.evaluate((e[1:] + e[:-1]) / 2)[0], (f[1:] + f[:-1]) / 2)
            force, slope, flag = b.evaluate([-1, 0, e[0] / 2, e[0]])
            assert_allclose(force, [0, 0, f[0] / 2, f[0]])
            assert_allclose(slope[:2], 0)
            self.assertEqual(flag.tolist(), ["slack", "slack", "unmeasured_origin", "tabulated"])
            with self.assertRaises(ValueError):
                b.evaluate(e[-1] + 0.01)
            with self.assertRaises(ValueError):
                b.strain(f[-1] + 1)
        self.assertAlmostEqual(lib.bungee("B_4_60_m2", 2.88).evaluate(2.07 / 1.5 - 1)[0], 2350.0)
        self.assertFalse(lib.bungee("B_4_60", 2.88).source["run"]["prestretched"])

    def test_catalogue(self):
        lib = Library()
        half = lib.webbing(65)
        self.assertAlmostEqual(half.kg_m, 0.0485)
        self.assertAlmostEqual(half.evaluate(0.005)[0], 2000.0)
        t = np.linspace(1, 27000, 99)
        assert_allclose(half.evaluate(half.strain(t)[0])[0], t)
        self.assertAlmostEqual(lib.webbing(229).evaluate(0.006)[0], 5000.0)
        assert_allclose(Guy(4e5, 0.035).force([-0.1, 0, 0.001]), [0.0, 0.0, 400.0])

    def test_parallel_engagement(self):
        law = Library().webbing(229)
        length, forces = parallel(
            np.array([100.0, 2500.0]), {"main": (law, 1.0), "backup": (law, 1.001)}
        )
        self.assertEqual(forces["backup"][0], 0)
        self.assertGreater(forces["backup"][1], 0)
        assert_allclose(forces["main"] + forces["backup"], [100.0, 2500.0])
        assert_allclose(forces["main"], law.evaluate(length - 1)[0])


class Element(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[2.0, 0, 0]])
        self.R = np.tile(np.eye(3), (1, 2, 1, 1))
        self.beam = Beams(
            self.x,
            Aluminium(**read("fem/config.json")["aluminium"]),
            *[np.array([a]) for a in (0.0004, 1e-7, 2e-7, 0.025)],
        )

    def test_rigid_motion(self):
        Q = rotate(np.array([0.7, -0.3, 1.5]))
        assert_allclose(self.beam.forces(self.x @ Q.T, Q @ self.R), 0, atol=1e-7)

    def test_axial_and_torsion(self):
        f = self.beam.forces(self.x * 1.001, self.R)
        assert_allclose(f[0, [0, 6]], [-28000, 28000])
        self.assertAlmostEqual(self.beam.recover(self.x * 1.001, f)[3][0, 0] / 1e6, 70)
        self.R[0, 1] = rotate(np.array([1e-5, 0.0, 0.0]))
        assert_allclose(self.beam.forces(self.x, self.R)[0, [3, 9]], [-0.027, 0.027])

    def test_cantilever(self):
        # Tip load +1 N in y. Check deflection, slope and reaction moment.
        K = self.beam.tangent(self.x, self.R)[0]
        assert_allclose(K, K.T, atol=1e-6)
        tip = np.linalg.solve(K[6:, 6:], [0, 1, 0, 0, 0, 0])
        assert_allclose(tip[[1, 5]], [8 / (3 * 7000), 4 / (2 * 7000)])
        assert_allclose((K[:6, 6:] @ tip)[[1, 5]], [-1, -2])


class InstallationChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = read("fem/config.json")
        cls.result, cls.members = simulate(cls.cfg)

    def test_rigid_reference(self):
        ref = self.result["reference"]
        self.assertAlmostEqual(ref["LC2"]["axial_N"][0], 2000.0, places=6)
        self.assertAlmostEqual(ref["LC2"]["cut_m"], 20.469123, places=6)
        self.assertAlmostEqual(ref["LC3"]["sag_m"], 3.636799, places=6)
        self.assertAlmostEqual(ref["LC3"]["axial_N"][0], 2528.482, places=3)

    def test_initialization_and_inventory(self):
        s = Installation(self.cfg)
        assert_allclose(
            np.linalg.norm(s.guys.anchor - s.X[s.gh] - s.guy_arm, axis=1) / s.guys.rest - 1,
            600 / 400000,
        )
        a, b = (self.result["coupled"][k] for k in ("LC2", "LC3"))
        self.assertAlmostEqual(a["line"]["axial_N"][0], 2000.0, places=6)
        self.assertAlmostEqual(b["total_kg"] - a["total_kg"], 72.0)
        self.assertNotEqual(a["line"]["cut_m"], self.result["cad"]["LC2"]["cut_m"])
        for key, section in a["line"]["sections"].items():
            for k, p in section["paths"].items():
                self.assertEqual(p["rest_m"], b["line"]["sections"][key]["paths"][k]["rest_m"])
        for side in "AB":
            rubber = b["line"]["sections"]["end_" + side]["paths"]["rubber"]
            self.assertEqual(set(rubber["regime"]), {"tabulated"})
        self.assertGreater(min(b["line"]["sections"]["centre"]["paths"]["backup"]["tension_N"]), 0)

    def test_equilibrium_and_connectivity(self):
        for i, (name, c) in enumerate(self.result["coupled"].items()):
            self.assertEqual(len(self.members[name]), 480)
            self.assertEqual(len(c["guys"]), 12 if i else 0)
            self.assertLess(c["free_residual_history"][-1], 1e-5)
            assert_allclose(c["balance"]["force_N"], 0, atol=1e-5)
            assert_allclose(c["balance"]["moment_Nm"], 0, atol=1e-3)
            if c["line"]:
                self.assertLess(c["line"]["nodal_residual_N"], 1e-6)
                self.assertLess(c["line"]["closure_m"], 1e-9)
                for j, k in enumerate("AB"):
                    assert_allclose(
                        c["line"]["ends_m"][j],
                        self.result["cad"]["LC2"]["ends_m"][j] + c["towers"][k]["AB_u_m"],
                        atol=1e-10,
                    )
            for key, gu in c["guys"].items():
                rest = self.result["coupled"]["LC1"]["guys"][key]["rest_m"]
                self.assertEqual(rest, gu["rest_m"])
                x = np.diff(gu["nodes_m"], axis=0)
                l = np.linalg.norm(x, axis=1)
                assert_allclose(gu["tension_N"], 4e5 * (l * len(l) / rest - 1), atol=1e-6)
                delta = np.diff(x * (gu["tension_N"] / l)[:, None], axis=0)
                assert_allclose(delta[:, :2], 0, atol=1e-8)
                assert_allclose(delta[:, 2], 9.81 * gu["mass_kg"] / len(l), atol=1e-8)

    def test_slack_weightless_guy(self):
        cfg = read("fem/config.json")
        cfg["guy"]["kg_m"] = 0
        s = Installation(cfg)
        original = s.X[s.gh] + s.guy_arm
        pull, K, _ = s.guys.evaluate(original + 0.1 * (s.guys.anchor - original))
        assert_allclose(pull, 0)
        assert_allclose(K, 0)
        pull, _, _ = s.guys.evaluate(original)
        assert_allclose(np.linalg.norm(pull, axis=1), 600, atol=1e-6)

    def test_sag_profile(self):
        for name in ("LC2", "LC3"):
            line = self.result["coupled"][name]["line"]
            self.assertAlmostEqual(line["sag_m"], line["max_sag_m"], places=7)

    def test_spring_anchor(self):
        cfg = read("fem/config.json")
        cfg["guy_overrides"]["Guy_A1.0"] = {"anchor_N_m": 1e5}
        s = Installation(cfg)
        _, _, guys = s.guys.evaluate(s.X[s.gh] + s.guy_arm)
        g = guys["Guy_A1.0"]
        assert_allclose(g["anchor_reaction_N"], -1e5 * g["anchor_u_m"])
        assert_allclose(
            g["nodes_m"][-1], endpoints(s.geo["lines"]["Guy_A1.0"])[1] + g["anchor_u_m"]
        )


if __name__ == "__main__":
    unittest.main()
