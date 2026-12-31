"""Mechanics, contact geometry and integration regressions for FEM 2.1."""
import unittest

import numpy as np
from numpy.testing import assert_allclose

from .beam import rotate
from .guys import Guys
from .installation import Installation
from .materials import Library
from .study import OUT as OLD, load, stages
from .study21 import configurations


def solve(name):
    model = Installation(configurations()[name][0])
    states = {}
    for stage, case, args in stages("normal", 72):
        if "mass" in args:
            model.rig.c["walker_kg"] = args["mass"]
        states[stage], members = model.solve(case)
    return model, states, members


class Intermediate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model, cls.states, cls.members = solve("D")

    def test_inventory_and_law(self):
        m = self.model
        web = Library().webbing(65)
        geometry = np.linalg.norm(m.guys.anchor-m.X[m.gh]-m.guy_arm, axis=1)
        assert_allclose(geometry[12:]/m.guys.rest[12:]-1, web.strain(600)[0])
        assert_allclose(m.guys.mass[12:], .0485*m.guys.rest[12:])
        t = np.tile([300.,1000.,2000.,3000.], (20,1))
        e, de = m.guys.extension(t)
        assert_allclose(web.evaluate(e[12:])[0], t[12:])
        self.assertNotAlmostEqual(de[12,0]*1e6,de[12,-1]*1e6)
        self.assertEqual(web.evaluate(-.001)[0], 0)
        t[-1,0] = 28001
        with self.assertRaises(ValueError):
            m.guys.extension(t)

    def test_condensed_tangent(self):
        m = Installation(configurations()["D"][0])
        h = m.X[m.gh]+m.guy_arm
        f, K, _ = m.guys.evaluate(h)
        for i, d in enumerate(1e-6*np.eye(3)):
            # One independent string at each end. K is resisting stiffness.
            plus = m.guys.evaluate(h+d)[0]
            minus = m.guys.evaluate(h-d)[0]
            assert_allclose((minus-plus)/2e-6, K[:,:,i], rtol=2e-6, atol=.01)

    def test_unloaded_webbing_goes_slack(self):
        cfg = configurations()["D"][0]
        cfg["gravity_m_s2"] = 0
        cfg["guy_overrides"] = {"Mid_A2":{"rest_m":20}}
        heads = np.array([[0., 0., 7.]])
        guys = Guys(cfg, [("Mid_A2", "A", [10., 0., 0.])], heads, {"Mid_A2":65})
        pull, K, result = guys.evaluate(heads)
        self.assertTrue(result["Mid_A2"]["slack"])
        self.assertEqual(set(result["Mid_A2"]["regime"]), {"slack"})
        assert_allclose(pull, 0)
        assert_allclose(K, 0)

    def test_rest_override(self):
        cfg = configurations()["D"][0]
        cfg["guy_overrides"] = {"Mid_A2":{"rest_m":12.1}, "Mid_A3":{"preload_N":1000}}
        m = Installation(cfg)
        self.assertEqual(m.guys.rest[13], 12.1)
        self.assertLess(m.guys.rest[14], self.model.guys.rest[14])
        assert_allclose(m.guys.rest[:13], self.model.guys.rest[:13])

    def test_individual_chord_wrench(self):
        m = self.model
        self.assertEqual(len(set(m.gh[12:])), 8)
        assert_allclose(m.guy_arm[12:], 0)
        for i, node in enumerate(m.gh[12:], 12):
            linked = np.argwhere(m.pair == node)
            self.assertEqual(len(linked), 2)
            f, moment = np.zeros(3), np.zeros(3)
            for j, end in linked:
                member = self.members[j]
                self.assertEqual(member["kind"], "chord")
                f += member["end_forces_N"][end]
                f[2] += m.beams.mass[j]*m.g/2
                n = np.diff(member["reference_m"]+member["u_m"], axis=0)[0]
                moment += member["bending_Nm"][end]+member["torsion_Nm"][end]*n/np.linalg.norm(n)
            g = self.states["LC3"]["guys"][m.guys.records[i][0]]
            assert_allclose(g["attachment_u_m"], m.u[node])
            assert_allclose(f, g["head_pull_N"], atol=1e-5)
            assert_allclose(moment, 0, atol=1e-5)

    def test_anchors_and_equilibrium(self):
        for d in self.states.values():
            assert_allclose(d["balance"]["force_N"], 0, atol=1e-4)
            assert_allclose(d["balance"]["moment_Nm"], 0, atol=.002)
            if not d["guys"]:
                continue
            self.assertEqual(len(d["anchor_reactions_N"]), 12)
            for anchor, force in d["anchor_reactions_N"].items():
                guys = [g for g in d["guys"].values() if g["anchor_id"] == anchor]
                assert_allclose(force, np.sum([g["anchor_reaction_N"] for g in guys], axis=0))
                for g in guys:
                    assert_allclose(g["anchor_reaction_N"]-g["head_pull_N"],
                                    [0,0,g["mass_kg"]*9.81], atol=1e-9)
            # Across both loop levels the axial resultant increases by the
            # downward pulls plus the lumped weight of the intervening nodes.
            for k, tower in d["towers"].items():
                cuts = tower["cuts"]
                low = max(c["force_N"][2] for c in cuts if 7.1 < c["height_m"] < 7.118)
                high = next(c["force_N"][2] for c in cuts if c["height_m"] > 7.185)
                weight = -sum(g["head_pull_N"][2] for key,g in d["guys"].items()
                              if key.startswith("Mid_"+k))
                self.assertTrue(0 < low-high-weight < 20)

    def test_original_and_split_regression(self):
        original = load(OLD / "g600_400.json.gz")["states"]
        for key in ("A","B"):
            _, states, _ = solve(key)
            for name, d in states.items():
                for k, t in d["towers"].items():
                    ref = original[name]["towers"][k]
                    assert_allclose(t["head_u_m"], ref["head_u_m"], atol=1e-8)
                    assert_allclose(t["peak"]["vm_Pa"],ref["peak"]["vm_Pa"], atol=2)
        _, vertical, _ = solve("C")
        for stage, d in vertical.items():
            for k in "AB":
                assert_allclose(d["towers"][k]["head_u_m"],
                                self.states[stage]["towers"][k]["head_u_m"], atol=1e-10)


class Pit(unittest.TestCase):
    def setUp(self):
        self.m = Installation(configurations()["D"][0])
        self.wall = self.m.walls["A"]
        self.axis = self.m.feet["A"].Q[:,0]

    def evaluate(self, model):
        r = np.zeros((len(model.X),6))
        correction = np.zeros((len(model.X),6,6))
        K, info = model.walls["A"].evaluate(model, r, correction)
        assert_allclose(r[:,:3].sum(0), -info["side_force_N"], atol=1e-8)
        moment = (r[:,3:] + np.cross(model.X+model.u-model.base["A"],r[:,:3])).sum(0)
        assert_allclose(moment, -info["side_moment_Nm"], atol=1e-8)
        j = model.legs["A"][0]
        return info, r[j], K.tocsr()[6*j:6*j+6,6*j:6*j+6].toarray()+correction[j]

    def test_plate_first_contact_and_normal(self):
        a = np.deg2rad(70)
        for x in [.0099,.0101,.012,.02,.045]:
            self.m.u[:] = x*self.axis
            info, _, _ = self.evaluate(self.m)
            assert_allclose(info["min_normal_gap_m"], (.010-x)*np.sin(a), atol=1e-12)
            f = info["side_force_N"]
            self.assertEqual(bool(info["side_active"]), x > .010)
            self.assertEqual(bool(np.linalg.norm(info["chord_side_force_N"])), x > .03)
            assert_allclose(f[2], -(f@self.axis)/np.tan(a), atol=1e-8)
        self.m.u[:] = .011*self.axis+[0,0,.003]
        self.assertEqual(self.evaluate(self.m)[0]["side_active"], 0)

    def test_vertical_and_gap_datum(self):
        m = Installation(configurations()["C"][0])
        m.u[:] = .02185*self.axis
        data = self.evaluate(m)[0]
        # 155 + 10 - (120 + 24.15) = 20.85 mm horizontal gap.
        assert_allclose(data["chord_side_force_N"], -30e6*.001*2*.0483*.300*self.axis, atol=1e-7)
        self.assertLess(data["edge_force_N"]@self.axis, 0)
        self.assertEqual(data["side_force_N"][2], 0)

    def test_spatial_tangent(self):
        m = self.m
        j = m.legs["A"][0]
        m.u[:] = .043*self.axis
        u = m.u[j].copy()
        R = rotate(np.array([.002,.003,.001]))
        def sample(d):
            m.u[j] = u + d[:3]
            m.R[j] = rotate(d[3:]) @ R
            return self.evaluate(m)
        K = sample(np.zeros(6))[2]
        for i, d in enumerate(1e-8*np.eye(6)):
            assert_allclose((sample(d)[1]-sample(-d)[1])/2e-8, K[:,i], atol=.002, rtol=1e-6)
