"""Scientific checks for FEM 3.1b. No generated 3.1b histories required."""
import csv
import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from .bounce.measure import PHASES, samples, full_csv
from .bounce.model import Run, defaults, OUT, settings
from .bounce.study import cases, ledger, POWERS, simulate
from .bounce.waves import fields, speeds
from .fall.model import Model, settings as original


class Mechanics(unittest.TestCase):
    def setUp(self):
        self.c = defaults() | dict(elements=8,step_us=4)

    def test_baseline_and_wave_estimate(self):
        m = Run(self.c)
        old = Model(original() | dict(elements=8,step_us=4))
        h,st,t = m.advance(32500,250)
        ref,st0,t0 = old.integrate(old.q.copy(),0*old.q,32500,250)
        assert_allclose(st,st0,atol=1e-11)
        assert_allclose(t,t0,atol=1e-7)
        for key in ref:
            assert_allclose(h[key],ref[key],atol=1e-7)
        for j in (3,6,7):
            data = fields(m,j,st,t)
            U = data["energy_J_m"].sum(axis=1)*m.laws[j]["f2"]
            assert_allclose(U,h[m.names[j]+"_J"][::250],atol=1e-9)
        centre = speeds(m)[3]
        self.assertAlmostEqual(centre["transverse_m_s"],120.35,delta=.1)

    def test_unload_and_impulse(self):
        m = Run(self.c | dict(duration=.1))
        h,_,_ = m.advance(25000)
        self.assertAlmostEqual(h["com_v_m_s"][-1],-9.81*.1/4,places=7)
        self.assertTrue((np.diff(h["foot_N"])<=0).all())
        self.assertEqual(h["foot_N"][-1],0)
        self.assertLess(h["muscle_W"].sum(),0)
        self.check_balance(m,h,.01)

    def check_balance(self,m,h,tol):
        initial = sum(v[0] for k,v in h.items() if k.endswith("_J"))
        impulse = np.array([h["P_"+axis+"_Ns"][0] for axis in "ENU"])
        ledger(m,h,impulse,dict.fromkeys(POWERS,0.),initial)
        self.assertLess(abs(h["error_J"]).max(),tol)
        for axis in "ENU":
            self.assertLess(abs(h["residual_"+axis+"_Ns"]).max(),1e-7)

    def test_branches_restart_and_tension_only(self):
        c = self.c | dict(web_K=120000,rubber_K=700)
        m,r = Run(c),Run(c)
        h,_,T = m.advance(50000,500)
        r.advance(13579)
        more,_,_ = r.advance(36421)
        for k in more:
            assert_allclose(more[k],h[k][13579:],rtol=0,atol=1e-8)
        self.assertGreaterEqual(T.min(),0)
        self.check_balance(m,h,.01)
        for name in ("web","rubber"):
            x = h[name+"_work_J"]
            self.assertTrue((np.diff(x)>=0).all())
            self.assertGreater(x[-1],0)
            self.assertEqual(h[name+"_branch_J"][0],0.)

    def test_cell_and_gauge(self):
        m = Run(self.c)
        i,j = m.nodes[0,:2]
        m.q[j] = m.q[i]+[4.004/m.n,0,0]
        m.q[m.nodes[6,1],0] += .005
        h,_,T = m.advance(0,1)
        self.assertGreater(T[0,1,0],0)
        self.assertEqual(T[0,:3,0].sum(),h["cell_A_N"][0])
        self.assertEqual(T[0,-3:,-1].sum(),h["cell_B_N"][0])
        self.assertNotEqual(h["A_N"][0],h["cell_A_N"][0])
        y = T[0,6]
        expected = max(np.maximum(.625*y[1:]+.375*y[:-1],.375*y[1:]+.625*y[:-1]))
        self.assertAlmostEqual(h["centre_backup_gauge_N"][0],expected)

    def test_mass_and_tie_probes(self):
        ref = Run(self.c)
        for change in (dict(spread=.5),dict(split=True)):
            m = Run(self.c | change | dict(duration=.05))
            self.assertAlmostEqual(m.mass.sum(),ref.mass.sum())
            if change.get("split"):
                self.assertEqual(len(set(m.nodes[5])&set(m.nodes[6])),3)
            m.advance(1)
            self.assertLess(abs(m.v).max(),1e-8)
        m = Run(self.c | dict(installation={"ends_m":[[0,0,0],[65,0,0]],"cut_m":None}))
        self.assertGreater(m.standing["cut_m"],ref.standing["cut_m"])

    def test_incoming_flight_work_and_upward_catch(self):
        c = self.c | dict(incoming=5.,seconds=3.,step_us=5)
        with tempfile.TemporaryDirectory() as temp:
            simulate("jump",c,Path(temp))
            folder = Path(temp)/"runs/jump"
            s = settings(folder/"summary.json")
            off = s["takeoff"]
            self.assertGreater(off["com_v_m_s"],4)
            self.assertEqual(off["leg_J"],0.)
            self.assertGreater(s["work_J"]["muscle"],100)
            first = next(x for x in s["events"] if x["kind"]=="engage")
            self.assertGreater(first["com_v_m_s"],0)
            dt = first["time_s"]-off["time_s"]
            self.assertAlmostEqual(first["com_v_m_s"],off["com_v_m_s"]-9.81*dt,delta=1e-5)
            self.assertLess(max(abs(v[0]) for v in s["extrema"]["error_J"].values()),.05)
            with np.load(folder/"history.npz") as h:
                self.assertTrue((h["foot_N"]>=0).all())
                self.assertTrue((h["foot_N"][h["time_s"]>off["time_s"]]==0).all())
                self.assertLess(abs(h["residual_U_Ns"]).max(),1e-6)


class Measurement(unittest.TestCase):
    def test_ramp_dc_and_offsets(self):
        dt = 1e-5
        t = np.arange(10001)*dt
        for rate,stamps,y in samples(2000+3000*t,dt,100):
            phase = np.arange(PHASES)[:,None]/(rate*PHASES)
            expected = 2000+3000*(stamps+phase)
            valid = np.isfinite(y["point"])
            assert_allclose(y["point"][valid],expected[valid])
            assert_allclose(y["mean"][valid],expected[valid]-1500/rate)
            self.assertTrue((y["low"][valid]<expected[valid]).all())
        for _,_,y in samples(np.full_like(t,2000),dt,100):
            for x in y.values():
                assert_allclose(x[np.isfinite(x)],2000)
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder)
            np.save(dest/"cells.npy",np.column_stack([t,t*2]))
            full_csv(dest,dt)
            assert_allclose(np.loadtxt(dest/"full.csv",skiprows=1,delimiter=","),
                            np.column_stack([t,t,t*2]))

    def test_summary_consistency(self):
        with open(OUT/"summary.csv") as f:
            rows = {r["case"]:r for r in csv.DictReader(f)}
        self.assertEqual(set(rows),set(cases()))
        self.assertEqual(int(rows["standing"]["engages"]),104)
        for name,c in cases().items():
            r = rows[name]
            self.assertLess(float(r["error_J"]),1)
            self.assertLess(float(r["error_Ns"]),1e-6)
            for k in ("web","rubber"):
                self.assertEqual(float(r[k+"_J"])>0,c[k+"_K"]>0)
            for k in ("outer","centre"):
                self.assertLessEqual(float(r[k+"_gauge_N"]),float(r[k+"_max_N"])+1e-8)
        with open(OUT/"linescale.csv") as f:
            for r in csv.DictReader(f):
                values = [float(r[k]) for k in ("min_N","p05_N","median_N","p95_N","max_N","full_N")]
                self.assertTrue((np.diff(values)>=-1e-5).all())
