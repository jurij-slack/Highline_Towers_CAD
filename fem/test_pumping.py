"""FEM 3.3c. Short integrations plus checks of the committed evidence."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from .pumping import run
from .pumping.air import Air
from .pumping.compare import audit, read
from .pumping.fit import CRESTS
from .pumping.model import OUT, occupied
from .pumping.static import reconstruct
from .validation.drag import coefficients, drag_step

COMMAND = [3.3,.55,2600.,.01,2.,.1,.35]


class Mechanics(unittest.TestCase):
    def test_equilibrium_and_passive_limit(self):
        m = occupied()
        h = m.advance(22000,pump=COMMAND[:-1]+[0.])[0]
        assert_allclose(h['foot_N'],74*9.81,atol=1e-6)
        assert_allclose(h['cell_A_N'],2431.933,atol=.001)
        self.assertLess(abs(h['ring_v_m_s']).max(),1e-8)
        for k in ('muscle_W','release_W','leash_N'):
            assert_array_equal(h[k],0.)

    def test_conservative_moving_leg(self):
        m = occupied(rubber_K=0,web_K=0)
        m.v[-1,2] = .7
        h = m.advance(25000,pump=COMMAND[:-1]+[0.])[0]
        self.assertGreater(np.ptp(h['foot_N']),10.)
        energy = sum(x for k,x in h.items() if k.endswith('_J'))
        self.assertLess(np.ptp(energy),1e-4)
        assert_array_equal(h['muscle_W'],0.)

    def test_unilateral_leg_and_force_plateau(self):
        m = occupied()
        for x in [-.05,0,.1,.4]:
            m.q[-1,2] = m.q[m.ring,2]+1.08-x
            h = m.advance(0,pump=COMMAND)[0]
            self.assertAlmostEqual(h['foot_N'][0],np.clip(9000*x,0,2600))
            energy = 4500*max(0,x)**2-4500*max(0,x-2600/9000)**2
            self.assertAlmostEqual(h['leg_J'][0],energy)
        with self.assertRaises(ValueError):
            m.advance(1,pump=[1.,.55,*COMMAND[2:]])

    def test_history_across_slip(self):
        m = occupied()
        other = occupied()
        command = [3.3,.55,2600.,.01,.225,.1,.35]
        h = m.advance(38000,pump=command)[0]
        for n in (6000,16500,450,15050):
            other.advance(n,pump=command)
        for field in ('q','v','memory'):
            assert_array_equal(getattr(m,field),getattr(other,field))
        self.assertGreater(h['web_branch_J'].max(),0)
        self.assertGreater(h['rubber_branch_J'].max(),0)
        self.assertTrue(np.all(h['foot_N'][23500:]==0.))
        self.assertGreater(h['release_W'].max(),0)
        self.assertGreater(h['leash_N'].max(),0)
        energy = sum(x for k,x in h.items() if k.endswith('_J'))
        work = np.trapezoid(h['foot_N'],x=h['reach_m'])
        self.assertLess(work,0)
        self.assertAlmostEqual(work,np.trapezoid(h['muscle_W'],dx=m.dt),places=5)
        loss = sum(np.trapezoid(h[k],dx=m.dt) for k in ('rubber_W','web_W','release_W'))
        self.assertAlmostEqual(energy[-1]-energy[0]+loss,work,delta=.01)

    def test_recover_contact_after_unloading(self):
        m = occupied()
        m.q[-1,2] = m.q[m.ring,2]+1.09
        h = m.advance(12000,pump=COMMAND)[0]
        self.assertEqual(h['foot_N'][0],0)
        self.assertGreater(h['foot_N'].max(),0)
        self.assertTrue(np.all(h['foot_N']>=0))
        self.assertTrue(np.all(h['release_W']==0))

    def test_air_matches_baseline_and_closes_at_shared_nodes(self):
        m = occupied()
        drag = Air(m)
        c = coefficients(m,.6,.03)
        assert_allclose(.6*drag.area.sum(axis=0),c)
        m.v[:,2] = np.linspace(-20,14,len(c))
        before = m.v.copy()
        p,loss = drag_step(m,c,.001)
        v = m.v.copy()
        m.v[:] = before
        assert_allclose(drag.step(m,.001,1),[p,loss])
        assert_allclose(m.v,v)
        rows = list(drag.rows())
        self.assertAlmostEqual(sum(x['loss_J'] for x in rows),loss)
        self.assertGreater(sum(x['over10_J'] for x in rows),0)

    def test_short_run_with_air(self):
        with tempfile.TemporaryDirectory() as dest, patch.object(run,'RUNS',Path(dest)):
            spec = dict(seconds=.52,release=.225)
            run.simulate('trial',**spec)
            with np.load(Path(dest)/'trial.npz') as data:
                r,e,s = json.loads(str(data['meta']))
                audit(r,data,s,spec)
                self.assertEqual([x['kind'] for x in e],['open'])
                self.assertGreater(r['air_J'],0)
                data = dict(data)
                data['total_J'][-1] += .1
                with self.assertRaises(ArithmeticError):
                    audit(r,data,s,spec)

    def test_asymmetric_equilibrium(self):
        nominal = reconstruct()
        self.assertAlmostEqual(nominal['loaded_N'],2431.933,places=3)
        unequal = reconstruct(1.,.7,1.62,1.62)
        self.assertAlmostEqual(unequal['loaded_N'],2213.15,places=1)
        self.assertGreater(unequal['loaded_B_m']-unequal['loaded_A_m'],.4)
        self.assertGreater(reconstruct(offset=-100)['empty_N'],1559.)


class Evidence(unittest.TestCase):
    def test_mesh_time_and_contacts(self):
        runs = {r['case']:r for r in read(OUT/'energy.csv')}
        for r in runs.values():
            self.assertEqual(r['passed'],'True')
            self.assertLessEqual(float(r['max_error_J']),2.5)
            self.assertLessEqual(float(r['momentum_Ns']),.001)
            self.assertLessEqual(float(r['max_foot_N']),2600)
            self.assertGreater(float(r['min_gap_m']),0)
        stages = ['B475_scaled_ascent','mesh_8_5','mesh_8_2.5']
        error = [float(runs[k]['max_error_J']) for k in stages]
        self.assertTrue(error[0]>error[1]>error[2])
        peaks = {x['case']:float(x['peak_N']) for x in read(OUT/'forecasts.csv')}
        self.assertLess(np.ptp([peaks[k] for k in stages+['mesh_16_5','mesh_32_5']]),20)
        contact = read(OUT/'transitions.csv')
        times = []
        for k in ['recontact','recontact_fine']:
            rows = [r for r in contact if r['case']==k]
            self.assertEqual([r['kind'] for r in rows],['open','land']*2+['open'])
            times.append([float(r['time_s']) for r in rows])
        assert_allclose(*times,atol=.001)

    def test_forecast_clocks(self):
        growth = read(OUT/'growth.csv')
        for r in read(OUT/'selected.csv'):
            event,law = r['event'],r['law']
            data = [x for x in growth if x['event']==event and x['law']==law]
            self.assertEqual([int(x['index']) for x in data],CRESTS[event])
            self.assertEqual(data[-1]['min_N'],'')
            self.assertLess(int(r['last_ms'])*.001,float(r['ascent_s']))
            self.assertLess(float(r['ascent_s']),float(r['upper_s']))
        for r in read(OUT/'comparison.csv'):
            self.assertEqual(int(r['n']),5)
