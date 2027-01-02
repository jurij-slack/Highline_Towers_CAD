"""Short checks independent of local run archives."""
from copy import deepcopy
import pickle
import unittest

import numpy as np

from .pumping.air import Air
from .remount.model import Mount, prepare
from .remount.records import intervals, observed, records
from .remount.run import integrate


def turning(**kw):
    # Synthetic lower turn. Set branch strains before changing the clock.
    m,p = prepare(seed=11,n=32,posture='hang',excess=500,release=0,**kw)
    m.advance(0,pump=p)
    m.start = 2000
    m.mount.state[8] = 2
    return m,p


class RemountTests(unittest.TestCase):
    def test_equilibrium(self):
        for seed in (0,11):
            for posture,key in [('hang','leash_N'),('seat','seat_N')]:
                m,p = prepare(seed=seed,n=32,posture=posture,excess=0)
                h = m.advance(3000,pump=p)[0]
                np.testing.assert_allclose(h[key],74*9.81,atol=1e-6)
                np.testing.assert_allclose(h['cell_A_N'],2210.16,atol=.1)
                self.assertLess(abs(m.v).max(),1e-7)
                self.assertFalse(h['foot_N'].any())

    def test_recover_hanging(self):
        a,p = turning(rebound=0)
        b = pickle.loads(pickle.dumps(a))
        del b.mount
        x,y = [m.advance(5000,pump=p)[0] for m in (a,b)]
        for k in y:
            np.testing.assert_array_equal(x[k],y[k])
        self.assertFalse(x['hand_N'].any())

    def test_contact_restart(self):
        m,p = turning(wait=.1)
        air = Air(m)
        ref,drag = deepcopy((m,air))
        # Keep the 2 ms integration and split clocks fixed. Serialize near
        # hand capture, inside the pull, near clearance and during seating.
        for i in range(900):
            if i in (49,51,200,600,625,690,800):
                m,air = pickle.loads(pickle.dumps((m,air)))
            for model,flow in [(m,air),(ref,drag)]:
                flow.step(model,.001,1)
                model.advance(200,pump=p)
                flow.step(model,.001,1)
        for k in ('q','v','tapes','memory'):
            np.testing.assert_array_equal(getattr(m,k),getattr(ref,k))
        np.testing.assert_array_equal(m.mount.state,ref.mount.state)
        np.testing.assert_array_equal(air.stats,drag.stats)
        self.assertGreater(m.mount.info()['seated'],m.mount.info()['grab'])
        self.assertGreater(m.advance(0,pump=p)[0]['seat_N'][0],0.)

    def test_work_and_transfer(self):
        m,p = turning(wait=.1)
        _,r = integrate(m,p,1.8,air=False)
        self.assertTrue(r['passed'])
        for key in ('hand','seat','leash'):
            self.assertLess(r[key+'_defect_J'],.001)
            self.assertLess(r[key+'_step_N'],5)
            self.assertGreater(r[key+'_N'],100)
        self.assertLess(r['error_J'],.01)
        self.assertLess(r['momentum_Ns'],1e-7)

    def test_missed_grip_and_state_gate(self):
        for kw in [dict(reach=.9),dict(rebound=2),dict(wait=1.5)]:
            m,p = turning(**kw)
            h = m.advance(8000,pump=p)[0]
            self.assertEqual(m.mount.info()['turns'],1)
            self.assertFalse(h['hand_N'].any())
        for kw in [dict(duration=0),dict(seat_c=-1),dict(speed=-1),dict(cap=np.inf)]:
            with self.assertRaises(ValueError):
                Mount(**kw).checked(m)

    def test_conservative_seat(self):
        m,p = prepare(posture='seat',n=32,rubber=0,web=0,free=True,seat_c=0)
        _,r = integrate(m,p,.18,air=False)
        self.assertLess(r['error_J'],1e-5)
        self.assertEqual(r['eye_loss'],0)
        self.assertEqual(r['hand_N'],0)

    def test_signed_work_and_damping(self):
        m,p = turning(wait=.1)
        plus = minus = 0.
        for _ in range(18):
            h = m.advance(10000,pump=p)[0]
            z = h['com_z_m']-h['ring_z_m']
            v = h['com_v_m_s']-h['ring_v_m_s']
            arm = h['active_N']*v
            np.testing.assert_allclose(arm,h['pull_W'],atol=1e-8)
            np.testing.assert_allclose((h['active_N']-h['hand_N'])*v,h['grip_W'],atol=1e-8)
            self.assertAlmostEqual(np.trapezoid(arm,dx=m.dt),
                                   np.trapezoid(h['active_N'],z),delta=1e-4)
            self.assertGreaterEqual(min(h['seat_N']),0.)
            for k in ('grip_W','cushion_W','lateral_W'):
                self.assertGreaterEqual(min(h[k]),-1e-10)
            plus += np.trapezoid(np.maximum(0,arm),dx=m.dt)
            minus += np.trapezoid(np.minimum(0,arm),dx=m.dt)
        self.assertGreater(plus,0)
        self.assertLess(minus,0)

    def test_records(self):
        data = records()
        rows = list(intervals(data))
        self.assertEqual(sum(r['hypothesis']=='possible remount' for r in rows),11)
        tails = list(observed(data))
        self.assertEqual(len(tails),8)
        self.assertAlmostEqual(tails[3]['delta_from_2'],.13115836,places=7)
        self.assertTrue(all(r['first_ratio']<r['tail_ratio'] for r in tails))
