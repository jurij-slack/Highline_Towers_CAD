"""Small independent checks on the 3.3e tangent, bodies and observation channels."""
import copy
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from .tapes.modes import modes
from .tapes.run import integrate
from .vibration.model import Modes, build, tangent
from .vibration.response import Response, loads

HOLD = [3.3,.55,2600.,.01,100.,.1,0.]


class VibrationTests(unittest.TestCase):
    def test_inventory(self):
        for empty in (False,True):
            for excess in (.01,.05):
                a,b = [build(s,empty=empty,excess=excess) for s in (0,11)]
                self.assertAlmostEqual(a.mass.sum(),b.mass.sum())
                np.testing.assert_allclose(a.rest.sum(1),b.rest.sum(1))
                self.assertEqual(len(b.tapes),8)
                for j,edges in zip((4,8),b.bays):
                    gaps = np.add.reduceat(b.rest[j],edges[:-1])/(1+excess)
                    self.assertTrue(np.all((gaps>=3)&(gaps<=5)))
                if empty:
                    with self.assertRaises(ValueError):
                        a.advance(1)

    def test_planar_and_guided(self):
        a,b = [build(n=40,shear=k) for k in (None,3000.)]
        f,_ = modes(a)
        d = Modes(a,3)
        y = d.f[d.parts[1]>.99]
        np.testing.assert_allclose(y,f[:len(y)],atol=2e-7)
        for m in (a,b):
            m.v[m.ring,2] = .1
        ha,hb = [m.advance(2000,pump=HOLD)[0] for m in (a,b)]
        for k in ha:
            np.testing.assert_array_equal(ha[k],hb[k])
        np.testing.assert_array_equal(a.q,b.q)

    def test_frictionless_curvature(self):
        # Difference restoring forces through a moving footpoint.
        m = build(11,n=40,law='free')
        K,free = tangent(m)
        d = Modes(m,4)
        np.testing.assert_allclose(d.V.T@(np.repeat(m.mass,3)[:,None]*d.V),
                                   np.eye(len(d.f)),atol=1e-10)
        v = d.V[:,2].reshape(-1,3)
        self.assertGreater(d.parts[0,2],.2)
        a,b = copy.deepcopy(m),copy.deepcopy(m)
        # Reproject all labels before the first kick.
        for x,e in [(a,3e-5),(b,-3e-5)]:
            x.q += e*v
            for eye in x.tapes:
                j,k = map(int,eye[:2])
                pitch = x.rest[j,0]
                i = int(eye[2]/pitch)
                left,right = x.q[x.nodes[j,i:i+2]]
                r = right-left
                eye[2] = pitch*(i+(x.q[k]-left)@r/(r@r))
            x.advance(1,pump=HOLD)
        acc = ((a.v-b.v)*m.mass[:,None]/(6e-5*m.dt)).ravel()
        expected = -K@v.ravel()
        np.testing.assert_allclose(acc[free],expected[free],atol=.003,rtol=.003)

    def test_rotation(self):
        # Remove the gravity/guide-dependent loads, leaving all trusses and eyes.
        a = build(11,n=40)
        a.rig.g = 0.
        a.start = 2000
        a.v[a.nodes[4,10]] = [.01,.25,-.02]
        b = copy.deepcopy(a)
        R = Rotation.from_rotvec([.3,.5,-.4]).as_matrix()
        b.q[:] = a.q@R
        b.v[:] = a.v@R
        ha,hb = [m.advance(400,pump=[3.3,.55,2600.,.01,0.,.1,0.])[0] for m in (a,b)]
        np.testing.assert_allclose(a.q@R,b.q,atol=1e-10)
        for side in 'AB':
            def pull(h):
                return np.column_stack([h[f'{side}_{axis}_N'] for axis in 'ENU'])
            np.testing.assert_allclose(pull(ha)@R,pull(hb),atol=2e-7)
        np.testing.assert_allclose(a.tapes[:,2],b.tapes[:,2],atol=1e-10)

    def test_shear_and_leash(self):
        for gap in (1.06,-1.23):
            m = build(11,n=40)
            m.q[-1] = m.q[m.ring]+[0,.01,gap]
            control = [3.3,.55,2600.,.01,.003 if gap>0 else 0.,.1,0.]
            if gap<0:
                m.start = 2000
            stats,_,_ = integrate(m,20,control,air=False)
            self.assertLess(stats['momentum_Ns'],1e-8)
            self.assertLess(stats['error_J'],.01)
            self.assertLess(m.v[-1,1],0)

    def test_static_recovery(self):
        for empty in [False,True]:
            d = Modes(build(n=40,empty=empty),4)
            r = Response(d,.01)
            H = r.evaluate([0,2.])
            np.testing.assert_allclose(H[:4,0].real,r.static,atol=1e-10)
            np.testing.assert_allclose(H[4],(H[0]+H[1])/np.sqrt(2))
            np.testing.assert_allclose(H[:4,0,-6:].reshape(4,2,3).sum(1),
                                       loads(d.m).reshape(-1,3,4).sum(0).T,atol=1e-7)

    def test_parametric_screen(self):
        from .vibration.parametric import exponent
        self.assertAlmostEqual(exponent(.25,.5,0),0.,places=6)
        self.assertAlmostEqual(exponent(.25,.5,.04),.04*2*np.pi*.25/4,places=5)
        self.assertEqual(exponent(.25,.3,.04),0.)

    def test_study(self):
        from .vibration.response import cases as linear
        from .vibration.run import cases
        from .vibration.statistics import read
        energy = {r['case']:r for r in read('energy.csv')}
        self.assertEqual(set(energy),set(cases()))
        for k,r in energy.items():
            self.assertLess(float(r['error_J']),2.5,k)
            self.assertLess(float(r['contact_J']),.001,k)
            self.assertLess(float(r['momentum_Ns']),.001,k)
            loss = sum(float(r[key+'_J']) for key in ('web','rubber','air','friction','release'))
            work = float(r['active_J'])+float(r['drive_J'])
            self.assertAlmostEqual(float(r['delta_J'])+loss-work,float(r['final_J']),places=4)
        for row in read('motion.csv'):
            if row['case'].startswith('mode'):
                self.assertLess(abs(float(row['relative_error'])),1e-5)
        response = read('response.csv')
        self.assertEqual(len(response),6*len(linear()))
        self.assertEqual({row['case'] for row in response},set(linear()))
