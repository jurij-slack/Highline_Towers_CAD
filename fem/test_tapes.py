"""Static, dynamic and isolated material-contact checks for FEM 3.3d."""
import copy
import csv
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from .pumping.air import areas
from .pumping.model import occupied
from .tapes.model import CUT, EXTRA, SCALED, Tape, install, layout
from .tapes.modes import modes
from .tapes.static import catenary


HOLD = [3.3,.55,2600.,.01,100.,.1,0.]


class TapeTests(unittest.TestCase):
    def test_inventory(self):
        sides = layout(11)
        self.assertEqual(layout(11),sides)
        for n in (32,40,60):
            m = install(sides,n)
            ref = install(n=n)
            np.testing.assert_allclose(m.mass.sum(),ref.mass.sum())
            np.testing.assert_allclose(areas(m).sum(1),areas(ref).sum(1))
            for j,side,edges in zip((3,7),sides,m.bays):
                self.assertGreaterEqual(min(np.diff(edges)),4)
                self.assertTrue(all(3<=x<=5 for x in np.diff([0,*[t.main for t in side],CUT])))
                np.testing.assert_allclose(m.rest[j+1].cumsum()[edges[1:]-1],
                                           [*[t.backup for t in side],CUT*EXTRA],atol=1e-12)

    def test_bare(self):
        m = install(n=8)
        prior = occupied(n=8,scale=SCALED,cut=CUT)
        a,b = [x.advance(1000,pump=HOLD)[0] for x in (m,prior)]
        for key in a:
            np.testing.assert_array_equal(a[key],b[key])

    def test_invalid(self):
        for sides in [((Tape(1,1),),()),layout(mu=-1),layout(k=0),layout(clearance=-1),
                      ((Tape(1,2),Tape(2,1)),())]:
            with self.assertRaises(ValueError):
                install(sides)

    def test_catenary(self):
        for z in (0.,.6):
            errors = []
            for n in (8,16,32):
                exact,q,a,h = catenary(4,z,4.1,n)
                np.testing.assert_allclose(np.linalg.norm(np.diff(q,axis=0),axis=1),4.1/n)
                errors.append(np.linalg.norm(exact-q,axis=1).max())
                self.assertLess(abs(h/a-1),.01)
            self.assertTrue(np.all(np.diff(np.log2(errors))<-1.95))
        m = install(layout(11))
        for i,k in zip(m.bays[0],m.bays[0][1:]):
            q = m.q[m.nodes[4,i:k+1]][:,[0,2]]
            exact = catenary(*(q[-1]-q[0]),m.rest[4,i:k].sum(),k-i)[0]
            self.assertLess(np.linalg.norm(q-q[0]-exact,axis=1).max(),.006)

    def test_equilibrium_and_limits(self):
        for sides in (layout(11),layout(mu=0),layout(fixed=True),layout(mu=.25)):
            m = install(sides)
            before = m.tapes[:,2].copy()
            h = m.advance(2000,pump=HOLD)[0]
            self.assertLess(abs(m.v).max(),1e-7)
            self.assertLess(abs(h['cell_A_N']-h['cell_A_N'][0]).max(),1e-6)
            np.testing.assert_allclose(m.tapes[:,2],before,rtol=0,atol=1e-9)
            if sides[0][0].fixed or sides[0][0].mu==.25:
                np.testing.assert_allclose(before,[t.main for side in sides for t in side])

    def test_lateral_modes(self):
        m = install(layout())
        f,v = modes(m)
        self.assertTrue(.8<f[0]<.82)
        np.testing.assert_allclose(v.T @ (m.mass[:,None]*v),np.eye(len(f)),atol=1e-12)
        i = np.argmin(abs(f-7.73))
        m.q[:,1] += 1e-6*v[:,i]
        m.advance(1,pump=HOLD)
        np.testing.assert_allclose(m.v[:,1]/m.dt,-(2*np.pi*f[i])**2*v[:,i]*1e-6,atol=2e-8)

    def test_restart_and_loss(self):
        for props in (dict(mu=0),dict(mu=.05),dict(fixed=True)):
            m = install(layout(**props),elastic=True)
            m.v[m.nodes[3,8],1] = 2.
            twin = copy.deepcopy(m)
            h = m.advance(5000,pump=HOLD)[0]
            twin.advance(1200,pump=HOLD)
            twin.advance(3800,pump=HOLD)
            np.testing.assert_array_equal(m.q,twin.q)
            np.testing.assert_allclose(m.tapes,twin.tapes,atol=1e-12)
            loss = h['slip_loss'].cumsum()
            self.assertGreaterEqual(h['slip_loss'].min(),0.)
            if props.get('fixed'):
                self.assertEqual(m.tapes[:,7].sum(),0.)
            elif props['mu']:
                self.assertGreater(loss[-1],1e-6)
            else:
                self.assertEqual(loss[-1],0.)
                self.assertGreater(m.tapes[:,7].sum(),0.)
            E = sum(v for k,v in h.items() if k.endswith('_J'))
            self.assertLess(abs(E-E[0]+loss).max(),1e-4)
            self.assertLess(abs(h['tape_J']-h['tape_J'][0]+loss+
                                (h['main_work']+h['backup_work']).cumsum()).max(),1e-6)

    def test_isolated_transfer(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/'contact'
            subprocess.run(['g++','-std=c++17','-O2','-o',path,
                            Path(__file__).parent/'tapes/check.cpp'],check=True)
            subprocess.run([path],check=True)

    def test_archived_study(self):
        from .tapes.model import OUT
        from .tapes.run import cases
        with (OUT/'energy.csv').open() as f:
            rows = {r['case']:r for r in csv.DictReader(f)}
        self.assertEqual(set(rows),set(cases()))
        for name,row in rows.items():
            self.assertEqual(row['passed'],'True',name)
            self.assertLess(float(row['error_J']),2.5)
            self.assertLess(float(row['momentum_Ns']),.001)
            self.assertLess(float(row['contact_J']),.001)
            loss = sum(float(row[k+'_J']) for k in ('web','rubber','air','friction','release'))
            work = float(row['active_J'])+float(row['drive_J'])
            self.assertAlmostEqual(float(row['delta_J'])+loss-work,float(row['final_J']),places=5)
            if name.startswith('elastic_'):
                self.assertEqual(loss,0.)
        with (OUT/'pumping.csv').open() as f:
            pump = {r['case']:r for r in csv.DictReader(f)}
        self.assertAlmostEqual(float(pump['legacy']['speed_m_s']),28.846,places=3)
        self.assertEqual(float(pump['ascent_locked']['travel_m']),0.)
        self.assertGreater(float(pump['ascent_free']['knots']),0.)
        self.assertEqual(float(pump['ascent_free']['friction_J']),0.)
        for k in ('error_J','contact_J'):
            a,b,c = (float(rows[x][k]) for x in ('ascent_i11','grid_40_5','grid_40_2.5'))
            self.assertTrue(a>b>c)
