"""FEM 3.3b checks independent of local tower exports and long runs."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose

from .validation import run
from .validation.compare import filter_cell, modes
from .validation.drag import coefficients, drag_step
from .validation.records import decay, load, pulse, records, windows
from .validation.rig import OUT, fit_cut, fit_scale, prepare


class Exports(unittest.TestCase):
    def test_timebase_and_units(self):
        logs = records()
        self.assertEqual([len(r.y) for r in logs.values()], [6368,4590,5414,5964,4591])
        self.assertEqual([r.y.max() for r in logs.values()], [3540,3760,3120,3450,3610])
        b = logs['B']
        self.assertAlmostEqual(b.dt*4589,192)
        p = b.peaks
        k = list(p).index(475)
        e = pulse(b.y,b.dt,*p[k-1:k+2])
        self.assertAlmostEqual(e['width_s'],.779404,places=5)
        self.assertEqual(e['rebound_N'],3260)

    def test_reject_bad_units_or_missing_values(self):
        with tempfile.TemporaryDirectory() as dest:
            f = Path(dest)/'log.csv'
            for unit,force in [('N','1.2'),('kN','nan')]:
                f.write_text('a\nb\n12:17:23\n'+f'Unit={unit}\nMode=ABS\nSpeed=10\n'+
                             'k=v\n'*9+f'1.2\n{force}\n')
                with self.assertRaises(ValueError):
                    load(f)

    def test_decay(self):
        tails = {k:decay(a[1:]) for k,_,_,a in windows(records())}
        assert_allclose([tails['C'],tails['E']],[.13115836,.10069154],atol=1e-7)
        t = np.arange(24000)/1000
        y = 2210+300*np.exp(-.13*t/3.3)*np.cos(2*np.pi*t/3.3)
        p,a = modes(filter_cell(y))
        self.assertAlmostEqual(decay(a),.13,places=4)
        self.assertAlmostEqual(np.diff(p).mean(),3300,delta=5)


class Trees(unittest.TestCase):
    def test_inverse_and_terminal_force(self):
        m = prepare(excess=0)
        self.assertEqual(m.rig.c['run'],'B_4_56')
        self.assertAlmostEqual(m.standing['axial_N'][0],2431.933,places=3)
        self.assertAlmostEqual(fit_cut(),20.97411,places=5)
        m = prepare(excess=0,scale=fit_scale())
        h = m.advance(5000)[0]
        assert_allclose(h['cell_A_N'],2210,atol=1e-6)
        assert_allclose(h['leash_N'],74*9.81,atol=1e-6)
        self.assertGreater(abs(h['cell_A_N'][0]-h['A_N'][0]),.01)
        self.assertLess(abs(h['com_v_m_s']).max(),1e-9)

    def test_drag_subflow(self):
        m = prepare(release_kg=30, upward=3)
        c = coefficients(m,.6,.03)
        before = m.v.copy()
        p,loss = drag_step(m,c,.1)
        self.assertAlmostEqual(p,(m.mass@(m.v-before))[2])
        self.assertGreater(loss,0)
        self.assertAlmostEqual(loss,.5*m.mass@((before**2-m.v**2).sum(axis=1)))
        assert_allclose(m.v[-1,2],3/(1+.1*.36*3/74))
        assert_allclose(m.v[-3:-1],0,atol=1e-8)

    def test_full_rate_ledger(self):
        with tempfile.TemporaryDirectory() as dest, patch.object(run,'RUNS',Path(dest)):
            run.simulate(('test',dict(air=(.6,.03),seconds=.1,rubber_K=4800,upward=3,
                                      release_kg=30,web_K=120000)))
            with np.load(Path(dest)/'test.npz') as h:
                r = json.loads(str(h['report']))
                self.assertTrue(r['passed'])
                self.assertLess(r['max_error_J'],.1)
                energy = h['total_J']-r['initial_J']
                for key in ('rubber','web','air'):
                    d = h[key+'_work_J']
                    self.assertTrue(np.all(np.diff(d)>=0))
                    energy += d
                assert_allclose(h['error_J'],energy,atol=1e-9)

    def test_archived_screens_and_refinement(self):
        with (OUT/'energy.csv').open() as f:
            rows = {r['case']:r for r in csv.DictReader(f)}
        for r in rows.values():
            passed = float(r['max_error_J'])<=2.5 and float(r['momentum_Ns'])<=.001
            self.assertEqual(str(passed),r['passed'])
        with (OUT/'models.csv').open() as f:
            fits = {r['case']:float(r['delta7']) for r in csv.DictReader(f)}
        self.assertLess(abs(fits['elastic_32_5']),.001)
        self.assertAlmostEqual(fits['fit_32_5'],fits['train'],delta=.0005)
        self.assertAlmostEqual(fits['drag'],fits['drag_fine'],delta=.0001)
        self.assertLess(fits['drag'],fits['train'])
        with (OUT/'pulses.csv').open() as f:
            for r in csv.DictReader(f):
                self.assertEqual(rows[r['case']]['passed'],'True')
