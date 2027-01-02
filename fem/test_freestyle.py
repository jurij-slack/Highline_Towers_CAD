"""Small coupled checks, independent of stored 3.4 output."""

import pickle
import unittest
from copy import deepcopy

import numpy as np

from .coupled.line import clone
from .coupled.solver import Options, Solver
from .freestyle.model import prepare
from .freestyle.run import Monitor
from .guys import Guys
from .study21 import configurations


class Installed(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ts, cls.m = prepare()

    def test_inventory_and_stationarity(self):
        for towers, m in [(self.ts, self.m), prepare(empty=True)]:
            self.assertEqual(m.rig.c["run"], "B_4_60_m2")
            self.assertAlmostEqual(m.cut, 20.794857872, places=7)
            self.assertLess(m.q[-2, 2], -0.1)
            self.assertEqual(len(m.tapes), 8)
            self.assertAlmostEqual(m.rest[4].sum(), m.cut * 1.025)
            s = Solver(towers, m, Options(step_us=250))
            r = s.step()[0]
            self.assertLess(abs(r.line.v).max(), 1e-7)
            for t, p in zip(towers, r.states):
                np.testing.assert_array_equal(t.q0, p.q)
            self.assertLess(abs(r.data[1][:, :, 9]).max(), 1e-9)

    def test_rejected_state_is_private(self):
        original = self.m.tapes.copy()
        trial = clone(self.m)
        trial.mount.state[8] = 3
        trial.tapes[0, 2] += 0.2
        trial.advance(10)
        self.assertEqual(self.m.mount.state[8], 0)
        np.testing.assert_array_equal(original, self.m.tapes)
        self.assertFalse(np.shares_memory(trial.tapes, self.m.tapes))
        self.assertEqual(self.m.start, 0)
        self.assertFalse(self.m.memory.any())

    def test_restart_and_reciprocity(self):
        m = deepcopy(self.m)
        m.command[4] = 0.0
        m.v[-1, 1] = 0.15
        s = Solver(self.ts, m, Options(step_us=250, window=2))
        audit = Monitor(s)
        audit.rigid = False
        audit.record(s.line, s.states)
        for _ in range(24):
            for r in s.step():
                audit.record(r.line, r.states, r)
        other, ledger = pickle.loads(pickle.dumps((s, audit)))
        for solver, log in [(s, audit), (other, ledger)]:
            for r in solver.step():
                log.record(r.line, r.states, r)
            self.assertLess(max(log.worst["momentum_error"]), 0.001)
            self.assertLess(max(log.worst["cancel"]), 1.0e-10)
            self.assertLess(log.worst["error"], 0.01)
            self.assertGreater(log.sums["air"][1], 0.0)
        for k in ("q", "v", "tapes", "memory"):
            np.testing.assert_array_equal(getattr(s.line, k), getattr(other.line, k))
        for a, b in zip(s.states, other.states):
            for k in ("q", "v", "soil", "y"):
                np.testing.assert_array_equal(getattr(a, k), getattr(b, k))
        np.testing.assert_array_equal(s.line.mount.state, other.line.mount.state)
        for k in audit.sums:
            np.testing.assert_array_equal(audit.sums[k], ledger.sums[k])

    def test_all_polyester(self):
        c = configurations()["D"][0]
        c["guy"]["webbing_id"] = 65
        guys = Guys(c, [("test", "A", np.array([10.0, 0.0, 0.0]))], np.zeros((1, 3)))
        _, k, g = guys.evaluate(np.zeros((1, 3)))
        self.assertGreater(k[0, 0, 0], 1000.0)
        self.assertLess(g["test"]["closure_m"], 1.0e-10)
