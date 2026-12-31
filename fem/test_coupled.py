"""Short mechanical checks. Six-second archive tests live in coupled.audit."""
import unittest
import pickle
from unittest.mock import patch

import numpy as np

from .bounce.study import cases
from .coupled.line import advance,clone,install,trajectory,dual
from .coupled.solver import Options,Solver
from .coupled.verify import oscillator
from .dynamics.transient import integrate
from .fall.model import Model,settings


class Reduced(unittest.TestCase):
    def test_reference(self):
        for m,k in ((1,1),(.01,100),(100,.01)):
            a,b=(oscillator(m,k,n) for n in (50,100))
            self.assertLess(b["position"],.3*a["position"])
            self.assertLess(b["monolithic"],1e-9)
            self.assertLess(b["energy"],.003)
            self.assertGreater(b["support_fraction"],0)

    def test_prescribed_and_rigid(self):
        from .bounce.model import Run
        for speed in (0.,.04):
            l=Run(cases()["standing"])
            m=Model(settings())
            heads=np.zeros((2,8,3))
            heads[:,0]=l.q[-3:-1]@l.basis
            heads[:,6:]=speed
            boundary,_=trajectory(l,heads,1000)
            h=m.integrate(m.q.copy(),np.zeros_like(m.q),1000,heads=boundary)[0]
            _,(b,_,_,_)=advance(l,heads,1000)
            for k in ("A_E_N","B_U_N","ring_v_m_s","line_K_J"):
                np.testing.assert_allclose(h[k],b[k],atol=1e-10)


class Installed(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t,cls.l=install(cases()["both"])

    def test_transport(self):
        l=self.l
        data=np.random.default_rng(42).normal(size=(2,8,3))*.11
        for a,t in zip(data,self.t):
            a[:2]=t.X[0]+t.u[0]-l.origin,t.R[0]@t.arm
        b,m=trajectory(l,data,20)
        for j,t in enumerate(self.t):
            q,v,a=data[j,2:].reshape(3,6)
            x=t.interface(q,v,a)
            enu=b[0,:,j]@l.basis
            enu[0]+=l.origin
            np.testing.assert_allclose(enu,x,atol=1e-10)
        _,(_,w,p,_)=advance(clone(l),data,20)
        self.assertLess(abs(w[:,:,9]+p).max(),1e-9)

    def test_prescribed_force(self):
        t=self.t[0]
        block=Solver(self.t,self.l,Options(newton=.0001)).blocks[0]
        s=block.start()
        f=t.force+[1,3,7]
        z=list(integrate(t,np.array([t.force,f]),2000))[-1]
        # Generalized loads at each endpoint, including updated offset.
        def load(q,force):
            return (t.evaluate(q,np.zeros(3),t.history)[0]-t.evaluate(q,force,t.history)[0])[:6]
        mean=(load(s.q,t.force)+load(z[0],f))/2
        trial=s
        for _ in range(6):
            trial,_=block.solve(s,.0005,mean,trial.acc)
        np.testing.assert_allclose(trial.q,z[0],atol=2e-9)

    def test_stationary(self):
        l=clone(self.l)
        l.control=l.control.copy()
        l.control[0]=1e15
        s=Solver(self.t,l)
        for _ in range(20):
            r=s.step()[0]
            self.assertLess(abs(r.line.q-l.q).max(),1e-9)
            self.assertLess(abs(r.states[0].v).max(),1e-8)

    def test_rollback_restart(self):
        s=Solver(self.t,clone(self.l))
        s.line.v[0,2]=.3
        old=pickle.dumps((s.states,s.line.q,s.line.v,s.line.memory,s.line.off))
        with patch.object(s.blocks[1],"solve",side_effect=ArithmeticError):
            with self.assertRaises(ArithmeticError):
                s.step()
        self.assertEqual(old,pickle.dumps((s.states,s.line.q,s.line.v,s.line.memory,s.line.off)))
        s.step()
        checkpoint=pickle.dumps((s.states,s.line))
        r=s.step()[0]
        other=Solver(self.t,self.l)
        other.states,other.line=pickle.loads(checkpoint)
        z=other.step()[0]
        for x,y in zip(r.states,z.states):
            np.testing.assert_allclose(x.soil,y.soil,atol=1e-12)
            np.testing.assert_allclose(x.v,y.v,atol=1e-10)
        np.testing.assert_array_equal(r.line.memory,z.line.memory)
        np.testing.assert_array_equal(r.line.q,z.line.q)
