"""Small production-block benchmarks with independent piecewise exact motion."""

import numpy as np
from scipy import sparse

from ..dynamics.model import Tower
from ..fall.model import intervals
from .solver import Block, Options


def cable(length=1., EA=1000., mass=1., n=1, curve=None, preload=0., arm=(0., 0., 0.)):
    """Minimal packed tower. One mobile attachment, n-1 particles, fixed origin."""
    t = Tower.__new__(Tower)
    t.ng, t.ns, t.nn, t.nb, t.nc = 1, n, 1, 0, 0
    t.nd = 6 + 3*(n-1)
    t.outsize = n + 3 + 13
    t.zero = t.q0 = np.zeros(t.nd)
    t.history = np.empty((0, 4))
    t.pair = np.empty((0, 2), int)
    t.port = np.eye(3, t.nd)
    t.force = np.array([-preload, 0., 0.])
    poly = np.zeros((1, 6)) if curve is None else intervals(curve)
    d = np.zeros((n, 3))
    d[:, 0] = length*(1 + preload/EA)
    d[0] += arm
    t.inputs = [
        np.array([1, 0, 1, n, 0, 0, len(poly), 0, 0], np.int32),
        np.array([0., 1., 1., 0., 1., *np.zeros(6)]),
        np.r_[np.eye(3).ravel(), np.zeros(4)][None, :],
        np.empty((0, 22)),
        np.r_[0., arm, length, EA if curve is None else 0., mass, d.ravel()][None, :],
        poly, np.empty((0, 3)), np.empty((0, 18))
    ]
    t.M = mass*sparse.eye(t.nd, format="csc")
    t.S = t.pattern()
    t.K = t.tangent(t.q0, t.force, t.history)
    return t


def oscillator(resolution, cycles=3, rule="gradient", mass=1., k=1000., speed=1.):
    # Constant outward load. Start at zero extension on entry into tension.
    w = np.sqrt(k/mass)
    load = .6*mass*w*speed
    taut = (2*np.pi - 2*np.arctan(speed*w*mass/load))/w
    period = taut + 2*speed*mass/load
    h = period/resolution
    t = cable(EA=k, mass=mass)
    b = Block(t, 0., Options(damping=0., newton=1e-9, guy_rule=rule))
    s = b.start()
    s.v = t.zero.copy()
    s.v[0] = -speed
    force = np.array([-load, 0., 0., 0., 0., 0.])
    error = drift = iters = 0
    for i in range(1, cycles*resolution+1):
        s, it = b.solve(s, h, force, s.acc)
        time = i*h % period
        if time <= taut:
            exact = load/k*(1-np.cos(w*time)) + speed/w*np.sin(w*time)
        else:
            flight = time-taut
            exact = -speed*flight + load/(2*mass)*flight**2
        x = -s.q[0]
        energy = .5*mass*s.v[0]**2 + .5*k*max(x, 0.)**2 - load*x
        error = max(error, abs(x-exact))
        drift = max(drift, abs(energy-.5*mass*speed**2))
        iters = max(iters, it)
    return dict(rule=rule, steps=resolution, cycles=cycles, kg=mass, k_N_m=k, speed=speed,
                dt_s=h, max_error_m=error, max_drift_J=drift, max_newton=iters)


def rotating(steps=500):
    # The second interval ends at the barycentre and stays slack throughout.
    # Only the two mobile particles carry inertia.
    t = cable(n=2, preload=20.)
    t.inputs[4][0, -3] = -.51
    t.force[:] = 0
    t.K = t.tangent(t.q0, t.force, t.history)
    b = Block(t, 0., Options(damping=0., newton=1e-10))
    s = b.start()
    speed = np.sqrt(.51*20.)
    s.v = t.zero.copy()
    s.v[1], s.v[7] = -speed, speed
    initial = np.array([[-.51, 0., 0.], [.51, 0., 0.]])
    worst = np.zeros(4)
    for _ in range(steps):
        s, _ = b.solve(s, .004, np.zeros(6), s.acc)
        x = initial + s.q.reshape(3, 3)[::2]
        v = s.v.reshape(3, 3)[::2]
        assert s.y[1] == 0
        momentum = np.linalg.norm(v.sum(0))
        angular = np.linalg.norm(np.cross(x, v).sum(0) - [0., 0., 1.02*speed])
        length = np.linalg.norm(x[1]-x[0])
        energy = .5*(v*v).sum() + 500*(length-1)**2
        worst = np.maximum(worst, [momentum, angular, abs(energy-speed**2-.2), abs(length-1.02)])
    return worst


def distributed(n=8, h=.00125, rule="gradient"):
    # Same 4 m strand, 1 kg/m. Half a particle at the mobile end.
    L = 4/n
    t = cable(length=L, mass=L, n=n, preload=10.)
    t.M = sparse.diags([L/2]*6+[L]*(t.nd-6), format="csc")
    b = Block(t, 0., Options(damping=0., newton=1e-9, guy_rule=rule))
    s = b.start()
    s.v = t.zero.copy()
    s.v[np.r_[0, 6:t.nd:3]] = np.cos(np.arange(n)*np.pi/(2*n))
    load = t.port.T@t.force

    def energy(s):
        return .5*s.v@(t.M@s.v) + s.y[-6] - load@s.q

    start = energy(s)
    drift = switches = peak = 0
    for _ in range(round(1/h)):
        before = s.y[:n] > 0
        s, _ = b.solve(s, h, load[:6], s.acc)
        switches += np.count_nonzero(before != (s.y[:n] > 0))
        drift = max(drift, abs(energy(s)-start))
        peak = max(peak, s.y[:n].max())
    return dict(rule=rule, intervals=n, dt_s=h, switches=switches, peak_N=peak, max_drift_J=drift)


def main():
    from .audit331 import OUT
    from .restart import verify
    from .verify import table

    rules = ("trapezoid", "gradient")
    grid = ((1., 1000., 1.), (.1, 4e5, 5.), (12., 500., .25))
    rows = [oscillator(r, mass=m, k=k, speed=v, rule=rule)
            for m, k, v in grid for rule in rules for r in (50, 100, 200)]
    rows.extend(oscillator(50, cycles=100, rule=rule) for rule in rules)
    table("transition", rows, OUT)
    table("distributed", [distributed(n, h, rule) for n in (4, 8, 16)
                          for h in (.00125, .000625) for rule in rules], OUT)
    table("rotation", [dict(zip(("P_Ns", "L_Nms", "E_J", "length_m"), rotating()))], OUT)
    table("restart", [verify(name) for name in ("standing", "both", "b150")], OUT)


if __name__ == "__main__":
    main()
