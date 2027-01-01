"""Waveform iteration with a terminal-mass preconditioner and impulse Newmark."""

from dataclasses import dataclass, replace
from time import perf_counter

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from ..dynamics.transient import rayleigh
from .line import advance, clone


@dataclass(frozen=True)
class Options:
    step_us: float = 500
    window: int = 1  # structural steps per coupling iteration
    damping: float = 0.01
    newton: float = 0.001
    force: float = 0.002
    work: float = 2e-6
    velocity: float = 2e-6
    iterations: int = 8
    retries: int = 4
    rigid_replay: bool = False
    structural_work_J: float | None = 0.05
    guy_rule: str = "gradient"


@dataclass
class State:
    q: np.ndarray
    v: np.ndarray
    acc: np.ndarray  # interval mean, predictor only
    soil: np.ndarray
    r: np.ndarray
    y: np.ndarray
    parts: np.ndarray
    applied: np.ndarray
    error: float = 0
    work_change: float = 0
    anchor_change: np.ndarray | None = None


class Block:
    def __init__(self, t, mass, opt):
        self.t, self.opt = t, opt
        if opt.guy_rule not in ("gradient", "trapezoid"):
            raise ValueError("Unknown guy integration rule")
        self.gradient = opt.guy_rule == "gradient" and getattr(t, "ng", 0) > 0
        alpha, beta = rayleigh(opt.damping)
        self.C = alpha * t.M + beta * t.K
        B = t.port[:, :6]
        self.add = mass * (B.T @ B)
        self.cache = {}

    def __getstate__(self):
        # SuperLU factors are not serializable. Preserve the actual last
        # modified Newton matrix, even following slip or a tangent refresh.
        cache = {dt: (a, k) for dt, (a, k, _) in self.cache.items()}
        return vars(self) | {"cache": cache}

    def __setstate__(self, state):
        self.__dict__.update(state)
        self.cache = {dt: (a, k, splu(k)) for dt, (a, k) in self.cache.items()}

    def start(self):
        t = self.t
        parts = np.empty(4)
        r, h, y = t.evaluate(t.q0, np.zeros(3), t.history, parts=parts)
        return State(t.q0, t.zero, t.zero, h, r, y, parts, t.port[:, :6].T @ t.force)

    def solve(self, s, dt, force, guess):
        # 2 M (v1-v0)/dt + C (v0+v1) + R0+R1 + change = 2 mean(B^T F)
        # Freeze the line response except for the leading terminal inertia.
        t = self.t
        if dt not in self.cache:
            added = sparse.block_diag((self.add, sparse.csc_matrix((t.nd - 6, t.nd - 6))))
            A = (4 / dt**2 * (t.M + added) + 2 / dt * self.C).tocsc()
            effective = A + t.K
            self.cache[dt] = A, effective, splu(effective)
        A, _, lu = self.cache[dt]
        pred = s.q + dt * s.v
        x = pred + (0.5 * dt**2) * guess
        rhs = s.r + 2 * (self.C @ s.v)
        rhs[:6] -= 2 * (force + self.add @ guess[:6])
        parts = np.empty(4)
        for it in range(32):
            r, h, y = t.evaluate(x, np.zeros(3), s.soil, parts=parts)
            residual = r + rhs + A @ (x - pred)
            anchor = None
            if self.gradient:
                change, anchor, _ = t.guy_step(s.q, x)
                residual += change
            err = np.max(abs(residual)) * 0.5
            if err < self.opt.newton:
                acc = (2 / dt**2) * (x - pred)
                v = s.v + dt * acc
                applied = force + self.add @ (guess[:6] - acc[:6])
                work = 0.5 * change @ (x - s.q) if self.gradient else 0.0
                return State(x, v, acc, h, r, y, parts, applied, err, work, anchor), it
            if it in (9, 18, 26):
                effective = A + t.tangent(
                    x, np.zeros(3), s.soil, False, 3e-8, guy_start=s.q if self.gradient else None
                )
                lu = splu(effective)
                self.cache[dt] = A, effective, lu
            x -= lu.solve(residual)
        raise ArithmeticError(("Newmark residual", err))


@dataclass
class Accepted:
    line: object
    states: list
    data: tuple
    iterations: int
    mismatch: np.ndarray
    speed_error: float


class Solver:
    def __init__(self, towers, line, opt=Options()):
        self.opt = opt
        self.n = round(opt.step_us / line.c["step_us"])
        if (
            self.n < 1
            or abs(self.n * line.c["step_us"] - opt.step_us) > 1e-8
            or min(opt.window, opt.iterations, opt.force, opt.work, opt.velocity, opt.newton) <= 0
            or (opt.structural_work_J is not None and opt.structural_work_J <= 0)
            or opt.retries < 0
            or opt.damping < 0
        ):
            raise ValueError("Check clocks and solver parameters")
        self.blocks = [
            Block(t, 0.0 if opt.rigid_replay else m, opt) for t, m in zip(towers, line.mass[-3:-1])
        ]
        self.origin = [(t.X[0] + t.u[0] - line.origin, t.R[0] @ t.arm) for t in towers]
        self.line = line
        self.states = [b.start() for b in self.blocks]
        self.line_time = self.structure_time = 0.0
        self.rejected = self.newton = self.max_newton = self.solves = 0

    def trial(self, line, initial, n, count):
        dt = n * line.dt
        opt = self.opt
        wave = None
        previous = None
        for iteration in range(1, opt.iterations + 1):
            now = perf_counter()
            # New trial owns every mutable line field. Structural states are
            # immutable inputs, including the previous soil return map.
            current = clone(line)
            before = initial
            loads = []
            result = []
            ok = wave is not None
            guesses = []
            velocities = []
            for k in range(count):
                guesses.append([s.acc for s in (wave[k] if wave else initial)])
                heads = []
                for (origin, arm), s, a in zip(self.origin, before, guesses[k]):
                    heads.append([origin, arm, s.q[:3], s.q[3:6], s.v[:3], s.v[3:6], a[:3], a[3:6]])
                mean, data = advance(current, heads, n, opt.rigid_replay)
                loads.append(mean)
                if wave:
                    mismatch = mean - np.array([s.applied for s in wave[k]])
                    speeds = data[3][:, 1]
                    dv = abs(speeds - previous[k]).max()
                    work = np.abs(
                        [
                            f @ (end.q - start.q)[:6]
                            for f, start, end in zip(mismatch, before, wave[k])
                        ]
                    )
                    ok &= (
                        abs(mismatch).max() < opt.force
                        and np.max(work) < opt.work
                        and dv < opt.velocity
                    )
                    result.append(Accepted(current, wave[k], data, iteration, mismatch, dv))
                    before = wave[k]
                else:
                    # Constant acceleration extrapolation through the window.
                    before = [
                        replace(s, q=s.q + dt * s.v + 0.5 * dt**2 * s.acc, v=s.v + dt * s.acc)
                        for s in before
                    ]
                if k + 1 < count:
                    current = clone(current)
                velocities.append(data[3][:, 1])
            self.line_time += perf_counter() - now
            if ok:
                # A converged force residual alone cannot detect spurious
                # work at a guy slack transition. Check restoring work before
                # committing, with the friction estimate used by the ledger.
                if opt.structural_work_J is not None:
                    start = initial
                    for end in wave:
                        for p, s in zip(start, end):
                            delta = s.y[-6] + s.y[-5] - p.y[-6] - p.y[-5]
                            defect = delta + s.y[-4] - 0.5 * (s.r + p.r) @ (s.q - p.q)
                            defect -= s.work_change
                            if abs(defect) > opt.structural_work_J:
                                raise ArithmeticError(("Structural work", line.start, defect))
                        start = end
                return result
            previous = velocities
            before = initial
            wave = []
            now = perf_counter()
            for load, guess in zip(loads, guesses):
                after = []
                for b, s, f, a in zip(self.blocks, before, load, guess):
                    next_state, it = b.solve(s, dt, f, a)
                    self.newton += it
                    self.solves += 1
                    self.max_newton = max(it, self.max_newton)
                    after.append(next_state)
                wave.append(after)
                before = after
            self.structure_time += perf_counter() - now
        raise ArithmeticError(("Coupling at step", line.start, iteration))

    def recover(self, line, states, n, count, depth):
        try:
            return self.trial(line, states, n, count)
        except ArithmeticError:
            self.rejected += 1
            if not depth or (count == 1 and n == 1):
                raise
            if count > 1:
                a, b = (n, count // 2), (n, count - count // 2)
            else:
                a, b = (n // 2, 1), (n - n // 2, 1)
            first = self.recover(line, states, *a, depth - 1)
            last = first[-1]
            return first + self.recover(last.line, last.states, *b, depth - 1)

    def step(self):
        result = self.recover(self.line, self.states, self.n, self.opt.window, self.opt.retries)
        self.line, self.states = result[-1].line, result[-1].states
        return result
