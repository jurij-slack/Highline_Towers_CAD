"""Fixed tree reconstruction. Only the sensitivity cases scale the chart ordinates."""
import numpy as np
from scipy.optimize import brentq

from ..bounce.model import Run, defaults
from ..materials import ROOT, read
from ..rig import Rig

OUT = ROOT/"fem/results33b"
ENDS = np.array([[0., 0, 0], [50., 0, 0]])
RING = defaults()["ring_kg"]


def tree(n=8, mass=74., scale=1., preload=1460., assembly=2.88, extra=.025):
    cfg = read("fem/config.json")
    cfg["mesh"]["line"] = n
    cfg["rig"].update(run="B_4_56", assembly_kg=assembly, backup_extra=extra,
                      walker_kg=mass+RING, pretension_N=preload)
    rig = Rig(cfg)
    rig.bungee.y = rig.bungee.y * scale  # linear interpolant, private Library per Rig
    return rig


def fit_scale():
    def mismatch(factor):
        rig = tree(scale=factor)
        cut = rig.solve(ENDS)[0]["cut_m"]
        return rig.solve(ENDS, cut)[0]["axial_N"][0]-2210
    return brentq(mismatch, .8, .9)


def fit_cut():
    rig = tree()
    return brentq(lambda x: rig.solve(ENDS, x)[0]["axial_N"][0]-2210, 20.8, 21.)


def prepare(n=8, us=10, mass=74., scale=1., cut=None, preload=1460., excess=300.,
            assembly=2.88, release_kg=None, upward=0., gap=.95, **kwargs):
    rig = tree(n, mass, scale, preload, assembly)
    c = defaults() | dict(walker_kg=mass, leash_m=1.25, elements=n, step_us=us,
                          installation=dict(ends_m=ENDS, cut_m=cut)) | kwargs
    m = Run(c, fixed_rig=rig)
    if c["incoming"]:
        return m

    def positions(state):
        q = m.q.copy()
        for nodes, path in zip(m.nodes, m.names):
            q[nodes] = state["sections"][path.rsplit("_", 1)[0]]["nodes_m"]
        return q

    cut = m.standing["cut_m"]
    if release_kg is not None:
        # Early loss of support. Use the tangent of the equilibrium family
        # as a smooth field of velocities, scaled to the specified ring speed.
        def shape(weight):
            rig.c["walker_kg"] = RING+weight
            return positions(rig.solve(ENDS, cut)[0])
        m.q[:] = shape(release_kg)
        tangent = shape(release_kg+.01)-shape(release_kg-.01)
        rig.c["walker_kg"] = mass+RING
        m.v[:] = tangent*(upward/tangent[m.ring, 2])
        m.q[-1] = m.q[m.ring]+[0.,0.,gap]
        m.v[-1, 2] = upward
    else:
        # Start at rest below the ring on a stretched leash, with the whole
        # line in static balance under a larger equivalent point load.
        target = m.standing["axial_N"][0]+excess
        state = rig.solve(ENDS, cut, target=target)[0] if excess else m.standing
        m.q[:] = positions(state)
        load = (state["walker_kg"]-RING)*rig.g
        m.q[-1] = m.q[m.ring]
        m.q[-1, 2] += c["com_m"]-c["harness_m"]-c["leash_m"]*(1+load/c["EA_N"])
    return m
