"""Fixed tree, occupied equilibrium and bounded periodic leg commands."""

from ..bounce.model import Run, defaults
from ..validation.rig import ENDS, OUT as PRIOR, tree

OUT = PRIOR.parent/'results33c'
RUNS = OUT/'runs'


def occupied(n=8, us=10, scale=1., cut=None, rubber_K=4400., web_K=120000., extra=.025):
    rig = tree(n=n, scale=scale, extra=extra)
    c = defaults() | dict(walker_kg=74., leash_m=1.25, elements=n, step_us=us,
                          installation=dict(ends_m=ENDS, cut_m=cut),
                          rubber_K=rubber_K, web_K=web_K, leg_start=1.08, stroke=0.)
    m = Run(c, fixed_rig=rig)
    m.q[-1,2] = m.q[m.ring,2]+c["leg_start"]-m.mass[-1]*rig.g/c["leg_k"]
    return m
