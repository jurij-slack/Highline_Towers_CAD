"""Fixed-tree continuation. SI except the inherited microsecond step."""
import numpy as np

from ..vibration.model import OUT as PRIOR, build, Modes

OUT = PRIOR.parent/'results33f'
RUNS = OUT/'runs'


class Mount:
    names = ('rebound wait reach speed duration cap seat_k seat_c stage turns bottom '
             'grab initial seated grab_speed engage first grip_c').split()

    def __init__(self, rebound=1, wait=.45, reach=1.26, speed=.5, duration=1.15,
                 cap=1800., seat_k=24000., seat_c=550., grip_c=420.):
        self.state = np.array([rebound,wait,reach,speed,duration,cap,seat_k,seat_c,
                               0,0,-1,-1,0,-1,0,-1,-1,grip_c],float)

    def info(self):
        return dict(zip(self.names,self.state))

    def checked(self,m):
        x = self.state
        if (x.shape!=(18,) or x.dtype!=np.float64 or not x.flags.c_contiguous
                or not x.flags.writeable or not np.isfinite(x).all()
                or x[0] not in (0,1,2)
                or x[1]<0 or not 0<x[2]<=1.4 or x[3]<0 or not .6<=x[4]<=2.
                or not 0<=x[5]<=2500 or not 8000<=x[6]<=60000 or not 0<=x[7]<=1500
                or not 0<=x[17]<=800 or .5*m.dt*(x[17]+x[7])*(1/m.mass[-1]+1/m.mass[m.ring])>.15):
            raise ValueError("Invalid mount or excessive viscous iteration slope")
        return x


def passive(m,seated,excess):
    """Equilibrate taped rig under a temporary point load, release at rest."""
    from scipy.optimize import brentq
    from ..tapes.model import equilibrium

    labels = m.tapes.copy()
    mass = m.mass[-1]
    def cell(load):
        m.mass[-1] = load
        m.tapes[:] = labels
        equilibrium(m)
        d = np.linalg.norm(np.diff(m.q[m.nodes[0,:2]],axis=0))
        return m.curves[0].evaluate(np.array([d/m.rest[0,0]-1]))[0][0]
    target = cell(mass)+excess
    load = brentq(lambda w: cell(w)-target,mass,mass+100) if excess else mass
    cell(load)
    m.mass[-1] = mass
    m.mount.state[8] = -1
    m.q[-1] = m.q[m.ring]
    if seated:
        m.mount.state[13] = 0.
        m.q[-1,2] += .24-load*m.rig.g/m.mount.state[6]
    else:
        c = m.c
        m.q[-1,2] += c['com_m']-c['harness_m']-c['leash_m']*(1+load*m.rig.g/c['EA_N'])


def prepare(seed=0,n=40,us=10,stroke=.35,release=20.4,period=3.3,posture=None,excess=300.,
            rubber=4400.,tau=.08,web=120000.,chart=False,free=False,**kw):
    from ..bounce.model import CONTROL
    from ..pumping.run import SCALED
    if (not np.isfinite([rubber,web,tau,us,period,stroke,release]).all()
            or min(rubber,web)<0 or not 0<us*1e-6<tau or not 0<=stroke<=.55):
        raise ValueError('Check relaxation, clock and stroke')
    m = build(seed,n=n,us=us,elastic=False,scale=1. if chart else SCALED,
              law='free' if free else 'low')
    m.c.update(rubber_K=rubber,rubber_tau=tau,web_K=web)
    m.control[:] = [m.c[k] for k in CONTROL]
    m.mount = Mount(**kw)
    if posture is None:
        shape = Modes(m,limit=4).phi[:,:,0]
        m.v[:] = shape*.01/abs(shape).max()
    elif posture in ('seat','hang') and 0<=excess<=700:
        passive(m,posture=='seat',excess)
    else:
        raise ValueError('Check posture and initial excess')
    return m,[period,.55,2600.,.010,release,.1,stroke]
