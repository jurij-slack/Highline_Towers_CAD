"""Still air. Allocate exact nodal drag work in proportion to co-located CdA."""
import numpy as np

GROUPS = ('walker','main','backup','trickzone','bungee_A','bungee_B')
STAGES = ('pump','fall','tail')


def areas(m, width=.03, shield=1., body=.6):
    if min(width,shield,body)<0:
        raise ValueError("Negative projected area")
    area = np.zeros((len(GROUPS), len(m.mass)))
    area[0,-1] = body
    for group, paths in enumerate(((3,7),(4,8),(5,),(0,),(9,)), 1):
        for j in paths:
            rest = m.rest[j] if hasattr(m, 'rest') else m.laws[j]['f2']
            half = .5*rest*width*(shield if group==2 else 1.)
            area[group,m.nodes[j,:-1]] += half
            area[group,m.nodes[j,1:]] += half
    return area


class Air:
    def __init__(self, m, **kw):
        self.initial_x = m.q[:,0].copy()
        self.area = areas(m, **kw)
        total = self.area.sum(axis=0)
        self.share = self.area/np.where(total>0,total,1.)
        self.rate = .6*total/m.mass
        self.stats = np.zeros((len(STAGES), 6, len(total)))
        self.loss = 0.

    def step(self, m, dt, stage):
        v = m.v[:,2]
        old = v.copy()
        speed = abs(old)
        v /= 1 + dt*self.rate*speed
        dp = m.mass*(old-v)
        de = .5*dp*(old+v)
        a = self.stats[stage]
        a[0] += de
        a[1] += de*(speed>10)
        a[2] += dt*(speed>10)
        a[3] += dt*speed**2
        a[4] = np.maximum(a[4],speed)
        a[5] += dt
        self.loss += de.sum()
        return -dp.sum(), de.sum()

    def rows(self):
        for stage, stats in zip(STAGES,self.stats):
            for i,j in zip(*self.area.nonzero()):
                energy, fast, seconds, v2, peak, duration = stats[:,j]
                if duration:
                    yield dict(stage=stage, group=GROUPS[i], node=j, x0_m=self.initial_x[j],
                               CdA_m2=self.area[i,j], duration_s=duration, over10_s=seconds,
                               rms_m_s=np.sqrt(v2/duration), peak_m_s=peak,
                               loss_J=energy*self.share[i,j], over10_J=fast*self.share[i,j])
