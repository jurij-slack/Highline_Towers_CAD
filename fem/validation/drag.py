"""Still air sensitivity. Exact vertical quadratic drag subflow."""
import numpy as np


def coefficients(m, body_area, width, rho=1.2):
    # Effective Cd times area. Count one sleeved centre, two loose outer
    # paths, one combined assembly per side, in the rest configuration.
    area = np.zeros_like(m.mass)
    for j in (0, 3, 4, 5, 7, 8, 9):
        segment = m.laws[j]['f2'] * width
        area[m.nodes[j, :-1]] += segment/2
        area[m.nodes[j, 1:]] += segment/2
    area[-1] = body_area
    return .5*rho*area


def drag_step(m, coeff, dt):
    v = m.v[:, 2]
    old = v.copy()
    v /= 1 + dt*coeff*abs(v)/m.mass
    return m.mass @ (v-old), .5*m.mass @ ((old-v)*(old+v))
