"""Nonlinear convergence probes for Tower A with both guy levels."""

from .loads import RUNS, source
from .transient import models, replay

STUDIES = [(2000, 100, 1), (4000, 400, 1), (4000, 1200, 1), (4000, 400, 2), (8000, 400, 1)]


def path(rate, band, mesh):
    return RUNS / f"refine_{rate}_{band}_{mesh}.npz"


if __name__ == "__main__":
    raw, hz, stage = source("standing")
    t = models("D")[stage, "A"]
    for rate, band, mesh in STUDIES:
        if mesh != 1 or t.ns != 8:
            t = models("D", mesh)[stage, "A"]
        replay(t, raw, hz, rate, band, 0.01, path(rate, band, mesh))
