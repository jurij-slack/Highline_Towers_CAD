"""Compare a fresh FEM 2 rerun directory to the original archives without replacing them."""

import json
import sys
from pathlib import Path

import numpy as np

from .study import OUT as REFERENCE, configurations, load
from .study21 import OUT


def compare(directory):
    if directory.resolve() == REFERENCE.resolve():
        raise ValueError("Provide a separate rerun directory")
    maxima = {}
    count = 0

    def check(field, a, b):
        error = float(np.max(np.abs(np.asarray(a[field]) - b[field])))
        if not np.isfinite(error):
            raise ArithmeticError(field)
        maxima[field] = max(maxima.get(field, 0), error)

    for name in configurations():
        old, new = (load(d / (name + ".json.gz")) for d in (REFERENCE, directory))
        if (new["status"] != "complete" or old["states"].keys() != new["states"].keys()
                or old["source"]["config"] != new["source"]["config"]):
            raise ValueError("Regression input mismatch in " + name)
        for stage, a in old["states"].items():
            b = new["states"][stage]
            count += 1
            if a["line"]:
                for field in ("axial_N", "sag_m", "cut_m"):
                    check(field, a["line"], b["line"])
            for k, tower in a["towers"].items():
                other = b["towers"][k]
                for field in ("head_u_m", "rotation_rad", "base_force_N", "base_moment_Nm"):
                    check(field, tower, other)
                check("vm_Pa", tower["peak"], other["peak"])
            for k, foot in a["contact"].items():
                check("pressure_Pa", foot, b["contact"][k])
    tolerances = dict(head_u_m=1e-8, rotation_rad=1e-8, base_force_N=1e-4, base_moment_Nm=1e-4,
                      vm_Pa=1, axial_N=1e-5, sag_m=1e-8, cut_m=1e-8, pressure_Pa=.1)
    for field, tol in tolerances.items():
        if maxima[field] > tol:
            raise ArithmeticError((field, maxima[field], tol))
    report = dict(states=count, runs=len(configurations()), max_absolute_difference=maxima,
                  tolerances=tolerances)
    (OUT / "regression.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    compare(Path(sys.argv[1]))
