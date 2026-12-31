"""Run from the repository root with python3 -m fem --study."""

import argparse
import csv
import json
from copy import deepcopy
from hashlib import sha256
from pathlib import Path

import numpy as np

from .installation import Installation, balance, endpoints, snapshot
from .materials import ROOT, read
from .rig import Rig


def store(path, data, indent=2):
    path.write_text(
        json.dumps(data, default=lambda a: a.tolist(), allow_nan=False, indent=indent) + "\n"
    )


def rigid(rig, supports):
    result = {}
    cut = None
    for name in ("LC2", "LC3"):
        line, weights, _ = rig.solve(supports, cut)
        cut = line["cut_m"]
        supports_wrench = [(p, -f, 0.0) for p, f in zip(supports, line["pulls_N"])]
        line["balance"] = balance(weights, supports_wrench, rig.g)
        result[name] = line
    return result


def simulate(cfg):
    geo = snapshot(cfg)
    solver = Rig(cfg)
    ref = rigid(solver, np.array([[0, 0, 0], [cfg["reference_span_m"], 0, 0]]))
    cad = rigid(solver, endpoints(geo["lines"]["AB"]))
    model = Installation(cfg)
    coupled, members = {}, {}
    for i in range(4):
        case = f"LC{i}"
        data, beams = model.solve(i)
        coupled[case], members[case] = data, beams
    for d in [*ref.values(), *cad.values(), *coupled.values()]:
        check = d["balance"]
        if max(abs(check["force_N"])) > 1e-4 or max(abs(check["moment_Nm"])) > 0.01:
            raise ArithmeticError(check)
        line = d.get("line", d)
        if line and line["nodal_residual_N"] > 1e-5:
            raise ArithmeticError("Line force imbalance")
    files = [
        geo["source"],
        "models/config/geometry.json",
        "models/config/materials.json",
        "models/exports/cross_sections.csv",
        "materials/webbings.json",
        "materials/bungee_measurements_v1.json",
        "fem/freestyle_sources.json",
    ]
    files += [
        cfg["installation"] + "/" + s
        for s in ("structural_elements.csv", "structural_nodes.csv", "resolved_geometry.json")
    ]
    result = {
        "config": cfg,
        "sha256": {p: sha256((ROOT / p).read_bytes()).hexdigest() for p in files},
        "measurement": solver.bungee.source,
        "reference": ref,
        "cad": cad,
        "coupled": coupled,
    }
    return result, members


def summary(result):
    c = result["coupled"]["LC3"]
    a, b = c["towers"].values()

    def metrics(line):
        return {"cut_m": line["cut_m"], "sag_m": line["sag_m"], "axial_N": line["axial_N"]}

    return {
        "reference": metrics(result["reference"]["LC3"]),
        "cad": metrics(result["cad"]["LC3"]),
        "coupled": metrics(c["line"]),
        "peak_Pa": [t["peak"]["vm_Pa"] for t in (a, b)],
        "head_u_m": [t["head_u_m"] for t in (a, b)],
        "max_guy_N": max(max(x["tension_N"]) for x in c["guys"].values()),
    }


def study(result):
    cases = {"config": result["config"], "baseline": summary(result)}
    # All variants re-size at LC2, then preserve their own material inventory.
    variants = {
        f"mesh_{n}": {"mesh": {"line": n, "guy": n, "beam": max(1, n // 8)}} for n in (4, 16, 32)
    }
    variants.update(
        soft={"guy": {"EA_N": 200000}},
        stiff={"guy": {"EA_N": 800000}},
        low={"guy": {"preload_N": 300}},
        high={"guy": {"preload_N": 1000}},
        pinned={"bases": {"A": "pin_each", "B": "pin_each"}},
        spring={"guy": {"anchor_N_m": 100000}},
        other_run={
            "rig": {
                "run": "B_4_60" if result["config"]["rig"]["run"] == "B_4_60_m2" else "B_4_60_m2"
            }
        },
        one_point={
            "rig": {"outer_main": 229, "outer_backup": 229, "centre_backup": 229, "limiter": 229}
        },
        sleeve={"rig": {"sleeves": [189, 163]}},
    )
    for name, change in variants.items():
        cfg = deepcopy(result["config"])
        for section, options in change.items():
            cfg[section].update(options)
        case, _ = simulate(cfg)
        cases[name] = dict(change=change, **summary(case))
        print(name, json.dumps(cases[name]["coupled"]))
    return cases


def write_guys(path, cases):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "case",
                "guy",
                "rest_m",
                "elongation_m",
                "head_axial_N",
                "anchor_axial_N",
                "reaction_X_N",
                "reaction_Y_N",
                "reaction_Z_N",
            ]
        )
        for case, state in cases.items():
            for name, g in state["guys"].items():
                writer.writerow(
                    [
                        case,
                        name,
                        g["rest_m"],
                        g["elongation_m"],
                        g["tension_N"][0],
                        g["tension_N"][-1],
                        *g["anchor_reaction_N"],
                    ]
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "fem/config.json")
    parser.add_argument("--run", choices=["B_4_60", "B_4_60_m2"])
    parser.add_argument("--output", type=Path, default=ROOT / "fem/results")
    parser.add_argument("--study", action="store_true")
    args = parser.parse_args()
    cfg = read(args.config.resolve())
    if args.run:
        cfg["rig"]["run"] = args.run
    data, members = simulate(cfg)
    print(json.dumps(summary(data), default=lambda a: a.tolist(), indent=2))
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    store(out / "results.json", data)
    write_guys(out / "guys.csv", data["coupled"])
    for case, rows in members.items():
        store(out / f"{case}_beams.json", rows, None)
    if args.study:
        store(out / "study.json", study(data))
    from .plots import render

    render(out, data["coupled"], members)


if __name__ == "__main__":
    main()
