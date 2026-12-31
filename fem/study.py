"""Reproducible, independently resumable FEM 2 runs."""

import argparse
import csv
import gzip
import json
import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from hashlib import sha256
from pathlib import Path

import numpy as np

from .installation import Installation, endpoints, snapshot
from .materials import ROOT, read

OUT = ROOT / "fem/results2"
PRELOAD = [600, 1000, 1500, 2000, 2500, 3000]
EA = [100, 200, 400, 800, 1600, 3200]


def configurations():
    old = read("fem/config.json")
    base = old | read("fem/fem2.json")
    runs = {}

    def add(name, mode="normal", **changes):
        config = deepcopy(base)
        for k, options in changes.items():
            config[k].update(options)
        runs[name] = (config, mode)

    runs["original"] = (old, "normal")
    add("clamped", bases={"A": "fixed", "B": "fixed"})
    add("pinned", bases={"A": "pin_each", "B": "pin_each"})
    for p in PRELOAD:
        for e in EA:
            add(f"g{p}_{e}", guy={"preload_N": p, "EA_N": e * 1000})
    for gap in (0, 5, 20):
        add(f"gap{gap}", foundation={"gap_m": gap / 1000})
    for n in (6, 12, 48, 96):
        add(f"mesh{n}", foundation={"cells": n})
    for n in (4, 16, 32):
        add(f"wall{n}", foundation={"depth_cells": n, "gap_m": 0.0})
    for key, prop, lo, hi in [
        ("soil", "normal_N_m3", 50e6, 300e6),
        ("mu", "mu", 0.15, 0.65),
        ("kt", "tangent_N_m3", 10e6, 150e6),
        ("side", "lateral_N_m3", 5e6, 100e6),
    ]:
        for tag, v in [("lo", lo), ("hi", hi)]:
            opts = {prop: v}
            if key == "side":
                opts["gap_m"] = 0.0
            add(key + tag, foundation=opts)
    geo = snapshot(base)
    a, b = endpoints(geo["lines"]["AB"])
    for front, rear in [(100, 1600), (1600, 100), (200, 800), (800, 200)]:
        opts = {}
        for g in geo["configuration"]["guy_lines"]:
            u, v = endpoints(geo["lines"][g["id"]])
            inward = (b - a) if g["tower_id"] == "A" else (a - b)
            stiff = front if (v - u)[:2] @ inward[:2] > 0 else rear
            opts[g["id"]] = {"EA_N": stiff * 1000}
        add(f"mixed{front}_{rear}", guy_overrides=opts)
    for t in (1500, 2500, 3000, 3500, 4000, 4500, 5000):
        add(f"install{t}", "install", rig={"pretension_N": t})
    add("midpoint", "midpoint")
    add("prescribed", "prescribed")
    add("fine_steps", "fine_steps")
    return runs


def stages(mode, mass):
    yield "LC0", 0, {}
    yield "LC1", 1, {}
    if mode == "prescribed":
        for t in range(1000, 6001, 500):
            yield f"P{t}", 1, {"prescribed": {"force_N": t, "vertical_fraction": 0.16}}
        return
    yield "LC2", 2, {}
    if mode == "install":
        return
    count = 8 if mode == "fine_steps" else 2
    for j in range(1, count + 1):
        yield ("LC3" if j == count else f"walk{j}"), 3, {"mass": mass * j / count}
    if mode == "midpoint":
        for target in range(2750, 5001, 250):
            yield f"T{target}", 3, {"target": target}


def pack(members):
    return {
        k: np.array([m[k] for m in members])
        for k in (
            "u_m",
            "axial_N",
            "bending_Nm",
            "torsion_Nm",
            "axial_Pa",
            "fibre_bending_Pa",
            "fibre_normal_Pa",
            "vm_Pa",
        )
    }


def convert(x):
    return x.tolist()


def fingerprint(cfg, mode, rev):
    files = [
        ROOT / cfg["installation"] / s
        for s in ("resolved_geometry.json", "structural_nodes.csv", "structural_elements.csv")
    ]
    files += [
        ROOT / s
        for s in (
            "models/config/geometry.json",
            "models/config/materials.json",
            "models/exports/cross_sections.csv",
            "materials/webbings.json",
            "materials/bungee_measurements_v1.json",
            "fem/freestyle_sources.json",
        )
    ]
    files += [
        Path(__file__).parent / (s + ".py")
        for s in ("beam", "foundation", "guys", "installation", "materials", "rig", "study")
    ]
    files += [ROOT / snapshot(cfg)["source"]]
    return {
        "config": cfg,
        "mode": mode,
        "revision": rev,
        "sha256": {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in files},
    }


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def run(job):
    key, config, mode, out, force = job
    path = out / (key + ".json.gz")
    source = fingerprint(config, mode, 1)
    npz = out / (key + ".npz")
    if path.exists() and npz.exists() and not force:
        old = load(path)
        if (
            old.get("source") == source
            and old["status"] == "complete"
            and old.get("arrays_sha256") == sha256(npz.read_bytes()).hexdigest()
        ):
            return key, "cached"
    model = Installation(deepcopy(config))
    axis = model.ends[1] - model.ends[0]
    axis /= np.linalg.norm(axis)
    result = {
        "source": source,
        "axis": axis,
        "states": {},
        "status": "complete",
        "guys": {r[0]: opt for r, opt in zip(model.guys.records, model.guys.options)},
    }
    arrays = {}
    for name, i, args in stages(mode, config["rig"]["walker_kg"]):
        if "mass" in args:
            model.rig.c["walker_kg"] = args.pop("mass")
        try:
            d, members = model.solve(i, **args)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            result.update(status="stopped", failed_stage=name, error=str(exc))
            break
        if d["line"]:
            rubber = [d["line"]["sections"][k]["paths"]["rubber"] for k in ("end_A", "end_B")]
            if any(set(p["regime"]) != {"tabulated"} for p in rubber):
                result.update(
                    status="stopped", failed_stage=name, error="Rubber outside measurement"
                )
                break
        if "members" not in result:
            result["members"] = [
                {k: m[k] for k in ("element", "part", "kind", "section", "nodes", "reference_m")}
                for m in members
            ]
        for j, k in enumerate("AB"):
            tower = d["towers"][k]
            inward = axis * (1 - 2 * j)
            tower["inward_m"] = tower["head_u_m"] @ inward
            tower["attachment_inward_m"] = tower["AB_u_m"] @ inward
            if i == 3:
                ref = result["states"]["LC2"]["towers"][k]
                tower["increment_m"] = tower["head_u_m"] - ref["head_u_m"]
                tower["increment_inward_m"] = tower["increment_m"] @ inward
        result["states"][name] = d
        data = pack(members)
        if i == 3:
            data["delta_fibre_normal_Pa"] = data["fibre_normal_Pa"] - arrays["LC2_fibre_normal_Pa"]
        arrays.update({name + "_" + k: v for k, v in data.items()})
    tmp = out / f".{key}.{os.getpid()}"
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
    result["arrays_sha256"] = sha256(tmp.read_bytes()).hexdigest()
    tmp.replace(npz)
    with gzip.open(tmp, "wt", compresslevel=3) as f:
        json.dump(result, f, default=convert, allow_nan=False, separators=(",", ":"))
    tmp.replace(path)
    return key, result["status"] + (" " + result.get("error", ""))


def summaries(out, names):
    rows = []
    for name in names:
        r = load(out / (name + ".json.gz"))
        for case, d in r["states"].items():
            for j, k in enumerate("AB"):
                t = d["towers"][k]
                foot = d["contact"].get(k)
                line = d["line"]
                rows.append(
                    {
                        "run": name,
                        "status": r["status"],
                        "stage": case,
                        "tower": k,
                        "stress_MPa": t["peak"]["vm_Pa"] / 1e6,
                        "peak_element": t["peak"]["element"],
                        "inward_mm": t["inward_m"] * 1000,
                        "increment_mm": t["increment_inward_m"] * 1000
                        if "increment_inward_m" in t
                        else None,
                        "tension_N": line["axial_N"][j] if line else None,
                        "prescribed_N": np.linalg.norm(d["applied"][j][1])
                        if d["applied"]
                        else None,
                        "sag_m": line["sag_m"] if line else None,
                        "midpoint_N": line["walker_kg"] * r["source"]["config"]["gravity_m_s2"]
                        if line
                        else None,
                        "pressure_kPa": foot["peak_Pa"] / 1e3 if foot else None,
                        "area_m2": foot["area_m2"] if foot else None,
                        "uplift_mm": foot["max_uplift_m"] * 1000 if foot else None,
                        "tilt_mrad": np.linalg.norm(foot["rotation_rad"][:2]) * 1000
                        if foot
                        else None,
                        "slip_mm": foot["max_slip_m"] * 1000 if foot else None,
                        "side_N": np.linalg.norm(foot["side_force_N"]) if foot else None,
                        "residual": d["free_residual_history"][-1],
                    }
                )
    with (out / "summary.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def main(catalogue=configurations, out=OUT, default="g600_400"):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", default=default)
    parser.add_argument("--config", type=Path, help="Custom overrides of fem/config.json")
    parser.add_argument("--jobs", default=4, type=int)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--output", type=Path, default=out)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    cases = catalogue()
    if args.config:
        cases = {"custom": (read("fem/config.json") | read(args.config.resolve()), "normal")}
    elif args.case != "all":
        cases = {args.case: cases[args.case]}
    jobs = [(name, cfg, mode, args.output, args.force) for name, (cfg, mode) in cases.items()]
    with ProcessPoolExecutor(
        mp_context=multiprocessing.get_context("spawn"), max_workers=min(args.jobs, len(jobs))
    ) as pool:
        stopped = []
        for status in pool.map(run, jobs):
            print(*status, flush=True)
            if status[1].startswith("stopped"):
                stopped.append(status[0])
    if args.case == "all" and not args.config:
        summaries(args.output, cases)
    if stopped:
        raise SystemExit(f"Stopped runs: {stopped}")


if __name__ == "__main__":
    main()
