"""Audit FEM 2.1 archives and reduce the fixed-location, section and anchor data."""

import csv
import json
from collections import defaultdict
from hashlib import sha256

import numpy as np

from .analysis import check_support, metrics
from .installation import snapshot
from .materials import Library
from .study import PRELOAD, fingerprint, load, stages
from .study21 import MID, OUT, configurations, grid_name


def write(name, rows):
    with (OUT / (name + ".csv")).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def vector(label, values, units):
    return {f"{label}{axis}_{units}": x for axis, x in zip("xyz", values)}


def sections(tower):
    for cut in tower["cuts"]:
        yield dict(height_m=cut["height_m"], compression_N=cut["force_N"][2],
                   bending_Nm=np.linalg.norm(cut["moment_Nm"][:2]),
                   **vector("F", cut["force_N"], "N"), **vector("M", cut["moment_Nm"], "Nm"))


def audit_line(line, installed, track):
    track("line_force_N", line["nodal_residual_N"])
    track("line_closure_m", line["closure_m"])
    track("target_error_N", line["target_error_N"] or 0)
    for key, section in line["sections"].items():
        for path, p in section["paths"].items():
            if p["rest_m"] != installed["sections"][key]["paths"][path]["rest_m"]:
                raise ValueError("Highline inventory changed")
            if "above_range" in p["regime"] or path == "rubber" and set(p["regime"]) != {"tabulated"}:
                raise ValueError("Invalid line domain")


def extract():
    checks = defaultdict(int)
    rows = defaultdict(list)
    web = Library().webbing(65)
    configs = configurations()
    grid = {grid_name(u, m) for u in PRELOAD for m in [None, *MID]}

    def track(key, value):
        checks[key] = max(checks[key], float(np.max(np.abs(value))))

    for name, (cfg, mode) in configs.items():
        run = load(OUT / (name + ".json.gz"))
        path = OUT / (name + ".npz")
        states = run["states"]
        if (run["status"] != "complete" or run["source"] != fingerprint(cfg, mode, 1)
                or run["arrays_sha256"] != sha256(path.read_bytes()).hexdigest()
                or list(states) != [s for s, _, _ in stages(mode, cfg["rig"]["walker_kg"])]):
            raise ValueError("Incomplete or stale run " + name)
        geo = snapshot(cfg)
        members = run["members"]
        checks["runs"] += 1
        with np.load(path) as arrays:
            base = arrays["LC2_fibre_normal_Pa"]
            span = np.ptp([arrays[k + "_fibre_normal_Pa"] for k in ("LC0","LC1","LC2","LC3")], axis=0)
            for stage, d in states.items():
                tag = dict(run=name, stage=stage)
                checks["states"] += 1
                track("global_force_N", d["balance"]["force_N"])
                track("global_moment_Nm", d["balance"]["moment_Nm"])
                track("updates", len(d["free_residual_history"])-1)
                track("free_component", d["free_residual_history"][-1])
                if d["line"]:
                    audit_line(d["line"], states["LC2"]["line"], track)
                grouped = defaultdict(list)
                for key, g in d["guys"].items():
                    law = run["guys"][key]
                    anchor = g["anchor_id"]
                    grouped[anchor].append(g["anchor_reaction_N"])
                    track("guy_closure_m", g["closure_m"])
                    if min(g["tension_N"]) < 0 or g["rest_m"] != states["LC1"]["guys"][key]["rest_m"]:
                        raise ValueError("Guy inventory or tension error")
                    if g["level"] == "intermediate":
                        edge = np.diff(g["nodes_m"], axis=0)
                        strain = np.linalg.norm(edge, axis=1)*len(edge)/g["rest_m"] - 1
                        t, _, regimes = web.evaluate(strain)
                        track("webbing_error_N", t-g["tension_N"])
                        checks["below_1kN_elements"] += int(np.sum(regimes == "unmeasured_origin"))
                        checks["webbing_elements"] += len(t)
                    rows["guys"].append(dict(**tag, guy=key, level=g["level"], anchor=anchor,
                        nominal_N=law["preload_N"], head_N=g["tension_N"][0],
                        ground_N=g["tension_N"][-1], rest_m=g["rest_m"], mass_kg=g["mass_kg"],
                        regime=g.get("regime", ["linear"])[0],
                        **vector("u", np.array(g["attachment_u_m"])*1000, "mm"),
                        **vector("R", g["anchor_reaction_N"], "N")))
                for key, a in d["anchor_reactions_N"].items():
                    track("aggregation_N", np.sum(grouped[key], axis=0)-a)
                    rows["anchors"].append(dict(**tag, anchor=key, count=len(grouped[key]),
                        magnitude_N=np.linalg.norm(a), **vector("R", a, "N")))
                stress = arrays[stage+"_fibre_normal_Pa"]
                change = stress-base
                if "increment_m" in d["towers"]["A"]:
                    track("signed_difference_Pa", arrays[stage+"_delta_fibre_normal_Pa"]-change)
                response = []
                for k, tower in d["towers"].items():
                    foot = d["contact"][k]
                    check_support(geo, cfg, k, tower, foot, track)
                    track("local_force_N", foot["local_force_residual_N"])
                    track("local_moment_Nm", foot["local_moment_residual_Nm"])
                    track("contact_Pa", foot["contact_residual_Pa"])
                    if foot["separated"]:
                        raise ValueError("Complete loss of bearing")
                    cuts = list(sections(tower))
                    mask = [i for i,m in enumerate(members) if m["element"].startswith(k+"/")]
                    loc = np.unravel_index(abs(change[mask]).argmax(), change[mask].shape)
                    index, end = mask[loc[0]], loc[1]
                    entry = dict(**tag, tower=k, compression_N=max(c["compression_N"] for c in cuts),
                        bending_Nm=max(c["bending_Nm"] for c in cuts),
                        member_bending_Nm=tower["member_bending_max_Nm"],
                        chord_compression_N=-tower["chord_range_N"][0],
                        max_abs_delta_MPa=abs(change[index,end])/1e6,
                        delta_element=members[index]["element"], delta_end=end,
                        LC0_LC3_range_MPa=span[mask].max()/1e6,
                        min_wall_gap_mm=foot["min_normal_gap_m"]*1000,
                        edge_N=np.linalg.norm(foot["edge_force_N"]),
                        **vector("wall", foot["side_force_N"], "N"),
                        **vector("base", tower["base_force_N"], "N"),
                        **vector("M", tower["base_moment_Nm"], "Nm"),
                        **vector("u", np.array(tower["head_u_m"])*1000, "mm"),
                        **vector("rot", np.array(tower["rotation_rad"])*1000, "mrad"))
                    rows["response"].append(entry)
                    response.append(entry)
                    if name in "ABCD" and stage.startswith("LC"):
                        rows["sections"].extend(dict(**tag, tower=k, **cut) for cut in cuts)
                        for i in mask:
                            m = members[i]
                            if m["kind"] != "chord":
                                continue
                            for j in (0,1):
                                rows["signed"].append(dict(**tag, tower=k, element=m["element"], end=j,
                                    height_m=m["reference_m"][j][2]-tower["base_m"][2],
                                    normal_MPa=stress[i,j]/1e6, delta_LC2_MPa=change[i,j]/1e6,
                                    range_MPa=span[i,j]/1e6))
                if name in grid and stage == "LC3":
                    mid = cfg["intermediate"]
                    peaks = {key:max(x[key] for x in response) for key in
                             ("compression_N","chord_compression_N","bending_Nm","member_bending_Nm",
                              "max_abs_delta_MPa","LC0_LC3_range_MPa")}
                    rows["grid"].append(dict(run=name, upper_N=cfg["guy"]["preload_N"],
                        intermediate_N=mid["preload_N"] if mid["enabled"] else "off",
                        **metrics(run), **peaks, min_guy_N=min(g["tension_N"][0] for g in d["guys"].values()),
                        max_anchor_N=max(map(np.linalg.norm, d["anchor_reactions_N"].values()))))
    for key, tol in dict(global_force_N=1e-4, global_moment_Nm=.02, webbing_error_N=1e-5,
                         free_component=1e-5, aggregation_N=1e-9, signed_difference_Pa=1e-6,
                         line_force_N=1e-5, guy_closure_m=1e-10, target_error_N=1e-5).items():
        if checks[key] > tol:
            raise ArithmeticError((key, checks[key]))
    for key, table in rows.items():
        write(key, table)
    effects = {}
    grid_rows = {t["run"]:t for t in rows["grid"]}
    for field in ("peak_MPa","increment_sum_mm","bending_Nm","chord_compression_N",
                  "compression_N","member_bending_Nm","max_abs_delta_MPa"):
        values = np.array([[grid_rows[grid_name(u,m)][field] for m in MID] for u in PRELOAD])
        off = np.array([grid_rows[grid_name(u,None)][field] for u in PRELOAD])
        upper = np.var(values.mean(1))/np.var(values)
        mid = np.var(values.mean(0))/np.var(values)
        effects[field] = dict(lower_than_upper_only=int(np.sum(values < off[:,None])),
                              upper_share=upper, intermediate_share=mid,
                              interaction_share=1-upper-mid)
    report = dict(maxima_and_counts=checks, grid_effects=effects)
    (OUT / "audit.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    extract()
