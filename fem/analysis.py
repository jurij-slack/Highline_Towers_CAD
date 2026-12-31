"""Audit the FEM 2 archives and extract comparable response measures."""

import csv
import json
from hashlib import sha256

import numpy as np
from scipy.spatial.transform import Rotation

from .installation import snapshot
from .study import EA, OUT, PRELOAD, configurations, fingerprint, load

BASE = "g600_400"
LOCATIONS = {
    "A_foot": ("A/A_H34V_3000_1_Chord_3_seg_1", 0),
    "B_foot": ("B/B_H34V_3000_1_Chord_4_seg_2", 0),
    "A_top": ("A/A_X34V_5000_3_Chord_1_seg_12", 1),
    "B_top": ("B/B_X34V_5000_3_Chord_3_seg_12", 1),
}


def metrics(d):
    states = d["states"]
    a, b = states["LC2"], states["LC3"]
    t = b["towers"].values()
    f = b["contact"].values()
    closure = sum(x["increment_inward_m"] for x in t) * 1000
    return {
        "peak_MPa": max(x["peak"]["vm_Pa"] for x in t) / 1e6,
        "inward_sum_mm": sum(x["inward_m"] for x in t) * 1000,
        "increment_sum_mm": closure,
        "closure_mm_per_kN": closure * 1000 / (b["line"]["axial_N"][0] - a["line"]["axial_N"][0]),
        "uplift_mm": 1000 * max(x["max_uplift_m"] for x in f),
        "pressure_kPa": max(x["peak_Pa"] for x in f) / 1000,
        "tilt_mrad": max(np.linalg.norm(x["rotation_rad"][:2]) for x in f) * 1000,
        "vertical_m_per_kN": (b["line"]["sag_m"] - a["line"]["sag_m"])
        * 1000
        / (b["line"]["walker_kg"] * d["source"]["config"]["gravity_m_s2"]),
        "sag_m": b["line"]["sag_m"],
        "tension_N": b["line"]["axial_N"][0],
    }


def write(name, rows):
    with (OUT / name).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def check_support(geo, cfg, key, tower, foot, track):
    """Integrate exported traction fields independently about the original datum."""
    plate = geo["configuration"]["bottom_plate"]
    yaw = next(t["rotation_deg"] for t in geo["configuration"]["towers"] if t["id"] == key)
    p = np.asarray(foot["pressure_Pa"])
    shear = np.asarray(foot["shear_Pa"])
    soil = cfg["foundation"]
    cell = plate["width_mm"] / 1000 / len(p)
    x = (np.arange(len(p)) - (len(p) - 1) / 2) * cell
    X, Y = np.meshgrid(x, x)
    q = np.stack([X, Y, np.full_like(X, -plate["plate_mm"] / 1000)], axis=-1).reshape(-1, 3)
    points = Rotation.from_euler("z", yaw, degrees=True).apply(q)
    current = Rotation.from_rotvec(foot["rotation_rad"]).apply(points) + foot["u_m"]
    gap = current[:, 2] - points[:, 2]
    law = np.max(abs(p.ravel() - soil["normal_N_m3"] * np.maximum(-gap, 0)))
    cone = np.max(np.linalg.norm(shear, axis=-1) - soil["mu"] * p)
    F = np.column_stack([shear.reshape(-1, 2), p.ravel()]) * cell**2
    side = np.array(foot["side_samples_N"])
    force = F.sum(0) + side.sum(0) - tower["base_force_N"]
    M = (
        np.cross(current, F).sum(0)
        + np.cross(np.array(foot["side_positions_m"]) - tower["base_m"], side).sum(0)
        - tower["base_moment_Nm"]
    )
    if max(law, cone) > 1e-5 or max(abs(force)) > 1e-6 or max(abs(M)) > 1e-6:
        raise ArithmeticError("Contact field does not reproduce reported support")
    track("reintegrated_force_N", force)
    track("reintegrated_moment_Nm", M)
    track("reintegrated_law_Pa", law)


def extract():
    grid = []
    guys = []
    signed = []
    contacts = []
    checks = {"states": 0, "runs": 0}

    def track(key, x):
        checks[key] = max(checks.get(key, 0.0), float(np.max(np.abs(x))))

    for name, (cfg, mode) in configurations().items():
        r = load(OUT / (name + ".json.gz"))
        path = OUT / (name + ".npz")
        if (
            r["status"] != "complete"
            or r["source"] != fingerprint(cfg, mode, 1)
            or r["arrays_sha256"] != sha256(path.read_bytes()).hexdigest()
        ):
            raise ValueError(f"Missing, stale or incomplete run {name}")
        checks["runs"] += 1
        geo = snapshot(cfg)
        members = [m["element"] for m in r["members"]]
        with np.load(path) as arrays:
            for stage, d in r["states"].items():
                checks["states"] += 1
                track("global_force_N", d["balance"]["force_N"])
                track("global_moment_Nm", d["balance"]["moment_Nm"])
                track("free_component", d["free_residual_history"][-1])
                track("updates", len(d["free_residual_history"]) - 1)
                if d["line"]:
                    line = d["line"]
                    track("line_force_N", line["nodal_residual_N"])
                    track("line_closure_m", line["closure_m"])
                    if line["target_error_N"] is not None:
                        track("target_error_N", line["target_error_N"])
                    for key, section in line["sections"].items():
                        for kind, p in section["paths"].items():
                            if (
                                p["rest_m"]
                                != r["states"]["LC2"]["line"]["sections"][key]["paths"][kind][
                                    "rest_m"
                                ]
                            ):
                                raise ValueError("Rest length changed")
                            if kind == "rubber" and set(p["regime"]) != {"tabulated"}:
                                raise ValueError("Outside rubber domain")
                for k, foot in d["contact"].items():
                    check_support(geo, cfg, k, d["towers"][k], foot, track)
                    track("contact_Pa", foot["contact_residual_Pa"])
                    track("local_force_N", foot["local_force_residual_N"])
                    track("local_moment_Nm", foot["local_moment_residual_Nm"])
                    track("slip_m", foot["max_slip_m"])
                    track("sliding_area_m2", foot["sliding_area_m2"])
                    if foot["separated"]:
                        raise ValueError("Complete loss of contact")
                    contacts.append(
                        {
                            "run": name,
                            "stage": stage,
                            "tower": k,
                            "normal_N": foot["normal_N"],
                            "area_m2": foot["area_m2"],
                            "cop_x_mm": 1000 * foot["cop_local_m"][0],
                            "cop_y_mm": 1000 * foot["cop_local_m"][1],
                            "peak_kPa": foot["peak_Pa"] / 1000,
                            "uplift_mm": 1000 * foot["max_uplift_m"],
                            "sliding_area_m2": foot["sliding_area_m2"],
                            "max_slip_mm": 1000 * foot["max_slip_m"],
                            "shear_x_N": foot["friction_N"][0],
                            "shear_y_N": foot["friction_N"][1],
                            "lateral_x_N": foot["side_force_N"][0],
                            "lateral_y_N": foot["side_force_N"][1],
                        }
                    )
                for key, g in d["guys"].items():
                    track("guy_closure_m", g["closure_m"])
                    spec = r["guys"][key]
                    guys.append(
                        dict(
                            run=name,
                            stage=stage,
                            guy=key,
                            nominal_N=spec["preload_N"],
                            EA_N=spec["EA_N"],
                            head_N=g["tension_N"][0],
                            ground_N=g["tension_N"][-1],
                            rest_m=g["rest_m"],
                            elongation_mm=1000 * g["elongation_m"],
                            **dict(zip(("Rx_N", "Ry_N", "Rz_N"), g["anchor_reaction_N"])),
                        )
                    )
                a = arrays[stage + "_axial_Pa"]
                b = arrays[stage + "_fibre_bending_Pa"]
                vm = arrays[stage + "_vm_Pa"]
                for loc, (element, end) in LOCATIONS.items():
                    i = members.index(element)
                    signed.append(
                        {
                            "run": name,
                            "stage": stage,
                            "location": loc,
                            "element": element,
                            "end": end,
                            "axial_MPa": a[i] / 1e6,
                            "bending_MPa": b[i, end] / 1e6,
                            "normal_MPa": (a[i] + b[i, end]) / 1e6,
                            "vm_MPa": vm[i, end] / 1e6,
                        }
                    )
        if name.startswith("g") and name[1].isdigit():
            grid.append(
                dict(
                    run=name,
                    preload_N=cfg["guy"]["preload_N"],
                    EA_kN=cfg["guy"]["EA_N"] / 1000,
                    **metrics(r),
                )
            )
    write("guys.csv", guys)
    write("signed.csv", signed)
    write("contacts.csv", contacts)
    write("grid.csv", grid)
    # Equal weight on sampled levels. Descriptive sums of squares, no probability model.
    fractions = {}
    for key in list(grid[0])[3:]:
        a = np.array([row[key] for row in grid]).reshape(len(PRELOAD), len(EA))
        p = np.var(a.mean(1)) / np.var(a)
        e = np.var(a.mean(0)) / np.var(a)
        fractions[key] = {"preload": p, "EA": e, "interaction": 1 - p - e}
    (OUT / "audit.json").write_text(
        json.dumps({"maxima_and_counts": checks, "variance_shares": fractions}, indent=2) + "\n"
    )


if __name__ == "__main__":
    extract()
