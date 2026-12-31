"""Resolve a saved editor installation, then build and check a native document in freecad_env."""
import argparse
import csv
import fcntl
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile

from installation_config import EXISTING, Installation, number, read, require
from installation_geometry import ROOT, site
from tower_reference import (ANCHORS, GEOMETRY, NATIVE, REFERENCE, check_catalogue,
                             structure, write_structure)


def components(line, length, defaults):
    """Split the straight distance. Installed webbing is an independent editor field."""
    bungee = GEOMETRY["bungee"]
    # Optional per-line display settings live in schema 1's existing planning metadata.
    meta = line.get("planning_metadata")
    ends = meta.get("schematic_bungees_mm", defaults) if isinstance(meta, dict) else defaults
    require(isinstance(ends, (list, tuple)) and len(ends) == 2,
            f"{line['id']} needs start and end schematic bungee lengths")
    require(all(x is None or (number(x) and bungee["unstretched_length_mm"] <= x
                              <= bungee["maximum_length_mm"]) for x in ends),
            f"{line['id']} bungee outside legacy rest to maximum range, or invalid length")
    middle = length - sum(x for x in ends if x is not None)
    require(middle > 1e-5, f"{line['id']} bungees leave no positive webbing span")
    return dict(start_bungee_mm=ends[0], webbing_mm=middle, end_bungee_mm=ends[1])


def resolve(plan, strict=False, bungees=None, guy_diameter=8., solids=False):
    data = plan.resolved()
    issues = list(plan.issues)
    require(number(guy_diameter) and guy_diameter > 0, "Display diameter must be positive")
    representations, spans, guys = {}, {}, {}
    defaults = [GEOMETRY["bungee"]["current_length_mm"]]*2 if bungees is None else bungees
    for uid, xyz in plan.positions.items():
        ground = plan.ground[uid]
        if not xyz or xyz[2] is None:
            continue
        if ground is not None and abs(xyz[2]-ground) > 1e-5:
            issues.append(("warning", uid, f"Signed height above DGM {xyz[2]-ground:+.3f} mm"))
        if uid not in plan.attachments:
            continue
        key = plan.objects[uid]["tower_type"]
        spec = plan.types[key]
        if spec["geometry_status"] == "planning":
            representations[uid] = "marker"
            issues.append(("incomplete", uid, "Planning marker only. No physical tower or graph."))
        elif key == "legacy_12m" and spec.get("cad_reference") == REFERENCE:
            check_catalogue(spec)
            representations[uid] = key
        else:
            raise ValueError(f"{uid} unsupported CAD representation for {key}")
        for name, point in plan.attachment_specs[uid].items():
            if point.get("xyz_mm") is None:
                issues.append(("incomplete", uid, f"No marker for unresolved {name}"))
    for uid, geo in plan.lines.items():
        line, length = plan.objects[uid], geo["straight_mm"]
        if length is None or line.get("status") == "unresolved":
            continue
        require(length > 1e-5, f"{uid} coincident endpoints")
        if plan.kinds[uid] == "highlines":
            spans[uid] = components(line, length, defaults)
        else:
            if "loop" in line:
                point = plan.attachment_specs[line["tower_id"]][line["attachment_id"]]
                guys[uid] = {k:point[k] for k in ("webbing_id", "width_mm", "thickness_mm")}
                continue
            anchor = line["anchor_id"]
            # Only the four explicitly split legacy IDs share an old record.
            legacy_id = anchor[:-2] if anchor in ("A1.0", "A1.1", "A4.0", "A4.1") else anchor
            legacy = ANCHORS.get(legacy_id, {})
            if legacy.get("tower") != line["tower_id"] or uid != "Guy_" + anchor:
                legacy = {}
            diameter = legacy.get("diameter_mm")
            guys[uid] = dict(diameter_mm=diameter or guy_diameter,
                             source="legacy nominal" if diameter else "display only")
    data["structural_associations"] = {}
    tables = structure(plan, representations, issues, data["structural_associations"])
    if strict:
        missing = [f"{uid} {msg}" for code, uid, msg in issues if code == "incomplete"]
        require(not missing, "Strict mode requires complete geometry. " + " / ".join(missing))
    data.update(issues=issues, representations=representations, components=spans,
                guy_display=guys, guy_solids=solids, bungee=GEOMETRY["bungee"],
                webbing_material=GEOMETRY["highline"]["material"],
                webbing_rest_mm=GEOMETRY["highline"]["unstretched_length_mm"],
                sources=dict(native=NATIVE, geometry=REFERENCE, structural="models/exports/",
                             materials="models/config/materials.json", site="geodata/cad/Property_1824.FCStd"))
    return data, tables


def outputs(uid, explicit):
    stem = re.sub("[^A-Za-z0-9_-]+", "_", uid)[:96]
    if stem != uid:
        stem += "_" + hashlib.sha256(uid.encode()).hexdigest()[:12]
    default = ROOT / "cad" / (stem + ".FCStd")
    target = Path(explicit) if explicit else default
    require(not target.is_symlink() and target.suffix.lower() == ".fcstd", "Use a regular .FCStd output")
    target = target.resolve()
    folder = ROOT/"exports"/stem if target == default else target.with_suffix(".exports")
    protected = [ROOT.parent/"models", ROOT.parent/"geodata", ROOT/"catalogue",
                 ROOT/"configurations", ROOT/"backups"]
    for path in (target, folder.resolve()):
        require(not any(path.is_relative_to(p) for p in protected), f"Protected output {path}")
    require(not folder.is_symlink(), "Refusing symbolic export directory")
    return target, folder


def check_owner(target, folder, uid, source):
    if target.exists():
        with zipfile.ZipFile(target) as z:
            xml = ET.fromstring(z.read("Document.xml"))
        for key, expected in (("InstallationId", uid), ("ConfigurationPath", source)):
            prop = xml.find(f".//ObjectData/Object[@name='Installation_Metadata']/Properties/"
                            f"Property[@name='{key}']/String")
            require(prop is not None and prop.get("value") == expected,
                    f"Refusing to overwrite unrelated CAD document {target}")
    if folder.exists() and any(folder.iterdir()):
        report = folder/"validation_results.json"
        require(report.is_file() and not report.is_symlink(), f"Unrecognized export directory {folder}")
        info = read(report)
        require((info["installation_id"], info["source"]) == (uid, source),
                "Exports belong to another configuration")


def write_guys(folder, data, nodes):
    """Separate cable incidence table. The tower table remains beam/rigid only."""
    heads = {n["tower_id"]:n["node_id"] for n in nodes
             if n["legacy_references"].endswith("_Plate_Reference")}
    with (folder/"structural_guys.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["guy_id","tower_id","anchor_id","attachment_id","node_id","transfer",
                         "webbing_id","start_x_mm","start_y_mm","start_z_mm","end_x_mm","end_y_mm","end_z_mm"])
        for g in data["configuration"]["guy_lines"]:
            uid, k, key = g["id"], g["tower_id"], g["attachment_id"]
            if uid not in data["guy_display"]:
                continue
            line = data["lines"][uid]
            node = data["structural_associations"][k][key]["mechanical_association"]
            writer.writerow([uid,k,g["anchor_id"],key,node or heads[k],
                             "translation" if node else "rotating_plate_offset",
                             g.get("loop",{}).get("webbing_id"), *line["start_mm"], *line["end_mm"]])


def generate(args):
    source = args.path.resolve()
    ref = str(source.relative_to(ROOT.parent)) if source.is_relative_to(ROOT.parent) else str(source)
    config_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    plan = Installation.load(source)
    data, tables = resolve(plan, args.strict, args.bungees_mm, args.guy_diameter_mm, args.guy_solids)
    uid = plan.data["id"]
    data.update(source=ref, configuration_sha256=config_hash)
    for issue in data["issues"]:
        print(*issue, sep="  ")
    if args.with_surroundings:
        data["sources"]["site"] = "geodata/cad/Property_1824_with_surroundings.FCStd"
    target, folder = outputs(uid+"_with_surroundings" if args.with_surroundings else uid, args.output)
    check_owner(target, folder, uid, ref)
    target.parent.mkdir(parents=True, exist_ok=True)
    folder.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as temp, \
            tempfile.TemporaryDirectory(dir=folder.parent) as stage:
        tmp, exports = Path(temp), Path(stage)
        cad = tmp / target.name
        site.write(exports/"resolved_geometry.json", data)
        write_structure(exports, tables)
        if any("loop" in g for g in plan.data["guy_lines"]):
            write_guys(exports, data, tables[0])
        command = [os.environ.get("CONDA_EXE") or "conda", "run", "-n", "freecad_env",
                   "--no-capture-output", "python", "-Bu", ROOT/"scripts/build_cad.py", exports, cad]
        if args.screenshots:
            command.append("--screenshots")
        subprocess.run(command, check=True, env=dict(os.environ, QT_QPA_PLATFORM="offscreen",
                       XDG_CACHE_HOME=temp, LIBGL_ALWAYS_SOFTWARE="1", PYTHONDONTWRITEBYTECODE="1"))
        report = read(exports/"validation_results.json")
        require(report["reopened"] and report["installation_id"] == uid and
                report["configuration_sha256"] == config_hash, "Invalid CAD result")
        report.update(output=str(target), strict=args.strict)
        site.write(exports/"validation_results.json", report)
        # Serialize the brief ownership check and publication across concurrent generators.
        lock = os.open(target.parent, os.O_DIRECTORY)
        try:
            fcntl.flock(lock, fcntl.LOCK_EX)
            check_owner(target, folder, uid, ref)
            require(hashlib.sha256(source.read_bytes()).hexdigest() == config_hash,
                    "Input changed while generating")
            folder.mkdir(exist_ok=True)
            for file in exports.iterdir():
                require(folder/file.name != source, "Source would collide with export")
            for file in exports.iterdir():
                os.replace(file, folder/file.name)
            os.replace(cad, target)
        finally:
            os.close(lock)
    print("Validated", report["counts"], "\nReport", folder/"validation_results.json")
    print(target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", type=Path, default=EXISTING)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--with-surroundings", action="store_true", help="Use Phase 4 property and separate output")
    parser.add_argument("--strict", action="store_true", help="Reject partial models")
    parser.add_argument("--screenshots", action="store_true", help="Render reopened views via Mesa EGL")
    parser.add_argument("--bungees-mm", nargs=2, type=float, metavar=("START", "END"))
    parser.add_argument("--guy-solids", action="store_true", help="Add display cylinders around exact edges")
    parser.add_argument("--guy-diameter-mm", type=float, default=8., help="Unknown diameter display fallback")
    try:
        generate(parser.parse_args())
    except (OSError, ValueError, OverflowError, subprocess.CalledProcessError, zipfile.BadZipFile,
            ET.ParseError, KeyError) as error:
        sys.exit(f"Generation failed: {error}")
