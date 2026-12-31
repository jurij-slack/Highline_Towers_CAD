"""Read-only adapters for the legacy truss catalogue and tower-only structural graph."""
import csv
import math

from installation_config import read, require
from installation_geometry import ROOT, site_to_tower, tower_to_site

MODELS = ROOT.parent / "models"
REFERENCE = "models/config/geometry.json"
NATIVE = "models/models/Highline_Permarig.FCStd"
GEOMETRY = read(ROOT.parent / REFERENCE)
ANCHORS = {a["id"]: a for a in read(MODELS / "config/ground_anchors.json")}


def check_catalogue(spec):
    sections = GEOMETRY["sections"]
    truss = read(MODELS / "config/truss_types.json")[sections[0]["type"]]
    height = sum(s["length_mm"] for s in sections) + GEOMETRY["plate"]["size_mm"][2]
    require(spec.get("height_mm") == height and spec.get("plate_size_mm") == GEOMETRY["plate"]["size_mm"] and
            spec.get("footprint_mm") == [truss["nominal_external_mm"]]*2,
            "legacy_12m dimensions disagree with legacy stack and nominal footprint")
    legacy = GEOMETRY["highline_attachment_local_mm"]
    offsets = {"highline_pos_x": legacy["A"], "highline_neg_x": legacy["B"]}
    for anchor in ANCHORS.values():
        x, y, z = anchor["attachment_local_mm"]
        name = "guy_{}_x_{}_y".format("pos" if x > 0 else "neg", "pos" if y > 0 else "neg")
        offsets[name] = [x, y, z]
    for key, xyz in offsets.items():
        actual = spec["attachments"].get(key, {}).get("xyz_mm")
        require(actual == xyz, f"legacy_12m.{key} catalogue {actual} differs from CAD reference {xyz}")


def structural_source(plan, uid):
    # The physical stacks are identical. The two exported plate graphs differ.
    names = {line[end].get("attachment_id") for line in plan.data["highlines"]
             for end in ("start", "end") if line[end]["tower_id"] == uid}
    return "B" if "highline_neg_x" in names and "highline_pos_x" not in names else "A"


def rows(name):
    with (MODELS / f"exports/{name}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def local_graph(side):
    frame = GEOMETRY["tower_" + side]
    nodes = {}
    for row in rows("nodes"):
        xyz = [float(row[k+"_mm"]) for k in "xyz"]
        nodes[row["node_id"]] = site_to_tower(xyz, frame["position_mm"], frame["rotation_deg"])
    elements = [r for r in rows("elements") if r["element_type"] in ("beam", "rigid_link")
                and r["element_id"].startswith(side)]
    used = {e[k] for e in elements for k in ("start_node", "end_node")}
    # Retain the deliberately isolated base centre. Never add connections.
    used.update(k for k, xyz in nodes.items() if xyz == (0, 0, 0))
    require(elements and used <= nodes.keys() and len({e["element_id"] for e in elements}) == len(elements),
            "Incomplete or duplicate legacy tower graph")
    sections = {r["section_id"] for r in rows("cross_sections")}
    materials = read(MODELS/"config/materials.json")
    for e in elements:
        require(e["material_id"] in materials and
                (e["element_type"] == "rigid_link" or e["cross_section_id"] in sections),
                "Unknown material or section for " + e["element_id"])
        length = math.dist(nodes[e["start_node"]], nodes[e["end_node"]])
        require(length > 0 and abs(length - float(e["geometric_length_mm"])) < 1e-5,
                "Invalid source element " + e["element_id"])
    labels = {}
    for r in rows("attachment_support_points"):
        if r["id"].startswith(side) and r["type"] != "ground_anchor":
            xyz = [float(r[k+"_mm"]) for k in "xyz"]
            point = site_to_tower(xyz, frame["position_mm"], frame["rotation_deg"])
            labels.setdefault(point, []).append(r["id"])
    local = {k:v for k,v in nodes.items() if k in used}
    require(labels.keys() <= set(local.values()), "Missing legacy interface or support node")
    return local, elements, labels


def structure(plan, representations, issues, associations):
    graphs, nodes, elements = {}, [], []
    for t in plan.data["towers"]:
        uid = t["id"]
        if representations.get(uid) != "legacy_12m":
            continue
        side = structural_source(plan, uid)
        if side not in graphs:
            graphs[side] = local_graph(side)
        local, edges, labels = graphs[side]
        common = dict(tower_id=uid, tower_type=t["tower_type"], legacy_side=side)
        for key, point in local.items():
            xyz = tower_to_site(point, plan.positions[uid], t["rotation_deg"])
            nodes.append(dict(**common, node_id=f"{uid}/{key}", local_id=key,
                              legacy_references="|".join(labels.get(point, [])),
                              **dict(zip(("local_x_mm", "local_y_mm", "local_z_mm"), point)),
                              **dict(zip(("x_mm", "y_mm", "z_mm"), xyz))))
        for e in edges:
            row = dict(**common, local_id=e["element_id"], **e)
            for key in ("start_node", "end_node", "element_id", "member_id"):
                row[key] = uid + "/" + e[key]
            elements.append(row)
        used = {ref.get("attachment_id") for line in plan.data["highlines"]
                for ref in (line["start"], line["end"]) if ref["tower_id"] == uid}
        used.update(g.get("attachment_id") for g in plan.data["guy_lines"] if g["tower_id"] == uid)
        associations[uid] = {}
        for key, spec in plan.attachment_specs[uid].items():
            point = spec.get("xyz_mm")
            coincident = [uid+"/"+k for k,p in local.items() if point and math.dist(point,p) < 1e-5]
            associations[uid][key] = dict(coincident_node_ids=coincident, mechanical_association=None)
            if key in used and point and not coincident:
                issues.append(("warning", uid, f"{key} has no node in legacy {side} graph. "
                               "Mechanical association unresolved. No link added."))
    return nodes, elements


def write_structure(folder, tables):
    for name, records, fields in [
        ("nodes", tables[0], "node_id legacy_references local_x_mm local_y_mm local_z_mm x_mm y_mm z_mm".split()),
        ("elements", tables[1], list(rows("elements")[0])),
    ]:
        with (folder / f"structural_{name}.csv").open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, ["tower_id", "tower_type", "legacy_side", "local_id", *fields])
            writer.writeheader()
            writer.writerows(records)
