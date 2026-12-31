"""Schema 1, validated installation snapshots and edits, independent of the GUI."""
from copy import deepcopy
import json
import math
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from installation_geometry import FRAME, ROOT, SITE_ID, Property, segment, tower_to_site

CONFIGS = ROOT / "configurations"
EXISTING = CONFIGS / "existing_permarig.json"
CATALOGUE = ROOT / "catalogue/tower_types.json"
POINTS = ("towers", "ground_anchors")
LINES = ("highlines", "guy_lines")
GROUPS = POINTS + LINES
SOURCES = ("unassigned", "orthophoto_estimate", "user_defined", "field_measurement", "surveyed")
STATUSES = ("planning", "provisional", "unresolved", "confirmed")
POINT_STATUSES = ("legacy_cad", "provisional", "planning", "confirmed")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            require(key not in result, f"Duplicate JSON key {key}")
            result[key] = value
        return result
    return json.loads(Path(path).read_text(encoding="utf-8"), object_pairs_hook=unique)


def number(n):
    return isinstance(n, (float, int)) and not isinstance(n, bool) and math.isfinite(n)


def identifier(value):
    return isinstance(value, str) and value and value == value.strip()


def check_types(types):
    require(isinstance(types, dict) and types, "Empty or invalid tower catalogue")
    for key, spec in types.items():
        require(identifier(key) and isinstance(spec, dict) and identifier(spec.get("name")),
                f"Invalid tower type {key}")
        status = spec.get("geometry_status")
        require(status in ("legacy_cad", "planning"), f"{key} needs a geometry status")
        height, footprint = spec.get("height_mm"), spec.get("footprint_mm")
        require(height is None or (number(height) and height > 0), f"{key} invalid height_mm")
        require(footprint is None or (isinstance(footprint, list) and len(footprint) == 2
                and all(number(n) and n > 0 for n in footprint)), f"{key} invalid footprint_mm")
        check_attachments(key, spec.get("attachments"))
        plate = spec.get("plate_size_mm")
        require(plate is None or (isinstance(plate, list) and len(plate) == 3 and
                all(number(n) and n > 0 for n in plate)), f"{key} invalid plate dimensions")
        layouts = spec.get("attachment_layouts", {})
        require(isinstance(layouts, dict), f"{key} invalid attachment layouts")
        for layout, entry in layouts.items():
            require(identifier(layout) and isinstance(entry, dict) and identifier(entry.get("name")),
                    f"{key} invalid layout {layout}")
            check_attachments(f"{key}.{layout}", entry.get("attachments"))


def check_attachments(key, points):
    require(isinstance(points, dict), f"{key} needs attachments")
    for name, point in points.items():
        require(identifier(name) and isinstance(point, dict) and point.get("status") in POINT_STATUSES
                and point.get("role") in (None, "highline", "guy")
                and identifier(point.get("label", name)) and isinstance(point.get("source", ""), str),
                f"{key} invalid attachment {name}")
        xyz = point.get("xyz_mm")
        require(xyz is None or (isinstance(xyz, list) and len(xyz) == 3 and all(map(number, xyz))),
                f"{key}.{name} invalid xyz_mm")


def attachment_definitions(spec, tower):
    """Select a complete layout. References never fall through to a different layout."""
    key = tower.get("attachment_layout")
    if key is None:
        return spec["attachments"]
    layouts = spec.get("attachment_layouts", {})
    require(identifier(key) and key in layouts, f"{tower['id']} unknown attachment layout {key}")
    return layouts[key]["attachments"]


def catalogue(path=CATALOGUE):
    doc = read(path)
    require(isinstance(doc, dict) and type(doc.get("schema_version")) is int and doc["schema_version"] == 1
            and doc.get("local_frame") == "base_centre_xyz_up_mm", "Unsupported catalogue frame")
    check_types(doc.get("types"))
    return doc["types"]


def new_config(uid, name):
    return dict(schema_version=1, id=uid, name=name, description="", site_id=SITE_ID,
                coordinate_system=deepcopy(FRAME), notes="", **{k: [] for k in GROUPS})


def new_point(uid, tower_type=None):
    item = dict(id=uid, position=dict(x_mm=None, y_mm=None), elevation_mode="terrain",
                manual_z_mm=None, elevation_offset_mm=0, position_source="unassigned",
                position_uncertainty_mm=None, notes="")
    if tower_type is not None:
        item.update(tower_type=tower_type, rotation_deg=0)
    return item


def endpoints(group, line):
    if group == "highlines":
        return [line.get("start"), line.get("end")]
    return [line]


def check_point(item, tower, types):
    uid = item["id"]
    pos = item.get("position")
    require(isinstance(pos, dict) and {"x_mm", "y_mm"} <= pos.keys(), f"{uid} needs x_mm, y_mm")
    xy = pos["x_mm"], pos["y_mm"]
    require(xy == (None, None) or all(map(number, xy)), f"{uid} enter both X and Y or neither")
    source = item.get("position_source")
    require(source in SOURCES and (source == "unassigned") == (xy[0] is None),
            f"{uid} set position source to match assignment")
    require(item.get("elevation_mode") in ("terrain", "manual"), f"{uid} invalid elevation mode")
    require(number(item.get("elevation_offset_mm")), f"{uid} invalid elevation_offset_mm")
    for key in ("manual_z_mm", "position_uncertainty_mm"):
        n = item.get(key)
        require(n is None or (number(n) and (key == "manual_z_mm" or n >= 0)), f"{uid} invalid {key}")
    if tower:
        key = item.get("tower_type")
        require(identifier(key) and key in types, f"{uid} unknown tower type {key}")
        require(number(item.get("rotation_deg")), f"{uid} invalid rotation_deg")


class Installation:
    """Treat data as read-only. Edits return a fresh, fully evaluated snapshot."""
    def __init__(self, data, types=None, prop=None):
        require(isinstance(data, dict) and type(data.get("schema_version")) is int
                and data["schema_version"] == 1, "Expected installation schema_version 1")
        require(data.get("site_id") == SITE_ID and data.get("coordinate_system") == FRAME,
                "Wrong property, Phase 2 frame or units")
        require(identifier(data.get("id")) and identifier(data.get("name"))
                and isinstance(data.get("description"), str) and isinstance(data.get("notes", ""), str),
                "Installation needs id, name and text description")
        self.types = catalogue() if types is None else types
        if types is not None:
            check_types(types)
        self.property = prop if prop is not None else Property()
        self.data = data
        self.objects, self.kinds, self.issues = {}, {}, []
        self.attachment_specs = {}
        self.positions, self.ground, self.attachments, self.lines = {}, {}, {}, {}
        for group in GROUPS:
            require(isinstance(data.get(group), list), f"Expected array {group}")
            for item in data[group]:
                require(isinstance(item, dict) and identifier(item.get("id")), f"Invalid ID in {group}")
                uid = item["id"]
                require(uid not in self.objects, f"Duplicate object ID {uid}")
                for key in ("notes", "description"):
                    require(isinstance(item.get(key, ""), str), f"{uid} invalid {key}")
                self.objects[uid] = item
                self.kinds[uid] = group
                if group in POINTS:
                    self._place(item, group == "towers")
                else:
                    self._connect(item, group)
        if "excavation" in data:
            pit = data["excavation"]
            require(number(pit.get("angle_deg")) and 0 < pit["angle_deg"] <= 90
                    and number(pit.get("bottom_gap_mm")) and pit["bottom_gap_mm"] >= 0
                    and "bottom_plate" in data, "Invalid excavation")
        for line in data["guy_lines"]:
            if "loop" in line:
                require(any("loop" not in g and g["tower_id"] == line["tower_id"]
                            and g["anchor_id"] == line["anchor_id"] for g in data["guy_lines"]),
                        "Loop needs a shared upper anchor")
        if not data["towers"]:
            self.issues.append(("incomplete", "", "No towers"))
        json.dumps(data, allow_nan=False)

    @classmethod
    def load(cls, path=EXISTING, **kwargs):
        return cls(read(path), **kwargs)

    def _place(self, item, tower):
        check_point(item, tower, self.types)
        uid, pos = item["id"], item["position"]
        xy = pos["x_mm"], pos["y_mm"]
        ground = base = None
        if xy[0] is None:
            self.issues.append(("incomplete", uid, "Position unassigned"))
        else:
            if not self.property.contains(xy):
                self.issues.append(("warning", uid, "Outside target parcel"))
            try:
                ground = float(self.property.terrain.local(xy))
            except ValueError:
                self.issues.append(("warning", uid, "Outside terrain or invalid DGM cell"))
            z = item.get("manual_z_mm")
            if item["elevation_mode"] == "terrain":
                z = None if ground is None else ground + item["elevation_offset_mm"]
            if z is None:
                self.issues.append(("incomplete", uid, "Base elevation unavailable"))
            base = (*xy, z)
        self.positions[uid], self.ground[uid] = base, ground
        if tower:
            spec = self.types[item["tower_type"]]
            if spec["geometry_status"] == "planning":
                self.issues.append(("warning", uid, "Planning-only tower"))
            if spec.get("height_mm") is None or spec.get("footprint_mm") is None:
                self.issues.append(("incomplete", uid, "Tower dimensions incomplete"))
            self.attachment_specs[uid] = attachment_definitions(spec, item)
            self.attachments[uid] = {
                name: tower_to_site(p["xyz_mm"], base, item["rotation_deg"])
                if base and p.get("xyz_mm") is not None else None
                for name, p in self.attachment_specs[uid].items()
            }

    def _connect(self, line, group):
        uid = line["id"]
        status = line.get("status", "planning")
        require(status in STATUSES, f"{uid} invalid connection status")
        if status in ("unresolved", "provisional"):
            self.issues.append(("incomplete" if status == "unresolved" else "warning",
                                uid, f"Connection {status}"))
        points, bases, evidence = [], [], []
        for ref in endpoints(group, line):
            require(isinstance(ref, dict), f"{uid} needs endpoint")
            tower, name = ref.get("tower_id"), ref.get("attachment_id")
            require(identifier(tower) and tower in self.attachments, f"{uid} unknown tower {tower}")
            require(name is None or identifier(name), f"{uid} invalid attachment ID")
            if group == "guy_lines" and "loop" in line:
                from tower_reference import loop_spec, structural_source
                require(name and name not in self.attachment_specs[tower], "Duplicate loop attachment")
                spec = loop_spec(line, structural_source(self, tower))
                self.attachment_specs[tower] = {**self.attachment_specs[tower], name: spec}
                base = self.positions[tower]
                self.attachments[tower][name] = tower_to_site(
                    spec["xyz_mm"], base, self.objects[tower]["rotation_deg"]) if base else None
            point = self.attachment_specs[tower].get(name)
            if point and group == "guy_lines" and point.get("role") == "highline":
                self.issues.append(("warning", uid, f"Guy uses highline-only attachment {tower} / {name}"))
            if not point or point.get("xyz_mm") is None:
                self.issues.append(("incomplete", uid, f"Unresolved attachment {tower} / {name or 'unset'}"))
            elif point["status"] == "provisional":
                self.issues.append(("warning", uid, f"Provisional attachment {tower} / {name}"))
            evidence.append(point["status"] if point else "unresolved")
            points.append(self.attachments[tower].get(name))
            bases.append(self.positions[tower])
        if group == "guy_lines":
            anchor = line.get("anchor_id")
            require(identifier(anchor) and self.kinds.get(anchor) == "ground_anchors",
                    f"{uid} unknown ground anchor {anchor}")
            points.append(self.positions[anchor])
        result = segment(*points)
        result["attachment_status"] = evidence
        if group == "highlines":
            require(line["start"]["tower_id"] != line["end"]["tower_id"],
                    f"{uid} needs two distinct towers")
            for key in ("nominal_base_mm", "installed_webbing_mm"):
                n = line.get(key)
                require(n is None or (number(n) and n > 0), f"{uid} invalid {key}")
            result["bases"] = segment(*bases)
            nominal = line.get("nominal_base_mm")
            run = result["bases"]["horizontal_mm"]
            result["base_delta_mm"] = run-nominal if nominal and run is not None else None
            result["installed_webbing_mm"] = line.get("installed_webbing_mm")
        if result["straight_mm"] is None:
            self.issues.append(("incomplete", uid, "Endpoint geometry unavailable"))
        self.lines[uid] = result

    def resolved(self):
        """Shared JSON handover for the validator and downstream CAD tools."""
        return dict(configuration=self.data, tower_types=self.types,
                    positions_mm=self.positions, terrain_z_mm=self.ground,
                    attachment_definitions=self.attachment_specs, attachments_mm=self.attachments,
                    lines=self.lines, issues=self.issues)

    def revised(self, data):
        return Installation(data, self.types, self.property)

    def duplicate(self, uid, name):
        require(uid != self.data["id"], "Choose a new installation ID")
        return self.revised(dict(deepcopy(self.data), id=uid, name=name))

    def edit(self, group, record, old_id=None):
        """Add or replace one object. Propagate renames in the same transaction."""
        require(group in GROUPS, "Invalid collection")
        data = deepcopy(self.data)
        if old_id is None:
            data[group].append(deepcopy(record))
        else:
            require(self.kinds.get(old_id) == group, "Unknown object")
            index = data[group].index(self.objects[old_id])
            data[group][index] = deepcopy(record)
            for kind in LINES:
                for line in data[kind]:
                    if group == "ground_anchors" and kind == "guy_lines" and line["anchor_id"] == old_id:
                        line["anchor_id"] = record["id"]
                    if group == "towers":
                        for ref in endpoints(kind, line):
                            if ref["tower_id"] == old_id:
                                ref["tower_id"] = record["id"]
        changed = self.revised(data)
        if (group == "towers" and old_id is not None
                and any(self.objects[old_id].get(k) != record.get(k)
                        for k in ("tower_type", "attachment_layout"))):
            available = changed.attachment_specs[record["id"]]
            conflicts = [f"{line['id']} / {ref['attachment_id']}" for k in LINES
                         for line in data[k] for ref in endpoints(k, line)
                         if ref["tower_id"] == record["id"] and ref.get("attachment_id")
                         and available.get(ref["attachment_id"], {}).get("xyz_mm") is None]
            require(not conflicts, "Incompatible attachments. Edit these lines first and select "
                    "an alternative or unset the attachment.\n" + "\n".join(conflicts))
        return changed

    def moved(self, uid, x_mm, y_mm):
        require(self.kinds.get(uid) in POINTS, "Select a tower or anchor")
        item = dict(self.objects[uid], position=dict(self.objects[uid]["position"], x_mm=x_mm, y_mm=y_mm),
                    position_source="orthophoto_estimate", position_uncertainty_mm=None)
        return self.edit(self.kinds[uid], item, uid)

    def remove(self, uid):
        data = deepcopy(self.data)
        deps = [line["id"] for k in LINES for line in data[k]
                if (k == "guy_lines" and line["anchor_id"] == uid)
                or any(ref["tower_id"] == uid for ref in endpoints(k, line))]
        require(not deps, f"{uid} is referenced. Remove or redirect first: " + ", ".join(deps))
        data[self.kinds[uid]].remove(self.objects[uid])
        return self.revised(data)

    def save(self, path):
        target = Path(path).resolve()
        require(target.suffix.lower() == ".json" and not any(target.is_relative_to(p)
                for p in (ROOT.parent/"models", ROOT.parent/"geodata", ROOT/"catalogue")),
                "Choose an installation JSON outside the catalogue, models and geodata")
        self.revised(self.data)
        text = json.dumps(self.data, allow_nan=False, ensure_ascii=False, indent=2) + "\n"
        tmp = NamedTemporaryFile(mode="w", encoding="utf-8", dir=target.parent, delete=False)
        try:
            with tmp:
                tmp.write(text)
                tmp.flush()
                os.fsync(tmp.fileno())
            os.replace(tmp.name, target)
        finally:
            Path(tmp.name).unlink(missing_ok=True)
