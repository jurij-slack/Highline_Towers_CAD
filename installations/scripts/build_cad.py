"""Conda FreeCAD batch stage. Only consume validated snapshots in a staging directory."""
import FreeCAD
import FreeCADGui
FreeCADGui.showMainWindow()

import csv
import json
import math
from pathlib import Path
import re
import shutil
import sys
import time
import uuid

import FreeCAD as App
import FreeCADGui as Gui
import Part
from pivy import coin

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"geodata/scripts"))
from site_coordinates import CAD, read, require, write
from validate_cad_installation import validate, site_signature, tree_signature

V = App.Vector
GROUP = "App::DocumentObjectGroup"
SILVER = (.78, .85, .92)
MID = (1., .49, .03)
GUY = (.1, 1., .89)
BUNGEE = (1., .34, .03)
WEBBING = (1., .12, .48)


def properties(obj, **values):
    for key, value in values.items():
        kind = {str: "String", list: "StringList", float: "Float", int: "Integer", V: "Vector"}[type(value)]
        obj.addProperty("App::Property"+kind, key, "Installation")
        setattr(obj, key, value)
        obj.setEditorMode(key, 1)
    return obj


def add(parent, label, kind=GROUP):
    doc = parent.Document if hasattr(parent, "Document") else parent
    name = re.sub("[^A-Za-z0-9_]+", "_", label)[:100]
    obj = doc.addObject(kind, name)
    obj.Label = label
    if doc is not parent:
        parent.addObject(obj)
    return obj


def feature(parent, name, shape, color, width=1., placement=None):
    obj = add(parent, name, "Part::Feature")
    obj.Shape = shape
    if placement is not None:
        obj.Placement = placement
    view = obj.ViewObject
    color = tuple(round(v*255)/255 for v in color)  # FCStd stores 8-bit channels.
    view.ShapeColor = view.LineColor = view.PointColor = color
    view.LineWidth = float(width)
    view.PointSize = 7.
    if shape.Solids:
        view.DisplayMode = "Shaded"
    return obj


def template(path, geo, spec):
    """Take the unplaced native stack once. Preserve source member order in each compound."""
    doc = App.openDocument(str(path))
    require(geo["tower_A"]["position_mm"] == [0, 0, 0] and geo["tower_A"]["rotation_deg"] == 0
            and doc.A_Base_Centre.Shape.Vertexes[0].Point.Length < 1e-6,
            "Legacy A is no longer a local template")
    result = {}
    z = 0
    for i, section in enumerate(geo["sections"], 1):
        prefix = "{type}_{length_mm}_".format(**section) + str(i)
        for group in ("Main_Chords", "Diagonal_Braces", "Transverse_Braces"):
            label = prefix + "_" + group
            members = doc.getObject("A_"+label).Group
            shape = Part.makeCompound([m.Shape.copy() for m in members])
            require(len(shape.Solids) == len(members) > 0 and shape.isValid(), "Bad compound " + label)
            if group == "Main_Chords":
                require(len(members) == 4 and abs(shape.BoundBox.ZMin-z) < 1e-4 and
                        abs(shape.BoundBox.ZLength-section["length_mm"]) < 1e-4, "Stack mismatch " + label)
            result[label] = (shape, [m.Label for m in members], members[0].SectionId, members[0].MaterialId)
        z += section["length_mm"]
    plate = doc.A_Top_Anchor_Plate.Shape.copy()
    box = plate.BoundBox
    require(plate.isValid() and box.ZMin == z and box.ZMax == spec["height_mm"] and
            [box.XLength, box.YLength, box.ZLength] == geo["plate"]["size_mm"] and
            abs(box.Center.x)+abs(box.Center.y) < 1e-6, "Top plate geometry mismatch")
    result["Top_Plate"] = (Part.makeCompound([plate]), ["A_Top_Anchor_Plate"], "", "plate")
    markers = []
    for side in "AB":
        frame = geo["tower_"+side]
        inverse = App.Placement(V(*frame["position_mm"]), App.Rotation(V(0,0,1), frame["rotation_deg"])).inverse()
        for marker in doc.getObject("Attachment_Points_"+side).Group:
            if marker.Label.endswith("_Attachment"):
                markers.append(inverse.multVec(marker.Shape.Vertexes[0].Point))
    for name, point in spec["attachments"].items():
        if point.get("xyz_mm") is None:
            continue
        p = V(*point["xyz_mm"])
        require(any((p-q).Length < 1e-5 for q in markers) and
                plate.distToShape(Part.Vertex(p))[0] < 1e-5,
                f"Catalogue point {name} has no matching native marker on plate")
    App.closeDocument(doc.Name)
    return result


def read_tables(folder):
    tables = {}
    for kind in ("nodes", "elements"):
        with (folder/f"structural_{kind}.csv").open(newline="", encoding="utf-8") as file:
            for row in csv.DictReader(file):
                tables.setdefault(row["tower_id"], {"nodes": [], "elements": []})[kind].append(row)
    return tables


def structural(parent, uid, table, placement):
    group = properties(add(parent, "Graph " + uid), TowerId=uid)
    nodes = {n["node_id"]: V(*[float(n["local_"+k+"_mm"]) for k in "xyz"]) for n in table["nodes"]}
    edges = [Part.makeLine(nodes[e["start_node"]], nodes[e["end_node"]]) for e in table["elements"]]
    properties(feature(group, "Elements " + uid, Part.makeCompound(edges), (.05,.38,.84), 3, placement),
               ElementIds=[e["element_id"] for e in table["elements"]])
    properties(feature(group, "Nodes " + uid, Part.makeCompound([Part.Vertex(v) for v in nodes.values()]),
                       (.95,.28,.05), placement=placement), NodeIds=list(nodes))


def bottom_plate(spec, table):
    """Truss datum at plate upper face. Spigots enter the chord bores."""
    w, t, h = (spec[k] for k in ("width_mm", "plate_mm", "height_mm"))
    est = spec["estimated"]
    blank = Part.makeBox(w, w, t, V(-w/2,-w/2,-t))
    slab = blank.makeFillet(est["corner_radius_mm"], [e for e in blank.Edges if e.BoundBox.ZLength > 0])
    centres = [V(*[float(n["local_"+k+"_mm"]) for k in "xyz"]) for n in table["nodes"]
               if "_Base_Chord_" in n["legacy_references"]]
    require(len(centres)==4 and 0 < est["cone_tip_mm"] < est["cone_base_mm"] < 42.3,
            "Check H34V connector fit")
    cones = [Part.makeCone(est["cone_base_mm"]/2, est["cone_tip_mm"]/2, h-t, c) for c in centres]
    return (Part.makeCompound([slab,*cones]), ["A_Foot"]+[f"A_Cone_{j}" for j in range(1,5)],
            "", spec["material"])


def positions(doc, data, parts, tables):
    config = data["configuration"]
    towers = add(doc.Installation, "Towers")
    anchors = add(doc.Installation, "Ground Anchors")
    points = add(doc.Installation, "Attachment Points")
    graphs = add(doc, "Structural Reference")
    for t in config["towers"]:
        uid, yaw = t["id"], t["rotation_deg"]
        representation = data["representations"].get(uid)
        if not representation:
            continue
        base = V(*data["positions_mm"][uid])
        placement = App.Placement(base, App.Rotation(V(0,0,1), yaw))
        group = properties(add(towers, "Tower "+uid), TowerId=uid, TowerType=t["tower_type"],
                           AttachmentLayout=t.get("attachment_layout") or "default",
                           BaseMm=base, YawDeg=float(yaw), PositionSource=t["position_source"],
                           SourceRecord=json.dumps(t), Representation=representation)
        if representation == "marker":
            feature(group, "Planning only "+uid, Part.Vertex(0,0,0), (1.,.25,.1), placement=placement)
        else:
            side = tables[uid]["nodes"][0]["legacy_side"]
            for name, (shape, members, section, material) in parts.items():
                color = (.96,.66,.23) if name == "Top_Plate" else SILVER
                obj = feature(group, uid+" "+name, shape, color, placement=placement)
                if name == "Bottom_Plate":
                    spec = config["bottom_plate"]
                    properties(obj, PlateSpec=json.dumps(spec), TotalMassKg=float(spec["mass_kg"]))
                properties(obj, Component=name, SourceMembers=members, SectionId=section, MaterialId=material,
                           MemberIds=[uid+"/"+side+member[1:] for member in members])
            structural(graphs, uid, tables[uid], placement)
        refs = properties(add(points, "References "+uid), TowerId=uid)
        axes = Part.makeCompound([Part.makeLine(V(), p) for p in (V(700,0,0),V(0,700,0),V(0,0,700))])
        axis = feature(refs, "Local axes "+uid, axes, SILVER, 3, placement)
        axis.ViewObject.LineColorArray = [(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)]
        for name, point in data["attachment_definitions"][uid].items():
            if point.get("xyz_mm") is None:
                continue
            local = V(*point["xyz_mm"])
            marker = feature(refs, uid+" "+point.get("label", name), Part.Vertex(local),
                             WEBBING if point.get("role") == "highline" else GUY, placement=placement)
            association = data["structural_associations"].get(uid, {}).get(name, {})
            properties(marker, AttachmentId=name, LocalMm=local, Evidence=point["status"],
                       AttachmentRole=point.get("role") or "unspecified", PointSource=point.get("source",""),
                       AttachmentLayout=group.AttachmentLayout,
                       MechanicalAssociation=association.get("mechanical_association") or "Unresolved",
                       CatalogueType=t["tower_type"])
    for a in config["ground_anchors"]:
        uid = a["id"]
        xyz = data["positions_mm"][uid]
        if xyz and None not in xyz:
            p = V(*xyz)
            # The centred symbol crosses the lifted display drape. Its point remains at exact Z.
            marker = Part.makeCompound([Part.Vertex(p), Part.makeSphere(150., p)])
            obj = feature(anchors, "Anchor "+uid, marker, (1.,.35,.04))
            obj.ViewObject.PointSize = 10.
            properties(obj, AnchorId=uid, ReferenceMm=p, PositionSource=a["position_source"],
                       SourceRecord=json.dumps(a), Purpose="Centred symbol only, foundation unknown")
    points.Visibility = graphs.Visibility = False


def details(doc, data):
    config = data["configuration"]
    if "excavation" in config:
        pits = add(doc.Installation, "Excavations")
        sections = add(doc, "Foundation Sections")
        spec, plate = config["excavation"], config["bottom_plate"]
        for tower in doc.Towers.Group:
            foot = next(p for p in tower.Group if p.Component == "Bottom_Plate")
            bottom = -plate["plate_mm"]
            top = data["terrain_z_mm"][tower.TowerId] - tower.BaseMm.z
            slope = 1/math.tan(math.radians(spec["angle_deg"]))
            half = plate["width_mm"]/2 + spec["bottom_gap_mm"]
            def square(z):
                a = half + (z-bottom)*slope
                return Part.makePolygon([V(i*a,j*a,z) for i,j in
                                         [(-1,-1),(1,-1),(1,1),(-1,1),(-1,-1)]])
            shape = Part.makeLoft([square(bottom),square(top)], True, True)
            pit = feature(pits, "Opening "+tower.TowerId, shape, (.65,.39,.17),
                          placement=foot.Placement)
            # Actual section through the two near leg axes. Keep it separate
            # from the assembly and the unmodified site mesh.
            y = min(foot.Placement.inverse().multVec(s.CenterOfMass).y
                    for s in foot.Shape.Solids[1:])
            cut = Part.makePlane(1000, 500, V(-500,y,420), V(0,1,0), V(1,0,0))
            plane = foot.Placement
            cut.Placement = plane.multiply(cut.Placement)
            profile = shape.copy()
            profile.Placement = plane
            feature(sections, "Pit section "+tower.TowerId, profile.section(cut), (.55,.27,.12), 5)
            for part in tower.Group:
                if part.Component == "Bottom_Plate" or part.Component.startswith("H34V_3000"):
                    section = part.Shape.common(cut)
                    if section.Faces:
                        feature(sections, "Section "+part.Label, section, (.15,.36,.48))
            pit.ViewObject.Transparency = 78
            pit.ViewObject.DisplayMode = "Flat Lines"
            properties(pit, TowerId=tower.TowerId, WallAngleDeg=float(spec["angle_deg"]),
                       BottomGapMm=float(spec["bottom_gap_mm"]))
        sections.Visibility = False
    loops = [g for g in config["guy_lines"] if "loop" in g]
    if loops:
        parent = add(doc.Installation, "Bowlines")
        strips = add(doc.Installation, "Outgoing Webbing")
        for line in loops:
            uid, key = line["tower_id"], line["attachment_id"]
            spec = data["attachment_definitions"][uid][key]
            centre = V(*data["attachments_mm"][uid][key])
            r, w = spec["chord_radius_mm"], spec["width_mm"]
            p = centre-V(0,0,w/2)
            band = Part.makeCylinder(r+spec["thickness_mm"], w, p).cut(Part.makeCylinder(r,w,p)).Solids[0]
            obj = feature(parent, "Bowline "+line["anchor_id"], band, MID)
            # Display ribbon leaves the outside of the band. The analytical
            # reference edge retains the centreline endpoint.
            anchor = V(*data["positions_mm"][line["anchor_id"]])
            radial = anchor-centre
            radial.z = 0.
            radial.normalize()
            start = centre + radial*(r+spec["thickness_mm"]*.5)
            tangent = anchor-start
            span = tangent.Length
            tangent.normalize()
            transverse = V(0,0,1).cross(radial)
            normal = tangent.cross(transverse)
            ribbon = Part.makeBox(span,w,spec["thickness_mm"])
            ribbon.Placement = App.Placement(start-transverse*(w/2)-normal*(spec["thickness_mm"]/2),
                                             App.Rotation(tangent,transverse,normal,"XYZ"))
            feature(strips, "Webbing "+line["anchor_id"], ribbon, MID)
            properties(obj, TowerId=uid, AttachmentId=key, WebbingId=spec["webbing_id"],
                       NodeId=data["structural_associations"][uid][key]["mechanical_association"])


def connections(doc, data):
    for kind, label in (("highlines", "Highlines"), ("guy_lines", "Guy Lines")):
        parent = add(doc.Installation, label)
        for line in data["configuration"][kind]:
            uid = line["id"]
            geo = data["lines"][uid]
            if geo["straight_mm"] is None or line.get("status") == "unresolved":
                continue
            start, end = V(*geo["start_mm"]), V(*geo["end_mm"])
            axis = (end-start) / geo["straight_mm"]
            if kind == "guy_lines":
                display = data["guy_display"][uid]
                shape = Part.makeLine(start, end)
                if data["guy_solids"] and "loop" not in line:
                    cylinder = Part.makeCylinder(display["diameter_mm"]/2, geo["straight_mm"], start, axis)
                    shape = Part.makeCompound([shape, cylinder])
                obj = feature(parent, uid if uid.startswith("Guy_") else "Guy "+uid, shape, MID if "loop" in line else GUY, 3)
                if data["guy_solids"] and "loop" not in line:
                    obj.ViewObject.DisplayMode = "Flat Lines"
                properties(obj, TowerId=line["tower_id"], AttachmentId=line["attachment_id"],
                           AnchorId=line["anchor_id"], InclinationDeg=float(geo["inclination_deg"]))
                if "loop" in line:
                    properties(obj, WidthMm=float(display["width_mm"]), ThicknessMm=float(display["thickness_mm"]),
                               WebbingId=display["webbing_id"])
                else:
                    properties(obj, DisplayDiameterMm=float(display["diameter_mm"]), DiameterSource=display["source"])
            else:
                obj = add(parent, "Highline "+uid)
                comp = data["components"][uid]
                a, b = comp["start_bungee_mm"], comp["end_bungee_mm"]
                p, q = start+axis*(a or 0), end-axis*(b or 0)
                for name, u, v, length in [("Start bungee", start, p, a), ("Webbing", p, q, comp["webbing_mm"]),
                                            ("End bungee", q, end, b)]:
                    if length is None:
                        continue
                    web = name == "Webbing"
                    part = feature(obj, name+" "+uid, Part.makeLine(u,v), WEBBING if web else BUNGEE, 5 if web else 7)
                    properties(part, SchematicMm=float(length), Component=name,
                               MaterialId=data["webbing_material"] if web else "bungee")
                    if not web:
                        properties(part, RestMm=float(data["bungee"]["unstretched_length_mm"]),
                                   MaximumMm=float(data["bungee"]["maximum_length_mm"]))
                properties(obj, StartReference=json.dumps(line["start"]), EndReference=json.dumps(line["end"]),
                           SchematicMm=json.dumps(comp), InstalledWebbingMm=str(line.get("installed_webbing_mm") or "unknown"),
                           WebbingRestMm=str(data["webbing_rest_mm"] or "unknown"))
            properties(obj, ConnectionId=uid, SourceRecord=json.dumps(line), ConfigurationPath=data["source"],
                       ConfigurationStatus=line.get("status","planning"), AttachmentEvidence=geo["attachment_status"],
                       GeometryStatus="Straight schematic", StartMm=start, EndMm=end,
                       HorizontalMm=float(geo["horizontal_mm"]), StraightMm=float(geo["straight_mm"]),
                       DeltaZMm=float(geo["dz_mm"]))


def main(folder, cad, capture):
    start = time.perf_counter()
    require(not cad.exists() and not cad.is_symlink() and cad.parent != folder and
            all(not path.resolve().is_relative_to(ROOT/name)
                for path in (cad, folder) for name in ("geodata", "models")),
            "Expected fresh staging paths outside protected sources")
    data = read(folder/"resolved_geometry.json")
    tables = read_tables(folder)
    config, sources = data["configuration"], data["sources"]
    parts = {}
    if "legacy_12m" in data["representations"].values():
        parts = template(ROOT/sources["native"], read(ROOT/sources["geometry"]), data["tower_types"]["legacy_12m"])
    if "bottom_plate" in config:
        # The two instances use the identical local H34V frame.
        parts = {"Bottom_Plate":bottom_plate(config["bottom_plate"], next(iter(tables.values()))), **parts}
    selected = ROOT/sources["site"]
    require(selected in (CAD,CAD.with_name("Property_1824_with_surroundings.FCStd")), "Unexpected site model")
    if selected != CAD:
        from surroundings_cad import validate_context
        context = read(ROOT/"geodata/processed/phase4/resolved_surroundings.json")
    source = cad.parent/("source-"+cad.name)
    shutil.copyfile(selected, source)
    doc = App.openDocument(str(source))
    # Save As retains the source UUID. Give each derived file an independent identity
    # so the property and multiple installation variants can be opened together.
    property_uid = str(doc.Uid)
    doc.Uid = str(uuid.uuid4())
    doc.recompute()
    require(not doc.Installation.Group, "Occupied property installation group")
    site = site_signature(doc)
    doc.Label = config["name"]
    add_meta = add(doc, "Installation Metadata", "App::FeaturePython")
    properties(add_meta, InstallationId=config["id"], InstallationName=config["name"],
               ConfigurationPath=data["source"], ConfigurationNotes=config.get("notes",""),
               ConfigurationSha256=data["configuration_sha256"], Sources=json.dumps(sources),
               Issues=[json.dumps(issue) for issue in data["issues"]],
               Scope="Planning geometry only. Straight schematic rigging. No structural verification.")
    positions(doc, data, parts, tables)
    details(doc, data)
    connections(doc, data)
    doc.recompute()
    tree = tree_signature(doc)
    view = Gui.activeDocument().activeView()
    view.setAnimationEnabled(False)
    view.viewAxonometric()
    view.fitAll()
    doc.saveAs(str(cad))
    App.closeDocument(doc.Name)
    saved = time.perf_counter()
    doc = App.openDocument(str(cad))
    require(str(doc.Uid) != property_uid, "Reused property document UUID")
    doc.recompute()
    opened = time.perf_counter()
    report = validate(doc, data, tables, parts, tree, site)
    report.update(installation_id=config["id"], source=data["source"], configuration_sha256=data["configuration_sha256"],
                  issues=data["issues"], reopened=True, objects=len(doc.Objects), bytes=cad.stat().st_size,
                  generation_s=saved-start, reopen_s=opened-saved, validation_s=time.perf_counter()-opened,
                  freecad=App.Version()[:3], components=data["components"], guy_display=data["guy_display"],
                  sources=sources, guy_solids=data["guy_solids"],
                  attachment_definitions=data["attachment_definitions"], attachments_mm=data["attachments_mm"],
                  structural_associations=data["structural_associations"],
                  incomplete=[issue for issue in data["issues"] if issue[0]=="incomplete"],
                  terrain_z_mm=data["terrain_z_mm"],
                  positions_mm=data["positions_mm"], lines=data["lines"])
    if selected != CAD:
        report["surroundings"] = validate_context(doc,context)
    if capture:
        from installation_views import screenshots
        report["views"] = screenshots(doc, folder)
    write(folder/"validation_results.json", report)
    print("Reopened and checked", len(doc.Objects), "objects")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), "--screenshots" in sys.argv[3:])
