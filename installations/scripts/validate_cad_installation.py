"""Checks on the reopened FCStd, independent of object labels and name sanitization."""
import hashlib
import json
import math

import FreeCAD as App
import Part
import numpy as np

from site_coordinates import OUT, ORIGIN, read, require

V = App.Vector
TOL = 1e-5


def close(a, b, where):
    error = abs(a-b) if isinstance(a, (int,float)) else math.dist(a,b)
    require(error <= TOL, f"{where} error {error}, expected {b}, got {a}")


def site_signature(doc):
    frame = doc.Coordinate_Reference
    require(frame.EPSG == 31254 and list(frame.OriginMetres) == ORIGIN.tolist()
            and frame.MillimetresPerMetre == 1000 and doc.Geographic_Metadata.ParcelNumber == "1824",
            "Wrong property frame")
    buffers = read(OUT/"buffers.json")
    for name, digest in buffers.items():
        obj = doc.getObject(name)
        require(hashlib.sha256(obj.Buffer.encode()).hexdigest() == digest and
                obj.ViewObject.RootNode.getNumChildren() > 0, "Lost embedded display " + name)
    require(doc.DGM_Ground_Mesh.Visibility and doc.Orthophoto_Visualization.Visibility and
            doc.Property_1824_Boundary.Visibility and doc.Boundary_Highlight.Visibility and
            not doc.DOM_Surface_Mesh.Visibility, "Unexpected property visibility")
    signature = dict(buffers=buffers)
    for name, obj in (("terrain", doc.DGM_Ground_Mesh), ("surface", doc.DOM_Surface_Mesh)):
        verts, faces = obj.Mesh.Topology
        with np.load(OUT/f"{name}.npz") as source:
            xyz = np.array([list(v) for v in verts])
            error = float(np.max(np.abs(xyz-source["vertices_mm"])))
            require(error < .02 and np.array_equal(faces, source["faces"]) and obj.Placement.isIdentity(),
                    "Changed mesh "+name)
            signature[name] = dict(vertices=len(verts), triangles=len(faces), dimensions_mm=np.ptp(xyz,axis=0).tolist(),
                                   max_error_mm=error, sha256=hashlib.sha256(xyz.tobytes()).hexdigest())
    wire = doc.Property_1824_Boundary.Shape
    expected = read(OUT/"boundaries.json")["draped_xyz_mm"]
    require(wire.isValid() and wire.isClosed() and len(wire.Edges) == len(expected)-1, "Invalid property wire")
    for v, point in zip(wire.OrderedVertexes, expected):
        close(v.Point, point, "Property boundary")
    signature["boundary_edges"] = len(wire.Edges)
    return signature


def tree_signature(doc):
    result = {}
    for o in doc.Objects:
        require("Invalid" not in o.State, "Invalid object " + o.Name)
        children = [c.Name for c in o.Group] if hasattr(o,"Group") else []
        view = o.ViewObject
        style = ()
        if o.TypeId == "Part::Feature":
            style = (view.DisplayMode, tuple(round(v*255) for v in view.LineColor),
                     tuple(round(v*255) for v in view.ShapeColor), view.LineWidth, view.PointSize)
        result[o.Name] = (o.Label, o.TypeId, o.Visibility, children, style)
    return result


def segment(edge, start, end, length, label):
    close(edge.valueAt(edge.FirstParameter), start, label+" start")
    close(edge.valueAt(edge.LastParameter), end, label+" end")
    close(edge.Length, length, label+" length")


def transform(obj, base, yaw):
    close(obj.Placement.Base, base, obj.Name)
    angle = math.radians(yaw)
    rot = obj.Placement.Rotation
    close(rot.multVec(V(1,0,0)), [math.cos(angle),math.sin(angle),0], obj.Name+" yaw")
    close(rot.multVec(V(0,0,1)), [0,0,1], obj.Name+" vertical")


def towers(doc, data, tables, parts):
    instances = {g.TowerId:g for g in doc.Towers.Group}
    graphs = {g.TowerId:g for g in doc.Structural_Reference.Group}
    refs = {g.TowerId:g for g in doc.Attachment_Points.Group}
    require(instances.keys() == refs.keys() == data["representations"].keys() and graphs.keys() == tables.keys(),
            "Missing tower, graph or reference group")
    result = {}
    for t in data["configuration"]["towers"]:
        uid, yaw = t["id"], t["rotation_deg"]
        if uid not in instances:
            continue
        base = data["positions_mm"][uid]
        group = instances[uid]
        require(group.TowerType == t["tower_type"] and group.Visibility and not refs[uid].Visibility,
                "Invalid tower or marker visibility " + uid)
        close(group.BaseMm, base, uid)
        close(group.YawDeg, yaw, uid)
        for obj in group.Group + refs[uid].Group:
            transform(obj, base, yaw)
        markers = {o.AttachmentId:o for o in refs[uid].Group if hasattr(o,"AttachmentId")}
        expected = {k:v for k,v in data["attachments_mm"][uid].items() if v}
        require(markers.keys() == expected.keys(), "Attachment count mismatch")
        for key, xyz in expected.items():
            close(markers[key].Shape.Vertexes[0].Point, xyz, uid+" "+key)
            spec = data["attachment_definitions"][uid][key]
            close(markers[key].LocalMm, spec["xyz_mm"], key+" local marker")
            require(markers[key].Evidence == spec["status"] and
                    markers[key].AttachmentLayout == (t.get("attachment_layout") or "default") and
                    markers[key].PointSource == spec.get("source",""),
                    "Changed attachment evidence")
        result[uid] = dict(base_mm=base, yaw_deg=yaw, type=t["tower_type"], markers=len(markers),
                           representation=group.Representation)
        if group.Representation == "marker":
            close(group.Group[0].Shape.Vertexes[0].Point, base, uid)
            continue
        require({o.Component for o in group.Group} == parts.keys(), uid+" missing physical parts")
        solids = 0
        members = {e["member_id"]:(e["cross_section_id"],e["material_id"]) for e in tables[uid]["elements"]
                   if e["element_type"] == "beam"}
        for obj in group.Group:
            shape = obj.Shape
            local, names, section, material = parts[obj.Component]
            require(shape.isValid() and obj.SourceMembers == names and len(shape.Solids) == len(names)
                    and obj.SectionId == section and obj.MaterialId == material, obj.Name+" invalid member data")
            solids += len(names)
            if obj.Component == "Bottom_Plate":
                spec = data["configuration"]["bottom_plate"]
                close(obj.TotalMassKg, spec["mass_kg"], uid+" bottom mass")
                close(shape.BoundBox.ZLength, spec["height_mm"], uid+" bottom height")
                close(shape.BoundBox.ZMin, base[2]-spec["plate_mm"], uid+" underside")
                centres = [[float(n[k+"_mm"]) for k in "xy"] for n in tables[uid]["nodes"]
                           if "_Base_Chord_" in n["legacy_references"]]
                require(len(centres)==4 and len(shape.Solids)==5, "Expected four cones")
                for cone, xy in zip(shape.Solids[1:], centres):
                    for actual, expected_xy in zip(list(cone.CenterOfMass)[:2], xy):
                        close(actual, expected_xy, uid+" connector alignment")
                result[uid]["bottom_plate"] = spec
            if obj.Component == "Top_Plate":
                def bores(plate, inverse):
                    return sorted(tuple(round(n,5) for n in [*inverse.multVec(f.Surface.Center), f.Surface.Radius])
                                  for f in plate.Faces if isinstance(f.Surface, Part.Cylinder))
                holes = bores(local, App.Placement())
                require(bores(shape, obj.Placement.inverse()) == holes, uid+" changed plate bores")
                result[uid]["plate_bores_local_xyz_radius_mm"] = holes
                result[uid]["marker_distance_to_plate_mm"] = {
                    k:shape.distToShape(m.Shape)[0] for k,m in markers.items() if m.MechanicalAssociation == "Unresolved"}
            if section:
                require(len(obj.MemberIds) == len(names), "Member count mismatch")
                for member in obj.MemberIds:
                    require(members.pop(member, None) == (section, material), "Invalid beam association "+member)
            for original, placed in zip(local.Solids, shape.Solids):
                close(placed.CenterOfMass, obj.Placement.multVec(original.CenterOfMass), obj.Name+" centre")
                close(placed.Vertexes[0].Point, obj.Placement.multVec(original.Vertexes[0].Point), obj.Name+" vertex")
                close(placed.Volume / original.Volume, 1., obj.Name+" volume ratio")
        require(not members, uid+" missing physical members")
        lines, nodes = graphs[uid].Group
        for obj in (lines, nodes):
            transform(obj, base, yaw)
            require(not obj.Visibility, "Structural reference visible")
        table = tables[uid]
        xyz = {n["node_id"]:[float(n[k+"_mm"]) for k in "xyz"] for n in table["nodes"]}
        require(nodes.NodeIds == list(xyz) and len(nodes.Shape.Vertexes) == len(xyz), uid+" node identities")
        for v, point in zip(nodes.Shape.Vertexes, xyz.values()):
            close(v.Point, point, uid+" node")
        elements = table["elements"]
        require(lines.ElementIds == [e["element_id"] for e in elements] and len(lines.Shape.Edges)==len(elements),
                uid+" element identities")
        for edge, e in zip(lines.Shape.Edges, elements):
            segment(edge, xyz[e["start_node"]], xyz[e["end_node"]], float(e["geometric_length_mm"]), e["element_id"])
        result[uid].update(solids=solids, nodes=len(xyz), elements=len(elements))
    return result


def connections(doc, data):
    for kind, group, expected in (("guy_lines", doc.Guy_Lines, data["guy_display"]),
                                  ("highlines", doc.Highlines, data["components"])):
        objects = {o.ConnectionId:o for o in group.Group}
        require(objects.keys() == expected.keys(), "Missing or unexpected "+kind)
        for record in data["configuration"][kind]:
            key = record["id"]
            if key not in objects:
                continue
            obj, line = objects[key], data["lines"][key]
            require(obj.Visibility and json.loads(obj.SourceRecord) == record and
                    obj.ConfigurationStatus == record.get("status","planning"), "Changed record "+key)
            start, end = line["start_mm"], line["end_mm"]
            length = line["straight_mm"]
            close(obj.StartMm, start, key)
            close(obj.EndMm, end, key)
            close(obj.StraightMm, length, key)
            close(obj.HorizontalMm, line["horizontal_mm"], key)
            close(obj.DeltaZMm, line["dz_mm"], key)
            if kind == "guy_lines":
                require((obj.TowerId, obj.AttachmentId, obj.AnchorId) ==
                        (record["tower_id"],record["attachment_id"],record["anchor_id"]), "Wrong guy "+key)
                close(obj.InclinationDeg, line["inclination_deg"], key)
                close(start, data["attachments_mm"][obj.TowerId][obj.AttachmentId], key+" attachment")
                close(end, data["positions_mm"][obj.AnchorId], key+" ground")
                segment(obj.Shape.Edges[0], start, end, length, key)
                require(len(obj.Shape.Solids)==int(data["guy_solids"] and "loop" not in record), "Wrong guy display")
            else:
                require(json.loads(obj.StartReference) == record["start"] and
                        json.loads(obj.EndReference) == record["end"], "Wrong span "+key)
                names = ["Start bungee", "Webbing", "End bungee"]
                comp = expected[key]
                sizes = [comp[k] for k in ("start_bungee_mm","webbing_mm","end_bungee_mm")]
                wanted = [(n,s) for n,s in zip(names,sizes) if s is not None]
                require(len(obj.Group)==len(wanted), "Missing span component")
                distance = 0.
                axis = (V(*end)-V(*start))/length
                for piece, (name,size) in zip(obj.Group,wanted):
                    require(piece.Component == name and size > 0, key+" component mismatch")
                    edge = piece.Shape.Edges[0]
                    segment(edge, V(*start)+axis*distance, V(*start)+axis*(distance+size), size, key+" "+name)
                    distance += edge.Length
                close(distance, length, key+" continuous span")


def validate(doc, data, tables, parts, tree, site):
    require(len(App.listDocuments()) == 1 and not any(o.TypeId == "App::Link" for o in doc.Objects),
            "External CAD dependency")
    after = tree_signature(doc)
    require(tree == after, "Tree, label or display changed " + str([k for k in tree if tree[k]!=after.get(k)][:5]))
    require(site_signature(doc) == site, "Property changed during save")
    require(doc.Installation_Metadata.ConfigurationSha256 == data["configuration_sha256"] and
            doc.Installation_Metadata.InstallationId == data["configuration"]["id"], "Lost installation metadata")
    summary = towers(doc, data, tables, parts)
    anchors = {o.AnchorId:o for o in doc.Ground_Anchors.Group}
    expected = {a["id"]:data["positions_mm"][a["id"]] for a in data["configuration"]["ground_anchors"]}
    require(anchors.keys() == {k for k,v in expected.items() if v and None not in v}, "Anchor inventory")
    for key, obj in anchors.items():
        close(obj.ReferenceMm, expected[key], key)
        close(obj.Shape.Vertexes[0].Point, expected[key], key+" reference")
        close(obj.Shape.Solids[0].CenterOfMass, expected[key], key+" marker")
    connections(doc, data)
    loops = [g for g in data["configuration"]["guy_lines"] if "loop" in g]
    if loops:
        require(len(doc.Bowlines.Group) == len(loops), "Loop count")
        require(len(doc.Outgoing_Webbing.Group) == len(loops), "Outgoing ribbon count")
        for obj, line, strip in zip(doc.Bowlines.Group, loops, doc.Outgoing_Webbing.Group):
            uid, key = line["tower_id"], line["attachment_id"]
            spec = data["attachment_definitions"][uid][key]
            node = data["structural_associations"][uid][key]["mechanical_association"]
            shape = obj.Shape
            require(obj.NodeId == node and obj.WebbingId == spec["webbing_id"] and
                    shape.isValid() and len(shape.Solids) == 1, "Loop identity")
            close(shape.CenterOfMass, data["attachments_mm"][uid][key], key)
            r, w = spec["chord_radius_mm"], spec["width_mm"]
            close(shape.Volume/(math.pi*w*((r+spec["thickness_mm"])**2-r**2)), 1., key)
            require(strip.Shape.isValid() and len(strip.Shape.Solids) == 1, "Invalid outgoing strip")
            close(strip.Shape.distToShape(shape)[0], 0., "Strip seat")
            close(strip.Shape.distToShape(Part.Vertex(V(*data["positions_mm"][line["anchor_id"]])))[0],
                  0., "Strip ground")
            tower = next(t for t in doc.Towers.Group if t.TowerId == uid)
            for part in tower.Group:
                if part.Component.startswith("X34V") and "Braces" in part.Component:
                    for solid in part.Shape.Solids:
                        if shape.BoundBox.intersect(solid.BoundBox):
                            require(shape.common(solid).Volume < 1e-4, "Loop interference "+key)
    if "excavation" in data["configuration"]:
        spec = data["configuration"]["excavation"]
        plate = data["configuration"]["bottom_plate"]
        require(len(doc.Excavations.Group) == len(tables), "Opening count")
        require(not doc.Foundation_Sections.Visibility and
                all(o.Shape.isValid() for o in doc.Foundation_Sections.Group), "Pit sections")
        for pit in doc.Excavations.Group:
            uid = pit.TowerId
            local = pit.Shape.copy()
            local.Placement = App.Placement()
            depth = data["terrain_z_mm"][uid]-data["positions_mm"][uid][2]+plate["plate_mm"]
            close(local.BoundBox.ZLength, depth, "Excavation depth")
            for v in local.Vertexes:
                z = v.Point.z + plate["plate_mm"]
                b = plate["width_mm"]/2 + spec["bottom_gap_mm"] + z/math.tan(math.radians(spec["angle_deg"]))
                close([abs(v.Point.x), abs(v.Point.y)], [b,b], "Wall position")
    return dict(site=site, towers=summary, tolerance_mm=TOL,
                bowlines_checked=len(loops), openings_checked=len(tables) if "excavation" in data["configuration"] else 0,
                passed_checks=["self-contained reopen", "tree and styles", "site meshes, boundary and embedded scenes",
                               "placement, solid dimensions and member references", "structural nodes and edges",
                               "attachment and anchor markers", "directed edges and schematic continuity"],
                counts=dict(towers=len(tables), planning_markers=len(summary)-len(tables), anchors=len(anchors),
                            highlines=len(doc.Highlines.Group), guy_lines=len(doc.Guy_Lines.Group),
                            attachments=sum(t["markers"] for t in summary.values()),
                            nodes=sum(len(t["nodes"]) for t in tables.values()),
                            elements=sum(len(t["elements"]) for t in tables.values())))
