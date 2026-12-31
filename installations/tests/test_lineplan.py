"""Cross-check this installation against the revised Inkscape drawing and Phase 3 backup."""
from copy import deepcopy
import math
from pathlib import Path
import re
import sys
import unittest
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from generate_installation import resolve
from installation_config import Installation
from installation_geometry import ROOT

DRAWING = ROOT.parent/"models/digital_twin/drawings/Lineplan.svg"
BACKUP = ROOT/"backups/existing_permarig.phase-3.json"
# Path identities follow the far-end labels. Only path5 runs from plate to plate.
PATHS = {"A1.0":"3", "A1.1":"3-6", "A2":"6", "A3":"7", "A4.0":"4-5", "A4.1":"4",
         "B1":"8", "B2":"10", "B3":"11", "B4":"12", "B5":"13", "B6":"9"}


def svg_endpoints(node):
    # This drawing has single absolute/relative cubic segments and translations only.
    move, start, curve, _, _, end = node.get("d").split()
    assert move in ("M","m") and curve in ("C","c")
    x,y = map(float, start.split(","))
    u,v = map(float, end.split(","))
    if curve == "c":
        u,v = u+x,v+y
    translation = re.fullmatch(r"translate\(([^,]+),([^)]+)\)",node.get("transform","translate(0,0)"))
    dx,dy = map(float,translation.groups())
    return (x+dx,y+dy),(u+dx,v+dy)


class Lineplan(unittest.TestCase):
    def setUp(self):
        self.plan = Installation.load()
        self.before = Installation.load(BACKUP)

    def test_only_layout_and_guys_changed(self):
        restored = deepcopy(self.plan.data)
        for t in restored["towers"]:
            self.assertEqual(t.pop("attachment_layout"), "lineplan_"+t["id"])
        for g in restored["guy_lines"]:
            self.assertEqual(g["attachment_id"],"guy_"+g["anchor_id"])
            g["attachment_id"] = "highline_pos_x"
        self.assertEqual(restored,self.before.data)
        self.assertEqual(self.plan.positions,self.before.positions)
        self.assertEqual(self.plan.ground,self.before.ground)
        self.assertEqual(self.plan.lines["AB"],self.before.lines["AB"])
        self.assertEqual(resolve(self.plan)[1],resolve(self.before)[1])

    def test_svg_paths(self):
        layer = ET.parse(DRAWING).find("{*}g")
        self.assertIsNone(layer.get("transform"))
        paths = {p.get("id"):svg_endpoints(p) for p in layer.findall("{*}path")}
        labels = {s.text for s in layer.findall(".//{*}tspan")}
        self.assertTrue(PATHS.keys() <= labels)
        for i, (tower, name) in enumerate([("A","rect3"),("B","rect3-5")]):
            rect = layer.find(f"{{*}}rect[@id='{name}']")
            self.assertIsNone(rect.get("transform"))
            x,y,w,h = [float(rect.get(k)) for k in ("x","y","width","height")]
            def local(p):
                return (350*((p[0]-x)/w-.5),350*(.5-(p[1]-y)/h))
            specs = self.plan.attachment_specs[tower]
            self.assertEqual(len(specs),7)
            self.assertEqual(len(set(self.plan.attachments[tower].values())),7)
            high = next(p for p in specs.values() if p["role"]=="highline")
            self.assertEqual(high["xyz_mm"],[175 if tower=="A" else -175,0,12020])
            self.assertLess(math.dist(local(paths["path5"][i]),high["xyz_mm"][:2]),6)
            for anchor,suffix in PATHS.items():
                if anchor[0] != tower:
                    continue
                path = "path"+suffix
                a,b = local(paths[path][0])
                # Snap each component within 0.4 SVG units of an edge. Keep along-edge offsets.
                def snap(n):
                    return math.copysign(175,n) if abs(abs(n)-175)<14 else round(n,2)
                guy = self.plan.objects["Guy_"+anchor]
                self.assertEqual((guy["tower_id"],guy["anchor_id"],guy["attachment_id"]),
                                 (tower,anchor,"guy_"+anchor))
                point = specs[guy["attachment_id"]]
                self.assertEqual(point["role"],"guy")
                self.assertEqual(point["status"],"provisional")
                self.assertEqual(point["source"],str(DRAWING.relative_to(ROOT.parent))+"#"+path)
                self.assertEqual(point["xyz_mm"],[snap(a),snap(b),12020])
        b = self.plan.attachment_specs["B"]
        self.assertGreater(b["guy_B3"]["xyz_mm"][1],b["guy_B4"]["xyz_mm"][1])
        self.assertGreater(b["guy_B4"]["xyz_mm"][1],0)

    def test_yaw_and_both_endpoints(self):
        for yaw in (0,90,-37,70):
            data = deepcopy(self.plan.data)
            for tower in data["towers"]:
                tower["rotation_deg"] = yaw
            p = self.plan.revised(data)
            c,s = math.cos(math.radians(yaw)),math.sin(math.radians(yaw))
            for g in data["guy_lines"]:
                uid, key = g["tower_id"],g["attachment_id"]
                x,y,z = p.attachment_specs[uid][key]["xyz_mm"]
                bx,by,bz = p.positions[uid]
                line = p.lines[g["id"]]
                self.assertLess(math.dist(line["start_mm"],(bx+c*x-s*y,by+s*x+c*y,bz+z)),1e-8)
                self.assertEqual(line["end_mm"],self.before.lines[g["id"]]["end_mm"])
                self.assertAlmostEqual(line["straight_mm"],math.dist(line["start_mm"],line["end_mm"]))

    def test_no_assumed_mechanical_links(self):
        data,_ = resolve(self.plan, strict=True)
        for anchor in PATHS:
            key = "guy_"+anchor
            entry = data["structural_associations"][anchor[0]][key]
            self.assertIsNone(entry["mechanical_association"])
            self.assertFalse(entry["coincident_node_ids"])
            self.assertTrue(any(key in msg and "no node" in msg for _,_,msg in data["issues"]))
        self.assertFalse(any("highline-only" in msg for _,_,msg in data["issues"]))
        self.assertEqual(sum("highline-only" in msg for _,_,msg in self.before.issues),12)

    def test_independent_layout_edits_and_references(self):
        types = deepcopy(self.plan.types)
        layouts = types["legacy_12m"]["attachment_layouts"]
        layouts["lineplan_B"]["attachments"]["guy_B4"]["xyz_mm"][1] = -12
        changed = Installation(self.plan.data,types)
        self.assertEqual([k for k in changed.lines if changed.lines[k]!=self.plan.lines[k]],["Guy_B4"])
        t = self.plan.objects["A"]
        for layout in ("lineplan_B","missing"):
            with self.assertRaises(ValueError):
                self.plan.edit("towers",dict(t,attachment_layout=layout),"A")
        unresolved = self.plan.edit("guy_lines",dict(self.plan.objects["Guy_A2"],
                                    attachment_id="guy_neg_x_pos_y"), "Guy_A2")
        self.assertIsNone(unresolved.lines["Guy_A2"]["start_mm"])
        with self.assertRaisesRegex(ValueError,"Strict mode"):
            resolve(unresolved, strict=True)
