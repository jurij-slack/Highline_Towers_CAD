"""System Python checks on resolved plans, plus opt-in native round trips in temporary directories."""
from copy import deepcopy
import hashlib
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from generate_installation import components, outputs, resolve
from installation_config import Installation, new_point, read
from installation_geometry import ROOT, site, tower_to_site


class Preparation(unittest.TestCase):
    def setUp(self):
        self.plan = Installation.load()

    def test_graph_and_registration(self):
        p = self.plan
        data, (nodes, elements) = resolve(p, strict=True)
        self.assertEqual(len(data["guy_display"]), 12)
        self.assertEqual(len(data["components"]), 1)
        self.assertEqual(data["guy_display"]["Guy_B3"]["diameter_mm"], 6)
        self.assertEqual(data["guy_display"]["Guy_A1.0"]["source"], "display only")
        self.assertTrue(all(g["attachment_id"] == "guy_"+g["anchor_id"] for g in p.data["guy_lines"]))
        self.assertEqual(len({n["node_id"] for n in nodes}), 262)
        self.assertEqual(len({e["element_id"] for e in elements}), 498)
        xyz = {n["node_id"]:tuple(n[k+"_mm"] for k in "xyz") for n in nodes}
        self.assertEqual(xyz["B/N00132"], p.positions["B"])  # no second legacy +50 m
        for e in elements:
            self.assertAlmostEqual(math.dist(xyz[e["start_node"]], xyz[e["end_node"]]),
                                   float(e["geometric_length_mm"]), places=5)
            self.assertTrue(e["material_id"])
            if e["element_type"] == "beam":
                self.assertTrue(e["cross_section_id"])
        terrain = site.Terrain()
        for x,y,z in p.positions.values():
            self.assertAlmostEqual(terrain.local([x,y]), z)
        for t in p.data["towers"]:
            uid = t["id"]
            key, x = ("highline_pos_x",175) if uid == "A" else ("highline_neg_x",-175)
            self.assertEqual(p.attachments[uid][key],
                             tower_to_site([x,0,12020],p.positions[uid],t["rotation_deg"]))

    def test_incomplete(self):
        p = self.plan.edit("towers", dict(new_point("A","legacy_12m"),attachment_layout="lineplan_A"), "A")
        p = p.edit("ground_anchors", dict(p.objects["B2"], elevation_mode="manual",manual_z_mm=None), "B2")
        p = p.edit("guy_lines", dict(p.objects["Guy_B1"],attachment_id="unknown"), "Guy_B1")
        p = p.edit("towers", new_point("future","planning")).moved("future",66000,90000)
        data, _ = resolve(p)
        self.assertEqual(data["representations"], {"B":"legacy_12m","future":"marker"})
        self.assertFalse(data["components"])
        self.assertEqual(set(data["guy_display"]), {"Guy_B3","Guy_B4","Guy_B5","Guy_B6"})
        with self.assertRaisesRegex(ValueError, "Strict mode"):
            resolve(p, strict=True)

    def test_synthetic_future(self):
        # Fictional planning type used only by this test, never saved to the catalogue.
        types = deepcopy(self.plan.types)
        types["fixture"] = dict(name="Synthetic", geometry_status="planning", height_mm=2000,
                                footprint_mm=[200,400], attachments={
                                    "ac":dict(status="planning",xyz_mm=[0,50,2000])})
        types["legacy_12m"]["attachment_layouts"]["lineplan_A"]["attachments"]["ac_start"] = dict(
            status="planning", role="highline", xyz_mm=[-125, 0, 12020])
        p = Installation(self.plan.data, types)
        p = p.edit("towers", dict(new_point("C","fixture"),rotation_deg=-22)).moved("C",63000,100000)
        p = p.edit("highlines", dict(id="AC",start=dict(tower_id="A",attachment_id="ac_start"),
                                     end=dict(tower_id="C",attachment_id="ac")))
        p = p.edit("guy_lines", dict(id="extra",tower_id="C",attachment_id="ac",anchor_id="B1"))
        d,_ = resolve(p)
        self.assertEqual(len(d["components"]),2)
        self.assertNotEqual(p.lines["AC"]["start_mm"],p.lines["AB"]["start_mm"])
        self.assertEqual(p.lines["extra"]["end_mm"],p.lines["Guy_B1"]["end_mm"])
        self.assertEqual(d["representations"]["C"], "marker")

    def test_invalid_types_and_offsets(self):
        for key, value in (("cad_reference","unavailable"), ("height_mm",10000)):
            types = deepcopy(self.plan.types)
            types["legacy_12m"][key] = value
            with self.assertRaises(ValueError):
                resolve(Installation(self.plan.data, types))
        types = deepcopy(self.plan.types)
        types["legacy_12m"]["attachments"]["highline_pos_x"]["xyz_mm"][0] += 1
        with self.assertRaisesRegex(ValueError,"differs"):
            resolve(Installation(self.plan.data, types))

    def test_component_limits(self):
        line = {"id":"test"}
        for size, ends in [(5000,[2500,2500]),(7000,[0,2000]),(9000,[4001,2000])]:
            with self.assertRaises(ValueError):
                components(line,size,ends)
        self.assertEqual(components(line,10000,[1800,3900])["webbing_mm"],4300)
        line["planning_metadata"] = {"schematic_bungees_mm":[None,2000]}
        self.assertEqual(components(line,10000,[2500,2500])["webbing_mm"],8000)

    def test_regeneration_is_local(self):
        p = self.plan
        original, tables = resolve(p)
        self.assertEqual(resolve(p), (original,tables))
        for changed in (p.moved("A",61000,57000),
                        p.edit("towers",dict(p.objects["A"],rotation_deg=90),"A"),
                        p.moved("A1.0",49000,49000)):
            data, (nodes, edges) = resolve(changed)
            self.assertEqual(data["lines"]["Guy_B1"], original["lines"]["Guy_B1"])
            self.assertEqual(edges, tables[1])
            self.assertEqual([n for n in nodes if n["tower_id"]=="B"],
                             [n for n in tables[0] if n["tower_id"]=="B"])
            if changed.positions["A1.0"] != p.positions["A1.0"]:
                self.assertEqual(nodes, tables[0])
                self.assertEqual([key for key,v in changed.lines.items() if v != p.lines[key]], ["Guy_A1.0"])
            else:
                self.assertNotEqual(nodes, tables[0])
                self.assertNotEqual(changed.lines["AB"], p.lines["AB"])

    def test_protected_paths(self):
        for path in (site.CAD, ROOT.parent/"models/models/Highline_Permarig.FCStd", ROOT/"bad.json"):
            with self.assertRaises(ValueError):
                outputs("a", path)
        self.assertEqual(outputs("../escape", None)[0].parent, ROOT/"cad")
        self.assertNotEqual(outputs("a.b",None),outputs("a_b",None))


@unittest.skipUnless(os.environ.get("TEST_FREECAD")=="1", "set TEST_FREECAD=1 for native integration")
class NativeRegeneration(unittest.TestCase):
    def test_round_trips(self):
        def document_id(path):
            with zipfile.ZipFile(path) as archive:
                root = ET.fromstring(archive.read("Document.xml"))
                return root.find("Properties/Property[@name='Uid']/Uuid").get("value")

        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            path, target = directory/"plan.json", directory/"roundtrip.FCStd"
            p = Installation.load().duplicate("fixture","Synthetic")
            def build(plan, output, *options, fail=False):
                plan.save(path)
                result = subprocess.run(["bash", ROOT/"scripts/generate_installation.sh", path,
                                         "--output", output, *options], capture_output=True, text=True)
                self.assertEqual(result.returncode == 0, not fail, result.stdout+result.stderr)
                if not fail:
                    return read(output.with_suffix(".exports")/"validation_results.json")
            first = build(p,target,"--strict")
            self.assertTrue(first["reopened"])
            self.assertEqual(first["counts"]["attachments"],14)
            for tower in first["towers"].values():
                self.assertEqual(tower["solids"],133)
                self.assertEqual(tower["plate_bores_local_xyz_radius_mm"],
                                 [[x,y,12000,6] for x in (-149,149) for y in (-149,149)])
                self.assertEqual(len(tower["marker_distance_to_plate_mm"]),7)
                self.assertLess(max(tower["marker_distance_to_plate_mm"].values()),1e-5)
            again = build(p,target,"--strict")
            for key in ("towers","positions_mm","lines","counts","site","objects"):
                self.assertEqual(first[key],again[key])
            changed = p.moved("A",61000,57000).moved("A1.0",49000,49000)
            changed = changed.edit("towers",dict(changed.objects["A"],rotation_deg=90,
                                   elevation_mode="manual",manual_z_mm=-111.),"A")
            second = build(changed,target,"--strict","--guy-solids","--bungees-mm","1800","3500")
            self.assertEqual(first["towers"]["B"], second["towers"]["B"])
            self.assertEqual(first["lines"]["Guy_B3"],second["lines"]["Guy_B3"])
            self.assertEqual(second["towers"]["A"]["base_mm"][2],-111.)
            other = p.duplicate("fixture2","Synthetic 2")
            other = other.edit("towers",new_point("C","legacy_12m")).moved("C",63000,100000)
            other = other.edit("highlines",dict(id="AC", start=p.objects["AB"]["start"],
                               end=dict(tower_id="C",attachment_id="highline_neg_x")))
            other = other.edit("guy_lines",dict(id="Guy_A1_0",tower_id="C",
                               attachment_id="highline_neg_x",anchor_id="A1.0"))
            other = other.edit("towers",new_point("ref","planning")).moved("ref",65000,95000)
            other = other.edit("ground_anchors",new_point("missing"))
            digest = hashlib.sha256(target.read_bytes()).digest()
            build(other,target,fail=True)
            build(p.edit("towers",new_point("D","planning")),target,"--strict",fail=True)
            build(p,target,"--bungees-mm","9000","9000",fail=True)
            variant = build(other,directory/"variant.FCStd")
            self.assertEqual(variant["counts"]["planning_markers"],1)
            self.assertEqual(variant["counts"]["towers"],3)
            self.assertEqual(variant["counts"]["highlines"],2)
            self.assertEqual(variant["counts"]["guy_lines"],13)
            self.assertEqual(variant["towers"]["C"]["yaw_deg"],0)
            self.assertEqual(digest, hashlib.sha256(target.read_bytes()).digest())
            self.assertEqual(len({document_id(p) for p in (target, site.CAD, directory/"variant.FCStd")}), 3)
