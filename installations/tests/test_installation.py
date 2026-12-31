"""Regression cases for registration, graph edits and metric geometry."""
from copy import deepcopy
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from installation_config import (CATALOGUE, EXISTING, Installation, catalogue,
                                 new_config, new_point, read)
from installation_geometry import ROOT, segment, site, site_to_tower, tower_to_site


class Registration(unittest.TestCase):
    def setUp(self):
        self.plan = Installation.load()

    def test_existing(self):
        p = self.plan
        self.assertEqual(list(p.attachments), ["A", "B"])
        self.assertEqual(len(p.data["highlines"]), 1)
        expected = ["A1.0", "A1.1", "A2", "A3", "A4.0", "A4.1", "B1", "B2", "B3", "B4", "B5", "B6"]
        self.assertCountEqual([a["id"] for a in p.data["ground_anchors"]], expected)
        self.assertCountEqual([(g["id"], g["tower_id"], g["anchor_id"]) for g in p.data["guy_lines"]],
                              [("Guy_" + uid, uid[0], uid) for uid in expected])
        self.assertTrue(all(b and None not in b for b in p.positions.values()))
        self.assertTrue(all(g["straight_mm"] > 0 for g in p.lines.values()))
        legacy = ROOT.parent/"models/config"
        config = read(legacy/"geometry.json")
        types = p.types["legacy_12m"]
        self.assertEqual(types["height_mm"], sum(s["length_mm"] for s in config["sections"])
                         + config["plate"]["size_mm"][2])
        self.assertEqual(types["footprint_mm"], [read(legacy/"truss_types.json")["H34V"]["nominal_external_mm"]]*2)
        for key, tower in (("start", "A"), ("end", "B")):
            ref = p.objects["AB"][key]
            self.assertEqual(ref["tower_id"], tower)
            self.assertEqual(types["attachments"][ref["attachment_id"]]["xyz_mm"],
                             config["highline_attachment_local_mm"][ref["tower_id"]])
        offsets = {a["id"]: a["attachment_local_mm"] for a in read(legacy/"ground_anchors.json")}
        for line in p.data["guy_lines"]:
            point = p.attachment_specs[line["tower_id"]][line["attachment_id"]]
            self.assertEqual(p.lines[line["id"]]["start_mm"],
                             tower_to_site(point["xyz_mm"], p.positions[line["tower_id"]],
                                           p.objects[line["tower_id"]]["rotation_deg"]))
        self.assertCountEqual(set(map(tuple, offsets.values())),
                              [tuple(v["xyz_mm"]) for v in types["attachments"].values()
                               if v["status"] == "provisional"])

    def test_revised_export(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"revised.json"
            self.plan.save(path)
            self.assertEqual(Installation.load(path).data, self.plan.data)
            export = json.loads(subprocess.check_output(
                [sys.executable, "-B", ROOT/"scripts/validate_installation.py", "--json", path]))
        self.assertEqual(export["configuration"], self.plan.data)
        self.assertCountEqual(export["positions_mm"], self.plan.positions)
        self.assertCountEqual(export["lines"], self.plan.lines)
        self.assertFalse(any("Unresolved attachment" in msg for _, _, msg in export["issues"]))

    def test_future(self):
        types = catalogue()
        types["fixture"] = dict(name="Synthetic test only", geometry_status="planning",
                                height_mm=2000, footprint_mm=[400, 200], attachments={
                                    "one": dict(status="planning", xyz_mm=[100, 0, 1000]),
                                    "two": dict(status="planning", xyz_mm=[0, 100, 2000])})
        p = Installation(new_config("test", "Synthetic"), types)
        for k, yaw, typ, x, y in [("A", 90, "fixture", 60000, 50000),
                                 ("B", 180, "legacy_12m", 63000, 54100),
                                 ("C", -45, "legacy_12m", 65000, 55000)]:
            p = p.edit("towers", dict(new_point(k, typ), rotation_deg=yaw,
                                      elevation_mode="manual", manual_z_mm=0)).moved(k, x, y)
        for key, name in (("B", "one"), ("C", "two")):
            p = p.edit("highlines", dict(id="A"+key, start=dict(tower_id="A", attachment_id=name),
                                         end=dict(tower_id=key, attachment_id="highline_pos_x")))
        self.assertEqual(len(p.lines), 2)
        np.testing.assert_allclose(p.lines["AB"]["start_mm"], [60000, 50100, 1000])
        np.testing.assert_allclose(p.lines["AC"]["start_mm"], [59900, 50000, 2000])
        np.testing.assert_allclose(p.lines["AC"]["end_mm"], [65000+175/2**.5, 55000-175/2**.5, 12020])
        g = p.lines["AB"]
        self.assertAlmostEqual(g["bases"]["horizontal_mm"], math.hypot(3000,4100))
        self.assertAlmostEqual(g["bases"]["straight_mm"], math.hypot(3000,4100))
        self.assertAlmostEqual(g["horizontal_mm"], math.hypot(2825,4000))
        self.assertAlmostEqual(g["straight_mm"], math.hypot(2825,4000,11020))
        self.assertAlmostEqual(g["dz_mm"], 11020)
        self.assertIsNone(g["installed_webbing_mm"])

    def test_coordinates(self):
        base = [1234, 5678, -90]
        for angle, delta in [(0,(10,0)), (90,(0,10)), (180,(-10,0)), (270,(0,-10)),
                             (30, (5*3**.5, 5))]:
            point = tower_to_site([10,0,50], base, angle)
            np.testing.assert_allclose(point, [1234+delta[0],5678+delta[1],-40])
            np.testing.assert_allclose(site_to_tower(point,base,angle), [10,0,50], atol=1e-10)
        geo = [77761.123, 235901.876, 576.84]
        np.testing.assert_allclose(site.to_local(geo), [61123,51876,-160])
        np.testing.assert_allclose(site.to_geographic(site.to_local(geo)), geo, rtol=0, atol=1e-9)

    def test_photo(self):
        rgb, edges = self.plan.property.photo()
        self.assertEqual(rgb.shape, (730,490,3))
        self.assertEqual(edges, (17,115,-1,145))
        self.assertTrue(self.plan.property.contains(self.plan.property.ring[0]))

    def test_terrain(self):
        p = self.plan
        p = p.edit("towers", dict(p.objects["A"], elevation_offset_mm=115), "A")
        # Independent weighted sample from one triangle in the generated DGM.
        with np.load(site.OUT/"terrain.npz") as mesh:
            xyz = np.array([.15,.55,.3]) @ mesh["vertices_mm"][mesh["faces"][51000]]
        p = p.moved("A", *xyz[:2])
        self.assertAlmostEqual(p.positions["A"][2], xyz[2]+115, places=6)
        other = p.moved("A", 60000, 50000)
        self.assertNotEqual(p.ground["A"], other.ground["A"])
        self.assertAlmostEqual(other.positions["A"][2], other.ground["A"]+115)
        manual = dict(other.objects["A"], elevation_mode="manual", manual_z_mm=-42.5,
                      position_source="surveyed", position_uncertainty_mm=5)
        p = other.edit("towers", manual, "A").moved("A", 62000, 55000)
        self.assertEqual(p.positions["A"][2], -42.5)
        self.assertEqual(p.objects["A"]["position_source"], "orthophoto_estimate")
        self.assertIsNone(p.objects["A"]["position_uncertainty_mm"])

    def test_outside(self):
        p = self.plan.moved("A", 0, 0).moved("B", 20000, 10000)
        self.assertIsNone(p.ground["A"])
        self.assertIsNone(p.positions["A"][2])
        self.assertIsNotNone(p.positions["B"][2])
        self.assertIn(("warning","B","Outside target parcel"), p.issues)
        self.assertIsNone(p.lines["AB"]["straight_mm"])
        self.assertIsNotNone(p.lines["AB"]["horizontal_mm"])
        manual = dict(p.objects["A"], elevation_mode="manual", manual_z_mm=22)
        p = p.edit("towers", manual, "A")
        self.assertEqual(p.positions["A"][2], 22)
        self.assertIsNone(p.ground["A"])

    def test_span_and_guy(self):
        p = Installation.load(ROOT/"backups/existing_permarig.phase-3.json")
        # Synthetic zero-yaw corner assignment independent of the saved site.
        for key in ("A","B"):
            p = p.edit("towers", dict(p.objects[key], rotation_deg=0), key)
        p = p.edit("guy_lines", dict(p.objects["Guy_A1.0"], attachment_id="guy_neg_x_pos_y"), "Guy_A1.0")
        for key, x, y, z in [("A", 60000,50000,0), ("B",64000,50000,3000), ("A1.0",62825,54149,20)]:
            p = p.edit(p.kinds[key], dict(p.objects[key], elevation_mode="manual",
                                          manual_z_mm=z), key).moved(key,x,y)
        g = p.lines["AB"]
        self.assertEqual(g["base_delta_mm"], -46000)
        self.assertEqual(g["bases"]["straight_mm"], 5000)
        self.assertEqual(g["horizontal_mm"], 3650)
        self.assertEqual(g["azimuth_deg"], 90)
        g = p.lines["Guy_A1.0"]
        self.assertEqual(g["horizontal_mm"], 5000)
        self.assertEqual(g["straight_mm"], 13000)
        self.assertAlmostEqual(g["inclination_deg"], math.degrees(math.atan2(-12,5)))
        self.assertIsNone(segment((1,1,1),(1,1,2))["azimuth_deg"])
        self.assertIsNone(segment((1,1,1),(1,1,1))["inclination_deg"])

    def test_shared_refs_and_deletion(self):
        p = self.plan
        p = p.edit("guy_lines", dict(p.objects["Guy_B1"], id="shared", anchor_id="A1.0"))
        p = p.edit("ground_anchors", dict(p.objects["A1.0"], id="north"), "A1.0")
        for key in ("shared","Guy_A1.0"):
            self.assertEqual(p.objects[key]["anchor_id"], "north")
        p = p.edit("towers", dict(p.objects["B"], id="C"), "B")
        self.assertEqual(p.objects["AB"]["end"]["tower_id"], "C")
        self.assertEqual(p.objects["shared"]["tower_id"], "C")
        for key in ("C", "north"):
            with self.assertRaisesRegex(ValueError, "referenced"):
                p.remove(key)
        p = p.remove("shared").remove("Guy_A1.0").remove("north")
        self.assertNotIn("north", p.objects)
        self.assertEqual(p.objects["Guy_A1.1"]["anchor_id"], "A1.1")
        self.assertIn("A1.0", self.plan.objects)

    def test_type_change_and_unresolved(self):
        p = self.plan
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            p.edit("towers", dict(p.objects["A"],tower_type="planning",attachment_layout=None), "A")
        p = p.edit("towers", new_point("C", "planning")).moved("C",62000,56000)
        p = p.edit("highlines", dict(id="AC", start=p.objects["AB"]["start"],
                                     end=dict(tower_id="C",attachment_id="future")))
        self.assertTrue(any(k=="AC" and "future" in msg for _,k,msg in p.issues))
        self.assertIsNone(p.lines["AC"]["straight_mm"])
        p = p.edit("highlines", dict(p.objects["AC"],end=dict(tower_id="C",attachment_id=None)), "AC")
        p = p.edit("towers", dict(p.objects["C"],tower_type="legacy_12m"), "C")
        self.assertIn("highline_pos_x", p.attachments["C"])

    def test_invalid(self):
        p = self.plan
        for group, change in [("towers",dict(id="B")), ("towers",dict(rotation_deg=float("inf"))),
                              ("towers",dict(elevation_mode="dom")), ("towers",dict(tower_type="bad")),
                              ("towers",dict(position=dict(x_mm=1,y_mm=None))),
                              ("towers",dict(position_source="guess")),
                              ("ground_anchors",dict(manual_z_mm=float("nan"))),
                              ("ground_anchors",dict(elevation_offset_mm=True)),
                              ("guy_lines",dict(anchor_id="A")), ("guy_lines",dict(tower_id="B1")),
                              ("highlines",dict(start=None)), ("highlines",dict(installed_webbing_mm=-1))]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                data = deepcopy(p.data)
                data[group][0].update(change)
                p.revised(data)
        for change in (dict(schema_version=2),dict(site_id="x"),dict(schema_version=True),
                       dict(coordinate_system=dict(p.data["coordinate_system"],units="m"))):
            with self.assertRaises(ValueError):
                p.revised(dict(p.data, **change))
        with self.assertRaises(ValueError):
            p.moved("A", math.nan, 3)

    def test_persistence(self):
        p = self.plan
        p = p.edit("highlines", dict(p.objects["AB"], installed_webbing_mm=49000,
                                     planning_metadata={"data": ["α", 1]}), "AB")
        copy = p.duplicate("branch", "Alternative").moved("B", 67543.2, 76222.1)
        self.assertNotEqual(p.data["id"], copy.data["id"])
        self.assertEqual(p.positions["B"], Installation.load().positions["B"])
        with self.assertRaises(ValueError):
            p.duplicate(p.data["id"], "same")
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"test.json"
            copy.save(path)
            loaded = Installation.load(path)
            self.assertEqual(loaded.data, copy.data)
            self.assertEqual(loaded.lines, copy.lines)
            self.assertEqual(loaded.positions, copy.positions)
            with patch("installation_config.os.replace", side_effect=OSError), self.assertRaises(OSError):
                p.save(path)
            self.assertEqual(read(path), copy.data)
            self.assertEqual(list(Path(folder).iterdir()), [path])
            path.write_text('{"id":"a","id":"b"}')
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                Installation.load(path)
        for path in (CATALOGUE, ROOT.parent/"geodata/no-write.json", ROOT.parent/"models/no-write.json"):
            with self.assertRaises(ValueError):
                p.save(path)
        self.assertEqual(read(EXISTING), self.plan.data)
