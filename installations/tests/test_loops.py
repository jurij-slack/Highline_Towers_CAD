"""Cross-check selected ground IDs, brace envelopes and split chord graph."""
from copy import deepcopy
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from generate_installation import resolve
from installation_config import Installation
from installation_geometry import ROOT, site_to_tower


class Bowlines(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan = Installation.load(ROOT/"configurations/fem21_permarig.json")

    def test_corner_selection(self):
        # test_lineplan parses the SVG paths for the upper layout.
        plan = self.plan
        loops = [g for g in plan.data["guy_lines"] if "loop" in g]
        expected = {"A1.0":4, "A2":3, "A3":2, "A4.1":1, "B1":4, "B2":3, "B5":2, "B6":1}
        self.assertEqual({g["anchor_id"]:g["loop"]["chord"] for g in loops}, expected)
        self.assertEqual(len(plan.data["guy_lines"]), 20)
        for g in loops:
            k, a = g["tower_id"], g["anchor_id"]
            p = plan.lines[g["id"]]
            self.assertEqual(p["end_mm"], plan.lines["Guy_"+a]["end_mm"])
            local = site_to_tower(p["end_mm"], plan.positions[k], plan.objects[k]["rotation_deg"])
            specs = plan.attachment_specs[k]
            corner = specs["guy_"+a]
            self.assertIn("Lineplan.svg#path", corner["source"])
            xy = specs[g["attachment_id"]]["xyz_mm"][:2]
            for i in range(2):
                self.assertEqual(xy[i], math.copysign(120, local[i]))
                self.assertEqual(corner["xyz_mm"][i], math.copysign(175, xy[i]))

    def test_chord_split(self):
        data, (nodes, elements) = resolve(self.plan, strict=True)
        self.assertEqual((len(nodes),len(elements)), (270,506))
        for g in self.plan.data["guy_lines"]:
            if "loop" not in g:
                continue
            k, key = g["tower_id"], g["attachment_id"]
            node = data["structural_associations"][k][key]["mechanical_association"]
            links = [e for e in elements if node in (e["start_node"],e["end_node"])]
            self.assertEqual(len(links), 2)
            self.assertEqual(len({e["member_id"] for e in links}), 1)
            self.assertTrue(all(e["cross_section_id"] == "X34V_chord" for e in links))
            self.assertAlmostEqual(sum(e["geometric_length_mm"] for e in links), 480)
            h = 7118 if g["loop"]["chord"] in (2,4) else 7110+2*28.1+8*math.sqrt(5)
            self.assertAlmostEqual(data["lines"][g["id"]]["start_mm"][2]-self.plan.ground[k], h-300)

    def test_independent_edits(self):
        plan = self.plan
        g = deepcopy(plan.objects["Mid_A2"])
        g["loop"]["clearance_mm"] = 5
        changed = plan.edit("guy_lines", g, g["id"])
        self.assertEqual([k for k in plan.lines if changed.lines[k]!=plan.lines[k]], [g["id"]])
        resolve(changed, strict=True)
        g["loop"]["chord"] = 1
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            resolve(plan.edit("guy_lines", g, g["id"]), strict=True)
