"""Run with PYTHONPATH=geodata/scripts. Native tests use private outputs in /tmp."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np
from osgeo import ogr, gdal, osr
from pyproj import Transformer
from site_coordinates import ROOT, Terrain, read, write, to_geographic
from inspect_surroundings import CONFIG, PHASE, box, inventory, transform, digest
from prepare_surroundings import building_stats, footprint, resolve, vegetation, options
from validate_surroundings import publish


def raster(z):
    ds = gdal.GetDriverByName("MEM").Create("",20,20,1,gdal.GDT_Float32)
    ds.SetGeoTransform((0,.5,0,10,0,-.5))
    band = ds.GetRasterBand(1)
    band.WriteArray(np.full((20,20),z,dtype=float))
    band.SetNoDataValue(-9999)
    return ds


class Phase4(unittest.TestCase):
    def test_inventory(self):
        ds = ogr.Open(str(ROOT/read(CONFIG)["source"]))
        rows = []
        info = inventory(ds.GetLayer(0),box([77717,235849,77815,235995]),None,rows)
        self.assertEqual((info["count"],len(rows)),(260,11))
        self.assertEqual({r["attributes"]["LAYER"] for r in rows},{"F-HAU","F-UNB","F-NEB","F-GAR"})
        self.assertFalse(info["transformed"])
        self.assertGreater(max(x for r in rows for x,y in r["geometry"]["coordinates"][0][0]),77815)

    def test_reprojection(self):
        src = osr.SpatialReference()
        src.ImportFromEPSG(31255)
        pt = Transformer.from_crs(31254,31255,always_xy=True).transform(77760,235890)
        np.testing.assert_allclose(transform(src).TransformPoint(*pt)[:2],[77760,235890],atol=.00001,rtol=0)

    def test_rings_and_parts(self):
        p = ogr.CreateGeometryFromWkt("MULTIPOLYGON (((0 0,4 0,4 4,0 4,0 0),(1 1,1 2,2 2,2 1,1 1)),"
                                      "((6 0,7 0,7 1,6 1,6 0)))")
        self.assertEqual(footprint(p),dict(area_m2=16.,parts=2,holes=1))
        with self.assertRaises(ValueError):
            footprint(ogr.CreateGeometryFromWkt("POLYGON ((0 0,1 1,0 1,1 0,0 0))"))

    def test_robust_estimate(self):
        ds = raster(112)
        ds.GetRasterBand(1).WriteArray(np.array([[200,-9999]],float),9,9)
        a = building_stats(box([2,2,8,8]),raster(100),ds)
        self.assertEqual(a["dom"]["max"],200)
        self.assertEqual((a["height_estimate_m"],a["missing"]),(12,1))
        self.assertEqual(a["ground_range_m"],0)

    def test_nodata_and_coverage(self):
        for g in (box([20,20,30,30]),box([-1,1,6,6]),box([2,2,8,8])):
            self.assertIn("reason",building_stats(g,raster(100),raster(-9999)))
        self.assertIn("reason",building_stats(box([-1,1,6,6]),raster(100),raster(120)))

    def test_tree_estimates(self):
        t = Terrain()
        z = np.full_like(t.z,6.)
        z[0,0] = 100
        stats,h = vegetation(t,z,[t.w,t.n],4.)
        self.assertEqual(h,6.)
        self.assertTrue(stats["clipped"])
        self.assertIsNone(vegetation(t,z*np.nan,[t.w,t.n],4.)[1])

    def test_persistent_decisions_and_drape(self):
        cfg = read(CONFIG)
        rows = read(PHASE/"municipal_selection.json")
        cfg["overrides"]["geb_71"].update(base_m=578.,height_m=10.,visible=False,
                                           roof_type="gabled",ridge_deg=35,eaves_height_m=7.)
        cfg["overrides"]["symbpkt1_39"].update(height_m=9,diameter_m=6)
        cfg["overrides"]["lin_1729"].update(height_m=2.1,thickness_m=.05)
        cfg["manual"]=[dict(kind="tree",id="outside",xy_m=[0,0],height_m=6.,provenance="user_planning")]
        cfg["excluded"]=["geb_67"]
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"manual.json"
            write(path,cfg)
            saved = digest(path)
            a = {o["id"]:o for o in resolve(rows,read(path))[0]}
            self.assertEqual(saved,digest(path))
            self.assertEqual(a,{o["id"]:o for o in resolve(rows,read(path))[0]})
        self.assertEqual(a["geb_71"]["roof_m"],588)
        self.assertEqual(a["geb_71"]["ridge_deg"],35)
        self.assertFalse(a["geb_71"]["visible"])
        self.assertEqual(a["geb_67"]["status"],"excluded")
        self.assertEqual(a["outside"]["status"],"unresolved")
        self.assertEqual(a["symbpkt1_39"]["height_m"],9)
        self.assertEqual(a["lin_1729"]["height_m"],2.1)
        self.assertNotIn("display_height_m",a["lin_1729"])
        for path in a["lin_1729"]["paths_mm"]:
            p = to_geographic(path)
            np.testing.assert_allclose(Terrain().geographic(p[:,:2]),p[:,2],rtol=0,atol=1e-8)
        cfg["overrides"]["geb_missing"]={}
        with self.assertRaisesRegex(ValueError,"geb_missing"):
            resolve(rows,cfg)

    def test_invalid_decisions(self):
        for o in (dict(height_m=-1),dict(height_m=True),dict(base_m=float("inf")),dict(width_m=0),
                  dict(diameter_m=float("nan")),dict(status="measured"),dict(hieght_m=2)):
            with self.assertRaises(ValueError):
                options(o)

    def test_rollback(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root/"prior").mkdir()
            for f in ["a","b","new"]:
                (root/f).write_text(f)
            with self.assertRaises(OSError):
                publish([(root/"new",root/"a"),(root/"missing",root/"b")],root/"prior")
            self.assertEqual([(root/f).read_text() for f in ("a","b")],["a","b"])


@unittest.skipUnless(os.getenv("TEST_FREECAD")=="1","Use TEST_FREECAD=1 after generation")
class Native(unittest.TestCase):
    def run_native(self,*args):
        with tempfile.TemporaryDirectory() as temp:
            subprocess.run([os.environ.get("CONDA_EXE") or "conda","run","-n","freecad_env",
                            "--no-capture-output","python","-Bu",ROOT/"tests/native_surroundings.py",*args],
                           check=True,timeout=60,env=dict(os.environ,QT_QPA_PLATFORM="offscreen",
                           LIBGL_ALWAYS_SOFTWARE="1",XDG_CACHE_HOME=temp))

    def test_overridden_solids(self):
        self.run_native()

    def test_combined(self):
        installation = ROOT.parent/"installations"
        original = installation/"exports/existing_permarig"
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"test.FCStd"
            subprocess.run(["bash",installation/"scripts/generate_installation.sh","--output",path,
                            "--with-surroundings","--strict"],check=True,timeout=150)
            exports = path.with_suffix(".exports")
            check = read(exports/"validation_results.json")
            self.assertTrue(check["reopened"])
            self.assertEqual(check["surroundings"]["counts"],read(PHASE/"resolved_surroundings.json")["counts"])
            for name in ("structural_elements.csv","structural_nodes.csv"):
                self.assertEqual(digest(exports/name),digest(original/name))
            expected = read(original/"resolved_geometry.json")
            combined = read(exports/"resolved_geometry.json")
            expected.pop("sources")
            combined.pop("sources")
            self.assertEqual(combined,expected)
            self.run_native(path.rename(path.with_name("relocated.FCStd")))
