#!/usr/bin/python3
"""Regression checks for the supplied tile and GNR 1824, after running inspect_site.py."""
import csv
import json
from pathlib import Path

import numpy as np
from osgeo import gdal, ogr

gdal.UseExceptions()
ogr.UseExceptions()
root = Path(__file__).resolve().parents[1]
out = root / "processed"
maps = out / "diagnostics"
cfg = json.loads((root / "site_config.json").read_text(encoding="utf-8"))


def read_rows(name):
    with (out / name).open(encoding="utf-8") as file:
        return list(csv.DictReader(file))


def verify():
    assert cfg["local_origin"] is cfg["tower_coordinates"] is cfg["cad_transform"] is None
    assert cfg["parcel"]["gnr"] == "1824" and cfg["parcel"]["kg"] == "81111"
    inventory = read_rows("vector_inventory.csv")
    assert {root / r["path"] for r in inventory} == set((root / "raw").rglob("*.shp"))
    assert len(inventory) == 3150 and all(r["snapshot"] == "2025-04-01" for r in inventory)
    assert sum(int(r["features"]) for r in inventory if r["role"] == "GST") == 731986
    matches = read_rows("parcel_matches.csv")
    splits = read_rows("subdivisions.csv")
    assert len(splits) == 65 and all(r["gnr"].startswith("1824/") for r in splits)
    assert len(matches) == 68 and cfg["search"]["labels_agree"]
    for row in matches:
        assert row["name"] and row["gnr"] == "1824"
        source = ogr.Open(str(root / row["path"]), 0)
        layer = source.GetLayer()
        f = layer.GetFeature(int(row["fid"]))
        assert f["KG"] == row["kg"] and f["GNR"] == row["gnr"]
        assert layer.GetSpatialRef().GetAuthorityCode(None) == row["epsg"]
        assert f.GetGeometryRef().ExportToIsoWkt() == row["wkt"]
        g = ogr.CreateGeometryFromWkt(row["wkt"])
        assert abs(g.GetArea() - float(row["area_m2"])) < 1e-4
        for role in cfg["rasters"]:
            assert float(row[role+"_pct"]) == (100 if row["kg"]=="81111" else 0)

    rasters = {k:gdal.Open(str(root / r["path"])) for k,r in cfg["rasters"].items()}
    diff = gdal.Open(str(maps / "dom_minus_dgm.tif"))
    for ds in [rasters["dgm"], rasters["dom"], diff]:
        assert ds.GetSpatialRef().GetAuthorityCode(None) == "31254"
        assert ds.GetGeoTransform() == diff.GetGeoTransform()
        assert ds.GetRasterBand(1).GetNoDataValue() == -9999
        assert ds.GetRasterBand(1).GetMaskBand().ReadAsArray().all()
    np.testing.assert_array_equal(diff.ReadAsArray(), rasters["dom"].ReadAsArray()-rasters["dgm"].ReadAsArray())
    assert all(r["valid"] == r["pixel_centres"] > 0 for r in cfg["parcel_samples"].values())

    # Read the saved PNGs through GDAL and locate the gold boundary at each source vertex.
    ring = ogr.CreateGeometryFromWkt(cfg["parcel"]["wkt"])
    for name in ("overview","property_boundary","dgm","dom","hillshade","dom_minus_dgm"):
        ds = gdal.Open(str(maps / (name + ".png")))
        assert ds.GetSpatialRef().GetAuthorityCode(None) == "31254"
        gt = ds.GetGeoTransform()
        assert gt[1] == -gt[5] > 0 and gt[2] == gt[4] == 0
        for x,y in ring.GetGeometryRef(0).GetPoints():
            col, line = gdal.ApplyGeoTransform(gdal.InvGeoTransform(gt), x, y)
            rgb = ds.ReadAsArray(int(col)-5, int(line)-5, 11, 11)[:3]
            assert np.any(np.all(rgb == np.array([255,218,69])[:,None,None],axis=0)), name
    print("Verified inventories, exact parcel geometries, full difference grid and six georeferenced maps.")


if __name__ == "__main__":
    verify()
