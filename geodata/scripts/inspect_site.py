#!/usr/bin/python3
"""Read the Tirol DKM + single tile bundle. Regenerate Phase 1 outputs offline."""
import argparse
import csv
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np
from osgeo import gdal, ogr, osr

for module in (gdal, ogr, osr):
    module.UseExceptions()
gdal.SetConfigOption("GDAL_PAM_ENABLED", "NO")  # no .aux.xml writes beside sources
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "processed"
MAPS = OUT / "diagnostics"
ROLES = ("dop", "dgm", "dom", "dgm_shd", "dom_shd")
LAYERS = dict(GST="parcels", GNR="number labels", VGG="administrative and parcel boundaries",
              NFL="land use polygons", NSL="use boundaries and other lines",
              NSY="use symbols", FPT="control points", SGG="border and boundary points",
              SSB="other symbols and annotation")


def save_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                    encoding="utf-8")


def save_csv(name, fields, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


@lru_cache(None)
def crs(epsg):
    ref = osr.SpatialReference()
    ref.ImportFromEPSG(epsg)
    ref.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return ref


def identify(ref):
    if not ref or ref.GetAuthorityName(None) != "EPSG":
        raise ValueError("Missing or unresolved source CRS")
    code = int(ref.GetAuthorityCode(None))
    # The DOP explicitly uses E,N axes. Check the projection independently of axis order.
    if code not in (31254, 31255) or ref.ExportToProj4() != crs(code).ExportToProj4():
        raise ValueError(f"Unverified projection {ref.ExportToWkt()}")
    return code


def envelope(geometry):
    w, e, s, n = geometry.GetEnvelope()
    return [w, s, e, n]


@lru_cache(None)
def footprint(bounds, src, dst):
    w, s, e, n = bounds
    poly = ogr.CreateGeometryFromWkt(
        f"POLYGON (({w} {s},{e} {s},{e} {n},{w} {n},{w} {s}))")
    if src != dst:
        poly.Segmentize(10)
        poly.Transform(osr.CoordinateTransformation(crs(src), crs(dst)))
    return poly


def inspect_rasters(paths):
    rows, grids = {}, {}
    for path in paths:
        match = re.fullmatch(r"(dop|dgm_50cm|dom_50cm)(_shd)?_(\d+-\d+)_(\d{4})", path.stem)
        if not match:
            raise ValueError(f"Unknown raster {path}")
        role = match[1][:3] + (match[2] or "")
        if role in rows:
            raise ValueError(f"Multiple {role} tiles. Review coverage before mosaicking.")
        ds = gdal.Open(str(path), gdal.GA_ReadOnly)
        ref = ds.GetSpatialRef()
        code = identify(ref)
        gt = ds.GetGeoTransform(can_return_null=True)
        if not gt or gt[1] <= 0 or gt[5] >= 0 or gt[2] or gt[4]:
            raise ValueError(f"Expected north-up georeferencing in {path}")
        x, dx, _, y, _, dy = gt
        width, height = ds.RasterXSize, ds.RasterYSize
        band = ds.GetRasterBand(1)
        if ds.RasterCount != (3 if role == "dop" else 1):
            raise ValueError(f"Check band layout in {path}")
        valid = np.ones((height, width), dtype=bool)
        for i in range(1, ds.RasterCount + 1):
            b = ds.GetRasterBand(i)
            if b.GetMaskFlags() != gdal.GMF_ALL_VALID:
                valid &= b.GetMaskBand().ReadAsArray() != 0
        data = ds.ReadAsArray()
        if data.ndim == 3:
            data = np.moveaxis(data, 0, -1)
        else:
            valid &= np.isfinite(data)
        world = path.with_suffix(".tfw")
        if world.exists():
            expected = [dx, 0, 0, dy, x + dx/2, y + dy/2]
            if not np.allclose(np.loadtxt(world), expected, atol=1e-8, rtol=0):
                raise ValueError(f"World file conflicts with GeoTIFF {path}")
        rows[role] = dict(path=str(path.relative_to(ROOT)), tile=match[3], year_label=match[4],
                          acquisition_date=None, format=ds.GetDriver().ShortName, epsg=code,
                          axis_mapping=ref.GetDataAxisToSRSAxisMapping(),
                          bounds=[x, y + height*dy, x + width*dx, y], transform=gt,
                          size=[width, height], resolution_m=[dx, -dy], bands=ds.RasterCount,
                          dtype=gdal.GetDataTypeName(band.DataType), nodata=band.GetNoDataValue(),
                          invalid_pixels=int(valid.size-valid.sum()),
                          elevation_range=[float(data[valid].min()), float(data[valid].max())]
                          if role in ("dgm", "dom") else None, band_unit=band.GetUnitType() or None,
                          world_file_verified=str(world.relative_to(ROOT)) if world.exists() else None,
                          metadata=ds.GetMetadata(), image_structure=ds.GetMetadata("IMAGE_STRUCTURE"))
        grids[role] = data, valid
    if set(rows) != set(ROLES) or len({(r["epsg"], r["tile"]) for r in rows.values()}) != 1:
        raise ValueError("Expected five products for one tile in one projected CRS")
    for key in ("size", "transform", "year_label"):
        if rows["dgm"][key] != rows["dom"][key]:
            raise ValueError(f"Cannot subtract DGM and DOM with different {key}")
    return rows, grids


def inspect_vectors(paths, rasters, target, names):
    rows, parcels, labels, splits = [], [], [], []
    for path in paths:
        role = path.stem[5:8]
        ds = ogr.Open(str(path), 0)
        layer = ds.GetLayer()
        code = identify(layer.GetSpatialRef())
        xml = ET.parse(str(path) + ".xml")
        dates = set(re.findall(r"STICHTAGSDATEN\\(\d{4}-\d{2}-\d{2})", " ".join(xml.getroot().itertext())))
        count = layer.GetFeatureCount()
        w, e, s, n = layer.GetExtent() if count else (None,)*4
        covers = {k: footprint(tuple(r["bounds"]), r["epsg"], code) for k, r in rasters.items()}
        row = dict(path=str(path.relative_to(ROOT)), kg=path.parent.name, role=role,
                   description=LAYERS[role], geometry=ogr.GeometryTypeToName(layer.GetGeomType()),
                   features=count, epsg=code, west=w, south=s, east=e, north=n,
                   snapshot="|".join(sorted(dates)), xml_created=xml.findtext(".//CreaDate"),
                   dbf_updated=layer.GetMetadataItem("DBF_DATE_LAST_UPDATE"),
                   fields="|".join(f.GetName() for f in layer.schema),
                   height_min=None, height_max=None, height_missing_or_zero=None)
        if role == "FPT":
            heights = [f["HOEHE"] for f in layer if f["HOEHE"]]
            row.update(height_min=min(heights, default=None), height_max=max(heights, default=None),
                       height_missing_or_zero=count-len(heights))
        for key in ("dop", "dgm"):
            left, bottom, right, top = envelope(covers[key])
            if not count or e < left or w > right or s > top or n < bottom:
                row[key + "_intersections"] = 0
                continue
            layer.SetSpatialFilter(covers[key])
            row[key + "_intersections"] = layer.GetFeatureCount()
        layer.SetSpatialFilter(None)
        rows.append(row)
        if role not in ("GST", "GNR"):
            continue
        if layer.GetLayerDefn().GetFieldDefn(layer.GetLayerDefn().GetFieldIndex("GNR")).GetType() != ogr.OFTString:
            raise ValueError(f"Non-text GNR in {path}")
        layer.SetAttributeFilter(f"GNR = '{target}' OR GNR LIKE '{target}/%'")
        for f in layer:
            kg, gnr = f["KG"], f["GNR"]
            if gnr != target:
                if role == "GST":
                    splits.append(dict(kg=kg, gnr=gnr, path=row["path"], fid=f.GetFID()))
                continue
            if role == "GNR":
                labels.append(kg)
                continue
            g = f.GetGeometryRef()
            if not g.IsValid() or g.GetArea() <= 0:
                raise ValueError(f"Review invalid parcel {kg} {gnr}")
            area = g.GetArea()
            x, y = g.Centroid().GetPoint()[:2]
            p = dict(kg=kg, name=names.get(kg), gnr=gnr, epsg=code, area_m2=area,
                     centroid_e=x, centroid_n=y, **dict(zip(("west","south","east","north"), envelope(g))),
                     rstatus=f["RSTATUS"], mst=f["MST"], path=row["path"], fid=f.GetFID())
            for key, extent in covers.items():
                intersection = g.Intersection(extent)
                p[key + "_pct"] = min(100., 100 * intersection.GetArea() / area) if not intersection.IsEmpty() else 0.
            p["wkt"] = g.ExportToIsoWkt()
            parcels.append(p)
    summary = dict(layer_count=len(rows), parcel_features=sum(r["features"] for r in rows if r["role"]=="GST"),
                   exact_matches=len(parcels), number_labels=len(labels),
                   labels_agree=Counter(labels)==Counter(p["kg"] for p in parcels),
                   subdivisions=len(splits), kg_with_dop_overlap=sorted({r["kg"] for r in rows
                   if r["role"]=="GST" and r["dop_intersections"]}))
    return rows, parcels, splits, summary


def parcel_mask(g, r):
    width, height = r["size"]
    mask = gdal.GetDriverByName("MEM").Create("", width, height, 1, gdal.GDT_Byte)
    mask.SetGeoTransform(r["transform"])
    mask.SetSpatialRef(crs(r["epsg"]))
    ds = ogr.GetDriverByName("Memory").CreateDataSource("")
    layer = ds.CreateLayer("boundary", crs(r["epsg"]), g.GetGeometryType())
    f = ogr.Feature(layer.GetLayerDefn())
    f.SetGeometry(g)
    layer.CreateFeature(f)
    gdal.RasterizeLayer(mask, [1], layer, burn_values=[1])
    return mask.ReadAsArray().astype(bool)


def heights(rasters, grids):
    ground, good = grids["dgm"]
    surface, ok = grids["dom"]
    diff, valid = surface - ground, good & ok
    grids["dom_minus_dgm"] = diff, valid
    r = rasters["dgm"]
    ds = gdal.GetDriverByName("GTiff").Create(str(MAPS / "dom_minus_dgm.tif"), *r["size"],
        1, gdal.GDT_Float32, options=["COMPRESS=DEFLATE","PREDICTOR=3","TILED=YES"])
    ds.SetGeoTransform(r["transform"])
    ds.SetSpatialRef(crs(r["epsg"]))
    band = ds.GetRasterBand(1)
    band.SetNoDataValue(-9999)
    band.SetDescription("DOM minus DGM | Land Tirol | " + r["year_label"])
    band.SetUnitType("m")
    band.WriteArray(np.where(valid, diff, -9999))
    return dict(min=float(diff[valid].min()), max=float(diff[valid].max()),
                negative_pixels=int((diff[valid] < 0).sum()), invalid_pixels=int((~valid).sum()))


def site_stats(g, rasters, grids):
    stats = {}
    for k, (data, valid) in grids.items():
        mask = parcel_mask(g, rasters["dgm" if k=="dom_minus_dgm" else k])
        inside = valid & mask
        row = dict(pixel_centres=int(mask.sum()), valid=int(inside.sum()))
        if k in ("dgm","dom","dom_minus_dgm") and inside.any():
            z = data[inside]
            row.update(min=float(z.min()), median=float(np.median(z)), max=float(z.max()))
            if k=="dom_minus_dgm":
                row["negative_pixels"] = int((z < 0).sum())
        stats[k] = row
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gnr", default="1824")
    parser.add_argument("--margin", type=int, default=25, help="context in metres")
    args = parser.parse_args()
    if not re.fullmatch(r"\.?[0-9]+(?:/[0-9]+)?", args.gnr) or args.margin < 0:
        parser.error("Expected a text parcel number and a nonnegative margin")
    with Path(__file__).with_name("kg_names.csv").open(encoding="utf-8") as f:
        names = {r["kg"]:r["name"] for r in csv.DictReader(f)}
    files = sorted(p for p in (ROOT/"raw").rglob("*") if p.is_file())
    shapes = [p for p in files if p.suffix==".shp"]
    tiffs = [p for p in files if p.suffix==".tif"]
    known = {p.with_suffix(ext) for p in shapes for ext in
             (".shp",".prj",".dbf",".shx",".sbn",".sbx",".shp.xml")}
    known.update(tiffs)
    known.update(p.with_suffix(".tfw") for p in tiffs if p.with_suffix(".tfw").exists())
    if set(files) != known:
        raise ValueError(f"Review unrecognized or missing files: {set(files)^known}")
    MAPS.mkdir(exist_ok=True, parents=True)
    rasters, grids = inspect_rasters(tiffs)
    rows, parcels, splits, summary = inspect_vectors(shapes, rasters, args.gnr, names)
    print(summary)
    candidates = [p for p in parcels if any(p[k+"_pct"] > 0 for k in ROLES)]
    if len(candidates)!=1 or not all(np.isclose(candidates[0][k+"_pct"],100) for k in ROLES):
        raise SystemExit(f"Overlapping KGs: {[p['kg'] for p in candidates]}. "
                         "Need one fully covered parcel. No outputs replaced.")
    p = candidates[0]
    code = rasters["dop"]["epsg"]
    g = ogr.CreateGeometryFromWkt(p["wkt"])
    if p["epsg"] != code:
        g.Transform(osr.CoordinateTransformation(crs(p["epsg"]), crs(code)))
    b = np.array([r["bounds"] for r in rasters.values()])
    common = [*b[:,:2].max(axis=0), *b[:,2:].min(axis=0)]
    w,s,e,n = envelope(g)
    margin = args.margin
    region = [max(common[0], np.floor(w)-margin), max(common[1], np.floor(s)-margin),
              min(common[2], np.ceil(e)+margin), min(common[3], np.ceil(n)+margin)]
    difference = heights(rasters, grids)
    stats = site_stats(g, rasters, grids)
    if any(not row["valid"] or row["valid"] != row["pixel_centres"] for row in stats.values()):
        raise SystemExit("Incomplete parcel pixel coverage. Review masks before proceeding.")
    config = dict(phase=1, parcel=p, search=summary, paths_relative_to="geodata/",
                  rasters={k:dict(path=r["path"],epsg=r["epsg"]) for k,r in rasters.items()},
                  vector_inventory="processed/vector_inventory.csv",
                  raster_inventory="processed/raster_inventory.json",
                  vector_source_epsg=sorted({r["epsg"] for r in rows}),
                  snapshot_dates=sorted({r["snapshot"] for r in rows}),
                  matches="processed/parcel_matches.csv", kg_names="scripts/kg_names.csv",
                  common_projected_epsg=code, shared_bounds_m=common,
                  proposed_processing_bounds_m=region, requested_margin_m=margin,
                  bounds_order=["west","south","east","north"],
                  axes=["easting_m","northing_m","up_m"], cad_mm_per_m=1000,
                  elevation_reference=dict(embedded_vertical_epsg=None, catalogue_epsg=5778,
                                           status="confirm tile provenance before vertical registration"),
                  survey_control=False, local_origin=None, tower_coordinates=None, cad_transform=None,
                  tile_difference=difference, parcel_samples=stats)
    from site_maps import draw
    draw(MAPS, rasters, grids, config, g, crs(code))
    save_json(OUT/"raster_inventory.json", rasters)
    save_csv("vector_inventory.csv", rows[0], rows)
    save_csv("subdivisions.csv", ["kg", "gnr", "path", "fid"], splits)
    save_csv("parcel_matches.csv", parcels[0], parcels)
    save_json(ROOT/"site_config.json", config)


if __name__ == "__main__":
    try:
        main()
    finally:
        footprint.cache_clear()
        crs.cache_clear()
