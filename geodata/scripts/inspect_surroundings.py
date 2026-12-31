"""Read-only inventory and full, unclipped selection from the supplied municipal GeoPackage."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sqlite3

import numpy as np
from osgeo import ogr, osr
from PIL import Image, ExifTags
from site_coordinates import ROOT, Terrain, check_config, require, read, write

ogr.UseExceptions()
PHASE = ROOT/"processed/phase4"
CONFIG = ROOT/"surroundings_config.json"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def box(bounds):
    w,s,e,n = bounds
    require(np.isfinite(bounds).all() and w<e and s<n, "Invalid extent")
    return ogr.CreateGeometryFromWkt(f"POLYGON (({w} {s},{e} {s},{e} {n},{w} {n},{w} {s}))")


def transform(src):
    src = src.Clone()
    dst = osr.SpatialReference()
    dst.ImportFromEPSG(31254)
    for crs in (src,dst):
        crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return None if src.IsSame(dst) else osr.CoordinateTransformation(src,dst)


def geometry(g):
    return json.loads(g.ExportToJson(["COORDINATE_PRECISION=17"]))


def inventory(layer, extent, changed, selection):
    name = layer.GetName()
    role = name.split("_")[0]
    crs = layer.GetSpatialRef()
    require(crs is not None, f"Missing CRS for {name}")
    conversion = transform(crs)
    fields = {f.name:dict(type=f.GetTypeName(),examples=[]) for f in layer.schema}
    classes, local, dates = Counter(), Counter(), Counter()
    bounds = []
    missing = 0
    for f in layer:
        values = f.items()
        for key,v in values.items():
            samples = fields[key]["examples"]
            if v is not None and len(samples)<6 and v not in samples:
                samples.append(v)
        code = " / ".join(str(values[k]) for k in ("LAYER","TYPE","SYMB","BLOCK") if k in values) or role
        classes[code] += 1
        if values.get("DATUM"):
            dates[values["DATUM"]] += 1
        g = f.GetGeometryRef()
        if not g or g.IsEmpty():
            missing += 1
            continue
        bounds.append(g.GetEnvelope())
        if conversion:
            g = g.Clone()
            require(g.Transform(conversion)==0, "Failed transform "+name)
        if g.Intersects(extent):
            local[code] += 1
            selection.append(dict(id=f"{role}_{f.GetFID()}", layer=name, fid=f.GetFID(),
                                  attributes=values, geometry=geometry(g)))
    native = None
    if bounds:
        x,X,y,Y = zip(*bounds)
        native = [min(x),min(y),max(X),max(Y)]
    return dict(layer=name, native_epsg=crs.GetAuthorityCode(None), crs=crs.GetName(),
                transformed=bool(conversion), native_wsen=native, fields=fields,
                geometry=ogr.GeometryTypeToName(layer.GetGeomType()), count=sum(classes.values()),
                classes=classes, empty_geometry=missing, in_extent=local, last_change=changed,
                DATUM=dates, elevation="ATT2 candidate spot heights only, units and role unconfirmed"
                if role=="vermpkt" else "No height field identified", has_z=bool(ogr.GT_HasZ(layer.GetGeomType())))


def photos(config):
    records = []
    for path in sorted((ROOT/"reference_photos").rglob("*")):
        if not path.is_file():
            continue
        key = str(path.relative_to(ROOT/"reference_photos"))
        note = config["photo_review"].get(key,{})
        sha = digest(path)
        with Image.open(path) as im:
            im.load()
            exif = im.getexif()
            tags = {ExifTags.TAGS.get(k,str(k)):str(v) for k,v in
                    {**exif,**exif.get_ifd(34665)}.items()}
            gps = {ExifTags.GPSTAGS.get(k,str(k)):str(v) for k,v in exif.get_ifd(34853).items()}
            records.append(dict(filename=key, sha256=sha, dimensions_px=im.size, exif=tags, gps=gps,
                                acquisition=tags.get("DateTimeOriginal"),
                                review=note if note.get("sha256")==sha else "Manual review required"))
    return records


def inspect(dest, config):
    check_config()
    require(config["schema_version"]==1, "Unsupported surroundings config")
    extent = box(config["extent_wsen_m"])
    t = Terrain()
    require(box([t.w,t.s,t.e,t.n]).Contains(extent), "Limit selection to the existing terrain")
    files = sorted(p for sub in ("naturstandskarte","naturstadkarte")
                   for p in (ROOT/"raw"/sub).rglob("*") if p.is_file())
    path = ROOT/config["source"]
    require(files == [path], f"Review changed survey inventory and source mapping: {files}")
    require(digest(path)==config["source_sha256"],
            "Survey delivery changed. Reconcile all FIDs, overrides and exclusions before updating source_sha256.")
    ds = ogr.Open(str(path),0)
    with sqlite3.connect(path.as_uri()+"?mode=ro",uri=True) as db:
        stamps = dict(db.execute("SELECT table_name,last_change FROM gpkg_contents"))
        metadata = list(db.execute("SELECT metadata FROM gpkg_metadata"))
    rows = []
    layers = [inventory(l,extent,stamps[l.GetName()],rows) for l in ds]
    require(len({r["id"] for r in rows})==len(rows),"Ambiguous municipal IDs")
    info = dict(filename=config["source"], sha256=digest(path), metadata=metadata,
                publisher=config["attribution"], publication="20261201 filename token only",
                extent_wsen_m=config["extent_wsen_m"], target_epsg=31254, layers=layers,
                interpretation=config["interpretation"], other_codes="Unresolved, preserved without classification")
    dest.mkdir(parents=True,exist_ok=True)
    write(dest/"source_inventory.json",info)
    write(dest/"municipal_selection.json",rows)
    write(dest/"photo_inventory.json",photos(config))
    print(len(layers),"layers,",len(rows),"intersections",dest)
    return rows


if __name__=="__main__":
    inspect(ROOT/"processed/phase4_debug", read(CONFIG))
