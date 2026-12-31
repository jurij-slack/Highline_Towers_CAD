"""Resolve EPSG:31254 features and estimates without any installation inputs."""
import csv
import json
from collections import Counter
import numpy as np
from osgeo import ogr, gdal, osr

from site_coordinates import (ROOT, OUT, CAD, ORIGIN, Terrain, read, write, require,
                              to_geographic, to_local)
from inspect_surroundings import CONFIG, PHASE, box, digest, inspect
from prepare_terrain import source, lines, split_line

GROUP = dict(building="Buildings", tree="Trees", canopy="Vegetation_Areas",
             fence="Fences_and_Walls", wall="Fences_and_Walls", margin="Roads_and_Paths",
             pole="Sports_Infrastructure", obstacle="Other_Obstacles")
CODES = {"L-ZAU":"fence", "L-MAU2":"wall", "L-LEI":"margin","L-RAK":"margin"}
EVIDENCE = {"municipal_survey","raster_estimate","photo_interpretation","user_planning",
            "field_measurement","unresolved"}


def geom(record):
    return ogr.CreateGeometryFromJson(json.dumps(record["geometry"]))


def stats(values):
    data = np.asarray(values,float)
    data = data[np.isfinite(data)]
    if not data.size:
        return {"n":0}
    return dict(n=int(data.size), **dict(zip(("min","p10","median","p75","p90","p95","max"),
                                           np.percentile(data,[0,10,50,75,90,95,100]).tolist())))


def footprint(g):
    if g.GetGeometryName() not in ("POLYGON","MULTIPOLYGON") or g.IsEmpty() or not g.IsValid():
        raise ValueError("Invalid footprint")
    parts = [g] if g.GetGeometryName()=="POLYGON" else list(g)
    require(all(r.GetPointCount()>=4 and r.GetPoint(0)==r.GetPoint(r.GetPointCount()-1)
                for p in parts for r in p) and g.Area()>0,"Open or degenerate ring")
    return dict(area_m2=g.Area(),parts=len(parts),holes=sum(p.GetGeometryCount()-1 for p in parts))


def mask(g, shape, gt):
    ds = gdal.GetDriverByName("MEM").Create("", shape[1],shape[0],1,gdal.GDT_Byte)
    ds.SetGeoTransform(gt)
    layer_ds = ogr.GetDriverByName("Memory").CreateDataSource("")
    crs = osr.SpatialReference()
    crs.ImportFromEPSG(31254)
    crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    ds.SetSpatialRef(crs)
    layer = layer_ds.CreateLayer("footprint",crs)
    feature = ogr.Feature(layer.GetLayerDefn())
    feature.SetGeometry(g)
    layer.CreateFeature(feature)
    gdal.RasterizeLayer(ds,[1],layer,burn_values=[1])
    return ds.ReadAsArray().astype(bool)


def raster(ds, window):
    band = ds.GetRasterBand(1)
    data = band.ReadAsArray(*window).astype(float)
    data[band.GetMaskBand().ReadAsArray(*window)==0] = np.nan
    return data


def building_stats(g,dgm,dom):
    """Native pixel-centre samples. Use the raw halo even beyond the Phase 2 mesh."""
    gt = dgm.GetGeoTransform()
    require(gt==dom.GetGeoTransform() and (dgm.RasterXSize,dgm.RasterYSize)==
            (dom.RasterXSize,dom.RasterYSize),"DGM/DOM grids disagree")
    w,e,s,n = g.GetEnvelope()
    x,y = gt[0],gt[3]
    step = gt[1]
    a,b = np.floor([(w-x-2)/step,(y-n-2)/step]).astype(int)
    c,d = np.ceil([(e-x+2)/step,(y-s+2)/step]).astype(int)
    i,j = max(0,int(a)),max(0,int(b))
    width,height = min(int(c),dgm.RasterXSize)-i,min(int(d),dgm.RasterYSize)-j
    if min(width,height)<=0:
        return dict(coverage="outside",reason="Outside raster")
    z,h = [raster(ds,(i,j,width,height)) for ds in (dgm,dom)]
    affine = (x+i*step,step,0,y-j*step,0,-step)
    inside = mask(g,z.shape,affine)
    core = g.Buffer(-.75)
    inner = mask(core,z.shape,affine) if not core.IsEmpty() else np.zeros_like(inside)
    fallback = inner.sum()<6
    if fallback:
        inner = inside
    ring = mask(g.Buffer(1.5),z.shape,affine) & ~inside
    ground, roof, delta = stats(z[ring]), stats(h[inner]), stats((h-z)[inner])
    missing = int(np.sum(~np.isfinite((h-z)[inside])))
    complete = w>=x+step/2 and n<=y-step/2 and e<=x+(dgm.RasterXSize-.5)*step and s>=y-(dgm.RasterYSize-.5)*step
    result = dict(coverage="full" if complete and not missing else "partial",
                  ring_clipped=bool(a<i or b<j or c>i+width or d>j+height), missing=missing,
                  ground=ground, interior_ground=stats(z[inside]), dom=roof, agl=delta,
                  full_dom=stats(h[inside]), inset_m=0 if fallback else .75,
                  eaves_m=None, maximum_roof_m=None)
    if not complete or ground["n"]<6 or delta["n"]<6 or delta["n"]<inner.sum()*.8:
        return dict(result,reason="Insufficient ground or surface coverage")
    base = ground["median"]
    result.update(base_estimate_m=base, roof_estimate_m=roof["median"],
                  height_estimate_m=roof["median"]-base,
                  ground_range_m=ground["max"]-ground["min"])
    if delta["median"]<1.5 or result["height_estimate_m"]<1.5:
        result["reason"]="No convincing elevated majority"
    return result


def vegetation(t,delta,xy,diameter):
    """Within a capped neighbourhood, summarise actual above-ground returns."""
    x,y = xy
    r = min(3.,diameter/2) if diameter else 1.75
    rows,cols = np.ogrid[:delta.shape[0],:delta.shape[1]]
    data = delta[(t.w+cols*t.step-x)**2+(t.n-rows*t.step-y)**2 <= r*r]
    summary = stats(data)
    summary.update(radius_m=r,clipped=bool(x-r<t.w or x+r>t.e or y-r<t.s or y+r>t.n))
    height = summary.get("p90") if summary["n"]>=6 and summary.get("median",0)>1 else None
    return summary,height


def classify(r):
    a = r["attributes"]
    name = r["id"].split("_")[0]
    if name=="geb":
        return "building"
    if name=="lin":
        return CODES.get(a["LAYER"])
    if name=="symbpkt1":
        if a["LAYER"]=="S-BAUM":
            return "tree"
        if a["BLOCK"]=="LI00":
            return "pole"


def spot_check(rows,t):
    residuals = []
    for r in rows:
        if r["id"].startswith("vermpkt_"):
            try:
                z = float(r["attributes"]["ATT2"])
                ground = t.geographic(r["geometry"]["coordinates"])
            except (TypeError,ValueError):
                continue
            if z>0:
                residuals.append(z-ground)
    return stats(residuals)


def options(o):
    allowed = {"base_m","height_m","roof_type","ridge_deg","eaves_height_m","diameter_m",
               "thickness_m","width_m","depth_m","xy_m","path_m","visible","include",
               "notes","status","provenance","reference_photos"}
    require(not set(o)-allowed, f"Unknown override fields {set(o)-allowed}")
    for key,v in o.items():
        if key in ("visible","include"):
            require(type(v)==bool,"Expected boolean "+key)
        if key.endswith("_m") or key=="ridge_deg":
            a = np.asarray(v)
            require(a.dtype.kind in "iuf" and np.isfinite(a).all(),"Expected finite numbers "+key)
            if key=="xy_m":
                require(a.shape==(2,),"Expected E,N")
            elif key=="path_m":
                require(a.ndim==2 and a.shape[0]>=2 and a.shape[1]==2,"Expected line path")
            else:
                require(a.ndim==0 and (key in ("base_m","ridge_deg") or v>0),"Invalid "+key)
    require(o.get("provenance","user_planning") in EVIDENCE and o.get("status","provisional")
            in ("provisional","planning","unresolved","measured"),"Invalid provenance/status")
    if o.get("status")=="measured":
        require(o.get("provenance")=="field_measurement" and o.get("notes") and "height_m" in o,
                "Measured needs explicit field height and evidence")


def building(r,o,g,dgm,dom,mesh,seen):
    try:
        r.update(footprint(g))
    except ValueError as exc:
        r["reason"]=str(exc)
        return
    if any(g.Equals(other) or g.SymmetricDifference(other).IsEmpty() for other in seen):
        r["reason"]="Duplicate footprint"
        return
    seen.append(g)
    a = building_stats(g,dgm,dom)
    r.update(samples=a, beyond_mesh=not mesh.Contains(g),roof_type=o.get("roof_type","LoD1"),
             base_m=o.get("base_m",a.get("base_estimate_m")),
             base_source=o.get("provenance","user_planning") if "base_m" in o else "DGM ring median",
             confidence="low" if r["area_m2"]<30 or a.get("agl",{}).get("p90",0)-
             a.get("agl",{}).get("median",0)>2 else "moderate")
    require(r["roof_type"] in ("LoD1","flat","gabled"),"Unsupported roof")
    if r["base_m"] is None or ("reason" in a and "height_m" not in o):
        r["reason"]=a.get("reason","Missing ground")
        return
    r["height_m"]=o["height_m"] if "height_m" in o else a["roof_estimate_m"]-r["base_m"]
    require(r["height_m"]>0,"Nonpositive building height")
    r["roof_m"]=r["base_m"]+r["height_m"]
    if r["roof_type"]!="gabled":
        require(not {"ridge_deg","eaves_height_m"}.intersection(o),"Ridge and eaves require gabled roof")
    else:
        require("ridge_deg" in o and 0<o.get("eaves_height_m",0)<r["height_m"],"Gable needs ridge_deg and lower eaves_height_m")
    if "height_m" not in o:
        r["height_source"]="raster_estimate"


def resolve(rows,cfg):
    t = Terrain()
    require(np.array_equal(t.origin,ORIGIN),"Stale terrain")
    delta = Terrain(OUT/"surface.npz").z-t.z
    dgm,dom = source("dgm"),source("dom")
    mesh = box([t.w,t.s,t.e,t.n])
    extent = box(cfg["extent_wsen_m"])
    vis = cfg["visualization"]
    options({"height_m":vis["fence_display_m"],"width_m":vis["pole_display_m"]})
    require(set(vis["hidden_groups"])<=set(GROUP.values()),"Unknown hidden group")
    work = {r["id"]:(classify(r),r,cfg["overrides"].get(r["id"],{})) for r in rows if classify(r)}
    stale = (set(cfg["overrides"])|set(cfg["excluded"]))-work.keys()
    if stale:
        # Distinguish a smaller selection from a broken source reference.
        ds = ogr.Open(str(ROOT/cfg["source"]))
        layers = {l.GetName().split("_")[0]: l for l in ds}
        for uid in sorted(stale):
            name,_,fid = uid.partition("_")
            feature = layers[name].GetFeature(int(fid)) if name in layers and fid.isdigit() else None
            require(feature is not None and not feature.GetGeometryRef().Intersects(extent),
                    "Unmatched override/exclusion "+uid)
            print("Outside selection, inactive decision",uid)
    for record in cfg["manual"]:
        o = record.copy()
        uid,k = o.pop("id"),o.pop("kind")
        require(uid and uid not in work and k in GROUP and k!="building" and "provenance" in o,
                "Invalid or duplicate manual object "+uid)
        work[uid]=(k,{},o)
    objects,seen = [],[]
    for uid,(kind,raw,o) in work.items():
        options(o)
        applicable = dict(building={"roof_type","base_m","ridge_deg","eaves_height_m"},
                          fence={"path_m","thickness_m"},wall={"path_m","thickness_m"},
                          margin={"path_m"},tree={"xy_m","diameter_m"},canopy={"xy_m","diameter_m"},
                          pole={"xy_m","diameter_m"},obstacle={"xy_m","width_m","depth_m"})
        for key in o:
            if key in set.union(*applicable.values()):
                require(key in applicable[kind],uid+" incompatible override "+key)
        require(not (kind=="margin" and "height_m" in o),"Surface edges cannot be extruded")
        source_kind = o.get("provenance","user_planning")
        r = dict(raw,id=uid,kind=kind,group=GROUP[kind],status="provisional",confidence="low",
                 visible=True,geometry_source="municipal_survey" if raw else source_kind,
                 height_source=source_kind if "height_m" in o else "unresolved",decision=o)
        r.update(o)
        objects.append(r)
        if uid in cfg["excluded"] or not o.get("include",True):
            r.update(status="excluded")
            continue
        linear = kind in ("margin","fence","wall")
        if "path_m" in o or "xy_m" in o:
            r.update(geometry_source=source_kind,geometry=dict(type="LineString" if linear else "Point",
                       coordinates=o["path_m" if linear else "xy_m"]))
        require("geometry" in r,"Missing manual geometry "+uid)
        g = geom(r)
        if not g.Intersects(extent):
            r["reason"]="Outside selection"
        elif kind=="building":
            building(r,o,g,dgm,dom,mesh,seen)
            r["address_labels"]=[p["attributes"]["ADRESSE"] for p in rows
                                  if p["id"].startswith("hnr_") and g.Contains(geom(p))]
        elif linear:
            require(g.IsValid() and g.Length()>0,"Invalid path "+uid)
            paths = []
            for line in lines(g.Intersection(extent)):
                xyz = split_line(line,t)
                if len(xyz)>1:
                    en = to_geographic(xyz)
                    require(np.max(abs(t.geographic(en[:,:2])-en[:,2]))<1e-7,"Invalid drape")
                    paths.append(xyz.tolist())
            r.update(paths_mm=paths,clipped=not extent.Contains(g))
            if not paths:
                r["reason"]="No nonzero path inside extent"
            if kind=="fence" and "height_m" not in o:
                r["display_height_m"]=vis["fence_display_m"]
            require("thickness_m" not in o or "height_m" in o,"Thickness needs explicit height")
        else:
            xy = r["geometry"]["coordinates"]
            r["base_m"]=float(t.geographic(xy))
            if kind in ("tree","canopy"):
                r["samples"],estimate=vegetation(t,delta,xy,o.get("diameter_m"))
                if "height_m" not in o and estimate:
                    r.update(height_m=estimate,height_source="raster_estimate")
                if not r.get("height_m"):
                    r["reason"]="Weak or missing canopy return"
            elif kind=="pole" and "height_m" not in o:
                r["display_height_m"]=vis["pole_display_m"]
            elif kind=="obstacle":
                require({"height_m","width_m","depth_m"}<=o.keys(),"Box requires three dimensions")
        if "reason" in r or r["status"]=="unresolved":
            r.update(status="unresolved",confidence="unresolved")
            r.setdefault("reason",o.get("notes","Pending review"))
        elif "height_m" in o:
            r["confidence"]="manual, see evidence"
    return objects,spot_check(rows,t)


def export(dest,records):
    subsets = {"buildings":["building"],"vegetation":["tree","canopy"],
               "infrastructure":["fence","wall","margin","pole","obstacle"]}
    for filename,kinds in subsets.items():
        features = [dict(type="Feature",id=r["id"],geometry=r["geometry"],
                    properties={k:v for k,v in r.items() if k not in ("geometry","paths_mm")})
                    for r in records if r["kind"] in kinds and "geometry" in r]
        write(dest/(filename+".geojson"),dict(type="FeatureCollection",
              crs=dict(type="name",properties=dict(name="EPSG:31254")),features=features))
    with (dest/"building_heights.csv").open("w",newline="") as stream:
        headers = ["id","status","area_m2","base_m","height_m","roof_m","roof_type","beyond_mesh",
                   "height_source","confidence","reason"]
        stats_keys = ["ground","interior_ground","full_dom","dom","agl"]
        cols = list(stats([0]))
        writer = csv.writer(stream)
        writer.writerow(headers+["coverage","inset_m","ground_range_m"]+[f"{s}_{k}" for s in stats_keys for k in cols])
        for r in records:
            if r["kind"]=="building":
                a=r.get("samples",{})
                writer.writerow([r.get(k) for k in headers]+[a.get(k) for k in ("coverage","inset_m","ground_range_m")]+
                                [a.get(s,{}).get(k) for s in stats_keys for k in cols])


def prepare(dest):
    cfg = read(CONFIG)
    rows = inspect(dest,cfg)
    records,comparison = resolve(rows,cfg)
    reviewed = {p["filename"] for p in read(dest/"photo_inventory.json") if isinstance(p["review"],dict)}
    for r in records:
        require(set(r.get("reference_photos",[]))<=reviewed, "Recheck photo references for "+r["id"])
    active = [r for r in records if r["status"] not in ("excluded","unresolved")]
    report = dict(schema_version=1,epsg=31254,origin_m=ORIGIN.tolist(),source=cfg["source"],
                  attribution=cfg["attribution"],source_sha256=cfg["source_sha256"],config_sha256=digest(CONFIG),
                  property_sha256=digest(CAD),visualization=cfg["visualization"],extent_wsen_m=cfg["extent_wsen_m"],
                  inactive_source_decisions=sorted((set(cfg["overrides"])|set(cfg["excluded"]))-
                                                   {r["id"] for r in records}),
                  counts=Counter(r["kind"] for r in active),ATT2_positive_minus_DGM_m=comparison,
                  unresolved={r["id"]:r["reason"] for r in records if r["status"]=="unresolved"},objects=records)
    write(dest/"resolved_surroundings.json",report)
    export(dest,records)
    print(report["counts"],report["unresolved"])
    return report


if __name__=="__main__":
    prepare(ROOT/"processed/phase4_debug")
