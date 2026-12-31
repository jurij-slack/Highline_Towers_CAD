"""Native-grid geographic preprocessing. Run in system Python."""
import numpy as np
from osgeo import gdal, ogr
from PIL import Image

from site_coordinates import (ROOT, SITE, MODEL, ORIGIN, OUT, Terrain, check_config,
                              read, require, to_local, write)

gdal.UseExceptions()
ogr.UseExceptions()
gdal.SetConfigOption("GDAL_PAM_ENABLED", "NO")


def source(role):
    path = SITE["rasters"][role]["path"]
    ds = gdal.Open(str(ROOT/path))
    gt = ds.GetGeoTransform()
    size = 0.2 if role=="dop" else MODEL["mesh"]["spacing_m"]
    inv = read(ROOT/SITE["raster_inventory"])[role]
    require(inv["path"] == path and ds.GetSpatialRef().GetAuthorityCode(None) == "31254"
            and list(gt) == inv["transform"] and gt[1:3] == (size,0)
            and gt[4:] == (0,-size) and ds.RasterCount == (3 if role=="dop" else 1),
            f"Unexpected projection, grid or bands for {path}")
    return ds


def request():
    cfg = MODEL["extent"]
    p = SITE["parcel"]
    bbox = [p[k] for k in ("west","south","east","north")]
    if cfg["mode"] == "explicit":
        bounds = [cfg[k+"_m"] for k in ("west","south","east","north")]
    elif cfg["mode"] == "automatic":
        m = cfg["automatic_margin_m"]
        require(m >= 0, "Negative property margin")
        bounds = [np.floor(v)-m for v in bbox[:2]] + [np.ceil(v)+m for v in bbox[2:]]
    else:
        raise ValueError("Extent mode must be explicit or automatic")
    require(np.isfinite(bounds).all() and all(a<=b for a,b in zip(bounds[:2],bbox[:2]))
            and all(a>=b for a,b in zip(bounds[2:],bbox[2:])), "Extent excludes part of parcel")
    return bounds


def window(ds, bounds, centres, halo=0):
    """Outward snapping. Return GDAL xoff,yoff,width,height and native sample or edge bounds."""
    west, step, _, north, _, _ = ds.GetGeoTransform()
    w,s,e,n = bounds
    shift = .5 if centres else 0
    x0,y0,x1,y1 = np.round(np.array([w-west,north-n,e-west,north-s])/step-shift, 9)
    a,b = int(np.floor(x0))-halo, int(np.floor(y0))-halo
    c,d = int(np.ceil(x1))+halo, int(np.ceil(y1))+halo
    extra = int(centres)
    require(a>=0 and b>=0 and c+extra<=ds.RasterXSize and d+extra<=ds.RasterYSize,
            f"Insufficient coverage in {ds.GetDescription()} for {bounds} with {halo} halo cells")
    return (a,b,c-a+extra,d-b+extra), [west+(a+shift)*step,north-(d+shift)*step,
                                       west+(c+shift)*step,north-(b+shift)*step]


def grid_mesh(z, bounds, step):
    valid = np.isfinite(z)
    cells = valid[:-1,:-1] & valid[:-1,1:] & valid[1:,:-1] & valid[1:,1:]
    require(cells.any(), "No complete cells")
    i,j = np.nonzero(cells)
    used = np.zeros_like(valid)
    for di,dj in ((0,0),(0,1),(1,0),(1,1)):
        used[i+di,j+dj] = True
    ids = np.full(z.shape,-1,dtype=np.int32)
    ids[used] = np.arange(used.sum())
    r,c = np.nonzero(used)
    enh = np.column_stack((bounds[0]+step*c, bounds[3]-step*r, z[used]))
    nw,ne,sw,se = ids[i,j],ids[i,j+1],ids[i+1,j],ids[i+1,j+1]
    faces = np.column_stack((nw,sw,se,nw,se,ne)).reshape(-1,3)
    return enh, faces, np.column_stack((r,c)), cells


def layer(role, ds, name, bounds, photo):
    halo = MODEL["mesh"]["halo_cells"]
    win, mesh = window(ds,bounds,True)
    padded, halo_bounds = window(ds,bounds,True,halo)
    band = ds.GetRasterBand(1)
    raw = band.ReadAsArray(*padded).astype(float)
    raw[band.GetMaskBand().ReadAsArray(*padded)==0] = np.nan
    z = raw[halo:halo+win[3],halo:halo+win[2]]
    step = ds.GetGeoTransform()[1]
    points, faces, rc, cells = grid_mesh(z,mesh,step)
    gt = photo["transform"]
    u = (points[:,0]-gt[0])/gt[1]/photo["width"]
    v = 1-(points[:,1]-gt[3])/gt[5]/photo["height"]
    uv = np.column_stack((u,v))
    require(uv.min()>=-1e-10 and uv.max()<=1+1e-10, "Photo does not cover mesh")
    meta = dict(source=SITE["rasters"][role]["path"], vertices=len(points), triangles=len(faces),
                height_range_m=[points[:,2].min(),points[:,2].max()], invalid_cells=int((~cells).sum()),
                requested_m=bounds, bounds_m=mesh, window_xywh=win, halo_centres_m=halo_bounds,
                halo_cells=halo, spacing_m=step, epsg=31254, diagonal="NW-SE",
                origin_m=ORIGIN.tolist(), mm_per_m=1000, axes=["east","north","up"],
                source_transform=ds.GetGeoTransform())
    np.savez_compressed(OUT/f"{name}.npz", vertices_mm=to_local(points), faces=faces,
                        source_rc=rc+[win[1],win[0]], height_m=z, valid=np.isfinite(z),
                        complete_cells=cells, uv=uv, **meta)
    return meta,z


def crop(ds, bounds):
    win, edges = window(ds,bounds,False)
    rgb = ds.ReadAsArray(*win)
    for i in range(1,4):
        require(ds.GetRasterBand(i).GetMaskBand().ReadAsArray(*win).all(), "Incomplete RGB coverage")
    dest = gdal.Translate(str(OUT/"orthophoto.tif"),ds,srcWin=win,
                          creationOptions=["COMPRESS=DEFLATE","PHOTOMETRIC=RGB"])
    Image.fromarray(rgb.transpose(1,2,0)).save(OUT/"orthophoto.png")
    return dict(width=win[2],height=win[3],window_xywh=win,bounds_m=edges,
                transform=dest.GetGeoTransform(),epsg=31254,uv_origin="southwest pixel edge",
                source=SITE["rasters"]["dop"]["path"])


def split_line(points, terrain):
    # Constant column, row or column minus row marks every possible triangle edge.
    parts = []
    for a,b in zip(points,points[1:]):
        if np.array_equal(a,b):
            continue
        def grid(p):
            x = (p[0]-terrain.w)/terrain.step
            y = (terrain.n-p[1])/terrain.step
            return x,y,x-y
        times = [0.]
        for start,end in zip(grid(a),grid(b)):
            if end != start:
                steps = np.arange(np.floor(min(start,end))+1, np.ceil(max(start,end)))
                times.extend((steps-start)/(end-start))
        t = np.unique(times)
        t = t[np.diff(np.r_[t,1.])>1e-10]
        parts.append(a + t[:,None]*(b-a))
    en = np.vstack([*parts,points[-1]])
    return to_local(np.column_stack((en,terrain.geographic(en))))


def lines(g):
    if g.IsEmpty():
        return
    if g.GetGeometryName()=="LINESTRING":
        yield np.array(g.GetPoints())[:,:2]
    else:
        for i in range(g.GetGeometryCount()):
            yield from lines(g.GetGeometryRef(i))


def boundaries(bounds):
    p = SITE["parcel"]
    ds = ogr.Open(str(ROOT/p["path"]),0)
    lyr = ds.GetLayer()
    f = lyr.GetFeature(p["fid"])
    require(lyr.GetSpatialRef().GetAuthorityCode(None)=="31254" and f["KG"]==p["kg"]
            and f["GNR"]==p["gnr"] and f["RSTATUS"]=="E", "Cadastral record mismatch")
    g = f.GetGeometryRef()
    require(g.ExportToIsoWkt()==p["wkt"] and g.GetGeometryCount()==1,"Parcel geometry changed")
    ring = np.array(g.GetGeometryRef(0).GetPoints())[:,:2]
    terrain = Terrain()
    draped = split_line(ring,terrain)
    neighbours = []
    if MODEL["boundary"]["include_neighbours"]:
        w,s,e,n = bounds
        clip = ogr.CreateGeometryFromWkt(f"POLYGON (({w} {s},{e} {s},{e} {n},{w} {n},{w} {s}))")
        lyr.SetSpatialFilter(clip)
        for other in lyr:
            if other.GetFID()==p["fid"]:
                continue
            cut = other.GetGeometryRef().Boundary().Intersection(clip)
            for line in lines(cut):
                neighbours.append(dict(kg=other["KG"],gnr=other["GNR"],fid=other.GetFID(),
                                       xyz_mm=split_line(line,terrain).tolist()))
    write(OUT/"boundaries.json",dict(source=p["path"],fid=p["fid"],attributes=f.items(),
          epsg=31254, snapshot=SITE["snapshot_dates"], projected_en_m=ring.tolist(),
          planar_xy_mm=((ring-ORIGIN[:2])*1000).tolist(), draped_xyz_mm=draped.tolist(),
          status="Grundsteuerkataster", neighbours=neighbours))


def main():
    check_config()
    bounds = request()
    ground,surface,photo = map(source,("dgm","dom","dop"))
    require(ground.GetGeoTransform()==surface.GetGeoTransform(), "Misaligned elevations")
    win,mesh = window(ground,bounds,True)
    for ds in (ground,surface):
        window(ds,bounds,True,MODEL["mesh"]["halo_cells"])
    window(photo,mesh,False)
    (OUT/"diagnostics").mkdir(parents=True,exist_ok=True)
    rgb = crop(photo,mesh)
    terrain,z = layer("dgm",ground,"terrain",bounds,rgb)
    dom,h = layer("dom",surface,"surface",bounds,rgb)
    diff = h-z
    ds = gdal.GetDriverByName("GTiff").Create(str(OUT/"dom_minus_dgm.tif"),win[2],win[3],
                                              1,gdal.GDT_Float32,options=["COMPRESS=DEFLATE"])
    ds.SetSpatialRef(ground.GetSpatialRef())
    step = terrain["spacing_m"]
    ds.SetGeoTransform((mesh[0]-step/2,step,0,mesh[3]+step/2,0,-step))
    band = ds.GetRasterBand(1)
    band.SetNoDataValue(-9999)
    band.SetUnitType("m")
    band.WriteArray(np.where(np.isfinite(diff),diff,-9999))
    from matplotlib import colormaps, colors
    norm = colors.TwoSlopeNorm(vmin=-.25,vcenter=0,vmax=20)
    Image.fromarray(colormaps["coolwarm"](norm(diff),bytes=True)[:,:,:3]).save(OUT/"difference_rgb.png")
    boundaries(bounds)
    write(OUT/"terrain_metadata.json", dict(terrain=terrain,surface=dom,photo=rgb,
          model=MODEL,vertical=SITE["elevation_reference"],parcel=SITE["parcel"],
          years={k:v["year_label"] for k,v in read(ROOT/SITE["raster_inventory"]).items()}))
    print("Preprocessed",terrain["vertices"],"ground vertices and",terrain["triangles"],"triangles")


if __name__=="__main__":
    main()
