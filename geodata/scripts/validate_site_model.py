"""Cross-check Phase 2 products against raw windows with system GDAL and NumPy."""
import sys
import numpy as np
from PIL import Image
from osgeo import gdal, ogr
from site_coordinates import (OUT, SITE, MODEL, ROOT, ORIGIN, Terrain, read, require,
                              to_geographic, to_local, write, check_config)
from prepare_terrain import request, source


def close(a,b,tol=1.e-7):
    np.testing.assert_allclose(a,b,rtol=0,atol=tol)


def area(ring):
    a = ring-ring[0]
    return abs(np.sum(a[:-1,0]*a[1:,1] - a[1:,0]*a[:-1,1]))/2


def check_mesh(key,role,meta):
    ds = source(role)
    x0,s,_,y0,_,dy = ds.GetGeoTransform()
    with np.load(OUT/f"{key}.npz") as m:
        xyz,faces,rc = m["vertices_mm"],m["faces"],m["source_rc"]
        z = m["height_m"]
        win = m["window_xywh"].tolist()
        original = ds.GetRasterBand(1)
        raw = original.ReadAsArray(*win).astype(float)
        raw[original.GetMaskBand().ReadAsArray(*win)==0] = np.nan
        close(z,raw,0)
        np.testing.assert_array_equal(m["valid"],np.isfinite(raw))
        r,c = rc.T
        en = np.column_stack((x0+(c+.5)*s,y0+(r+.5)*dy))
        expected = np.column_stack((en,raw[r-win[1],c-win[0]]))
        close(to_geographic(xyz), expected)
        close(m["origin_m"],ORIGIN)
        close(m["requested_m"],request())
        close(m["bounds_m"],meta[key]["bounds_m"])
        w,b,e,n = m["bounds_m"]
        gap = (np.array(request())-[w,b,e,n])*[1,1,-1,-1]
        require(np.all((gap>=0)&(gap<s)),"Mesh does not minimally enclose request")
        close([w,n,e,b],[x0+(win[0]+.5)*s,y0+(win[1]+.5)*dy,
                         x0+(win[0]+win[2]-.5)*s,y0+(win[1]+win[3]-.5)*dy])
        require(len(np.unique(rc,axis=0))==len(xyz),"Duplicate vertices")
        require(faces.min()>=0 and faces.max()<len(xyz) and len(np.unique(faces))==len(xyz),
                "Invalid or unused vertex")
        ok = np.isfinite(raw)
        complete = ok[:-1,:-1]&ok[1:,:-1]&ok[:-1,1:]&ok[1:,1:]
        np.testing.assert_array_equal(m["complete_cells"],complete)
        anchors = np.argwhere(complete)+[win[1],win[0]]
        offsets = np.array([[[0,0],[1,0],[1,1]],[[0,0],[1,1],[0,1]]])
        np.testing.assert_array_equal(rc[faces].reshape(-1,2,3,2),anchors[:,None,None,:]+offsets)
        tri = xyz[faces]
        cross = np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
        close(cross[:,2],(s*1000)**2)
        err = float(np.max(np.abs(to_local(expected)-xyz)))
        result = dict(vertices=len(xyz),triangles=len(faces),sample_max_error_mm=err,
                      min_normal_z=float((cross[:,2]/np.linalg.norm(cross,axis=1)).min()),
                      dimensions_m=(np.ptp(xyz,axis=0)/1000).tolist(),
                      elevation_m=[expected[:,2].min(),expected[:,2].max()])
        if key=="terrain":
            # Independent points inside every face. All weights are asymmetric.
            points = np.einsum("ijk,j->ik",tri,[.21,.36,.43])
            sampler = Terrain()
            error = float(np.abs(sampler.local(points[:,:2])-points[:,2]).max())
            require(error<.001,"Interpolation inconsistent with generated triangles")
            result["interpolation_max_error_mm"] = error
            result["round_trip_max_error_mm"] = float(np.abs(to_local(to_geographic(points))-points).max())
            require(result["round_trip_max_error_mm"]<.001,"Round trip failed")
        return result


def check_boundary():
    bd = read(OUT/"boundaries.json")
    ds = ogr.Open(str(ROOT/SITE["parcel"]["path"]),0)
    layer = ds.GetLayer()
    layer.SetAttributeFilter("KG = '81111' AND GNR = '1824'")
    require(layer.GetFeatureCount()==1,"Unresolved parcel")
    record = layer.GetNextFeature()
    g = record.GetGeometryRef()
    require(record.items()==bd["attributes"] and bd["fid"]==record.GetFID(),"Attribute mismatch")
    original = np.array(g.GetGeometryRef(0).GetPoints())[:,:2]
    close(original,bd["projected_en_m"],0)
    close(original,np.array(bd["planar_xy_mm"])/1000.+ORIGIN[:2])
    xyz = np.array(bd["draped_xyz_mm"])
    close(xyz[0],xyz[-1])
    en = to_geographic(xyz)[:,:2]
    close(area(en),g.GetArea(),1.e-6)
    # Every dense point must lie on an original segment, with each corner present.
    distance = np.full(len(en),np.inf)
    for a,b in zip(original,original[1:]):
        ab = b-a
        t = np.clip((en-a)@ab/(ab@ab),0,1)
        distance = np.minimum(distance,np.linalg.norm(en-a-t[:,None]*ab,axis=1))
        require(np.min(np.linalg.norm(en-a,axis=1))<1.e-8,"Missing source corner")
    require(distance.max()<1.e-8,"Boundary XY changed")
    samples = np.vstack([xyz,*[xyz[:-1]*(1-f)+xyz[1:]*f for f in (.25,.5,.75)]])
    residual = float(np.max(np.abs(Terrain().local(samples[:,:2])-samples[:,2])))
    require(residual < .001,"Draped segments leave the ground mesh")
    return dict(segments=len(xyz)-1,area_m2=area(en),max_xy_error_m=float(distance.max()),
                max_z_error_mm=residual,neighbour_parts=len(bd["neighbours"]))


def check_photo(meta):
    img = gdal.Open(str(OUT/"orthophoto.tif"))
    src = source("dop")
    win = meta["photo"]["window_xywh"]
    gt = src.GetGeoTransform()
    ox,oy = gdal.ApplyGeoTransform(gt,*win[:2])
    close(img.GetGeoTransform(),[ox,.2,0,oy,0,-.2])
    require(img.GetSpatialRef().GetAuthorityCode(None)=="31254","Photo CRS lost")
    rgb = src.ReadAsArray(*win)
    np.testing.assert_array_equal(img.ReadAsArray(),rgb)
    np.testing.assert_array_equal(np.asarray(Image.open(OUT/"orthophoto.png")),rgb.transpose(1,2,0))
    with np.load(OUT/"terrain.npz") as grid:
        en = to_geographic(grid["vertices_mm"])[:,:2]
        uv = grid["uv"]
        projected = (uv-[0,1])*[img.RasterXSize*.2,img.RasterYSize*.2]+[ox,oy]
        close(projected,en,1.e-8)
        return dict(width=img.RasterXSize,height=img.RasterYSize,
                    max_uv_registration_m=float(np.max(np.abs(projected-en))))


def check_diff():
    ds = gdal.Open(str(OUT/"dom_minus_dgm.tif"))
    with np.load(OUT/"terrain.npz") as a, np.load(OUT/"surface.npz") as b:
        for key in ["bounds_m","window_xywh","source_transform","spacing_m"]:
            close(a[key],b[key])
        delta = b["height_m"]-a["height_m"]
        w,_,_,n = a["bounds_m"]
        close(ds.GetGeoTransform(),[w-.25,.5,0,n+.25,0,-.5])
        require(ds.GetSpatialRef().GetAuthorityCode(None)=="31254","Difference CRS lost")
        close(ds.ReadAsArray(),np.where(np.isfinite(delta),delta,-9999),1.e-6)
        return dict(negative_cells=int((delta<0).sum()),range_m=[np.nanmin(delta),np.nanmax(delta)])


def diagnostics(meta):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.tri import Triangulation
    bd = np.array(read(OUT/"boundaries.json")["draped_xyz_mm"])
    outline = to_geographic(bd)[:,:2]
    w,s,e,n = meta["photo"]["bounds_m"]
    photo = Image.open(OUT/"orthophoto.png")
    with np.load(OUT/"terrain.npz") as m:
        vertices = to_geographic(m["vertices_mm"])
        faces = m["faces"]
    for name in ("registration","difference"):
        fig,ax = plt.subplots(figsize=(8,10),layout="constrained",facecolor="#fbfaf6")
        if name=="registration":
            ax.imshow(photo,extent=[w,e,s,n],origin="upper")
            tri = Triangulation(*vertices[:,:2].T,triangles=faces)
            contours = ax.tricontour(tri,vertices[:,2],levels=np.arange(576,580,.2),
                                     colors="cyan",linewidths=.65)
            ax.clabel(contours,fmt="%.1f",fontsize=8)
            title = "2025 orthophoto  /  2020 ground contours every 0.2 m"
        else:
            ds = gdal.Open(str(OUT/"dom_minus_dgm.tif"))
            west,south,east,north = meta["terrain"]["bounds_m"]
            im = ax.imshow(np.ma.masked_equal(ds.ReadAsArray(),-9999),
                           extent=[west-.25,east+.25,south-.25,north+.25],
                           cmap="coolwarm",norm=TwoSlopeNorm(0,-.25,20),interpolation="nearest")
            fig.colorbar(im,ax=ax,label="Surface minus ground (m)",shrink=.8,
                         ticks=[-.25,-.2,-.15,-.1,-.05,0,5,10,15,20],extend="both")
            title = "2020 surface minus ground  /  signed heights"
        ax.plot(*outline.T,color="#192b3a",lw=3.5)
        ax.plot(*outline.T,color="#ffcf32",lw=2)
        ax.set(aspect="equal",title=title,xlabel="Easting (m)    •    EPSG:31254",ylabel="Northing (m)")
        ax.ticklabel_format(useOffset=False,style="plain")
        fig.suptitle("Hötting    /    KG 81111    /    GST 1824",fontweight="bold",color="#134844")
        fig.supxlabel("Land Tirol  /  BEV   •   CC BY 4.0   •   GIS planning reference",fontsize=9)
        fig.savefig(OUT/"diagnostics"/(name+".png"),dpi=165)
        plt.close(fig)


def main():
    check_config()
    meta = read(OUT/"terrain_metadata.json")
    require(meta["model"]==MODEL,"Stale modelling configuration")
    if sys.argv[1:]==["--report"]:
        results = read(OUT/"geometry_validation.json")
        results["cad"] = read(OUT/"cad_validation.json")
        results["preservation"] = read(OUT/"preservation.json")
        diagnostics(meta)
        write(OUT/"validation_results.json",results)
        print("Wrote validation_results.json and diagnostic overlays")
    else:
        results = dict(terrain=check_mesh("terrain","dgm",meta),surface=check_mesh("surface","dom",meta),
                       boundary=check_boundary(),orthophoto=check_photo(meta),difference=check_diff())
        write(OUT/"geometry_validation.json",results)
        print("Validated source windows, triangulation, elevations, UVs and parcel drape")


if __name__=="__main__":
    main()
