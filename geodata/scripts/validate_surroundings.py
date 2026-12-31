"""Geographic validation, diagnostic maps and staged publication for Phase 4."""
import fcntl
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from osgeo import ogr
from site_coordinates import (CAD, ROOT, OUT, Terrain, read, require, write,
                              to_geographic, to_local)
from inspect_surroundings import CONFIG, PHASE, inspect, digest, box, transform
from prepare_surroundings import prepare, footprint, geom
from prepare_terrain import source, lines, window
import validate_site_model as phase2


def validate(folder,data):
    ds = ogr.Open(str(ROOT/data["source"]),0)
    t = Terrain()
    coords = []
    for r in data["objects"]:
        if r["status"]=="excluded":
            continue
        if r["geometry_source"]=="municipal_survey" and "fid" in r:
            feature = ds.GetLayerByName(r["layer"]).GetFeature(r["fid"])
            g = feature.GetGeometryRef().Clone()
            ct = transform(ds.GetLayerByName(r["layer"]).GetSpatialRef())
            if ct:
                g.Transform(ct)
            require(g.Equals(geom(r)) and feature.items()==r["attributes"],"Source mismatch "+r["id"])
        if r["status"]=="unresolved":
            continue
        if r["kind"]=="building":
            g = geom(r)
            require(footprint(g)["area_m2"]==r["area_m2"] and r["height_m"]>0,"Building geometry")
            if r["height_source"]=="raster_estimate":
                require(abs(r["roof_m"]-r["samples"]["dom"]["median"])<1e-8,"Roof estimate")
            for part in g:
                coords.extend([x,y,r["base_m"]] for x,y in part.GetGeometryRef(0).GetPoints())
        elif "paths_mm" in r:
            for path in r["paths_mm"]:
                xyz = np.asarray(path)
                mid = (xyz[1:]+xyz[:-1])/2
                require(np.max(abs(t.local(mid[:,:2])-mid[:,2]))<.001,"Drape between vertices")
                coords.extend(to_geographic(xyz))
        else:
            xy = r["geometry"]["coordinates"]
            require(abs(t.geographic(xy)-r["base_m"])<1e-8,"Ground mismatch")
            coords.append([*xy,r["base_m"]])
    residual = float(np.max(abs(to_geographic(to_local(coords))-coords))) if coords else 0
    require(residual<1e-8,"Coordinate round trip")
    meta = read(OUT/"terrain_metadata.json")
    checks = dict(terrain=phase2.check_mesh("terrain","dgm",meta),surface=phase2.check_mesh("surface","dom",meta),
                  boundary=phase2.check_boundary(),orthophoto=phase2.check_photo(meta),difference=phase2.check_diff())
    require(checks==read(OUT/"geometry_validation.json"),"Phase 2 reference changed")
    result = dict(phase2=checks,vertices_checked=len(coords),roundtrip_m=residual,
                  positive_ATT2_minus_ground_m=data["ATT2_positive_minus_DGM_m"])
    write(folder/"geographic_validation.json",result)
    return result


PALETTE = {"building":("#fe9f58","Building"),"tree":("#8afa6a","Tree"),"canopy":("#66ebba","Canopy"),
           "fence":("#ff7aa1","Fence"),"wall":("#fff0aa","Wall edge?"),
           "pole":("#e195ff","Light?"),"margin":("#62d9fc","Surface edge?"),"obstacle":("#c7bfff","Other")}


def diagnostics(folder,data):
    out = folder/"diagnostics"
    out.mkdir(exist_ok=True)
    t = Terrain()
    mesh = [t.w,t.s,t.e,t.n]
    terrain = [t.w-.25,t.e+.25,t.s-.25,t.n+.25]
    photo = source("dop")
    win,(w,s,e,n) = window(photo,[t.w,t.s-6,t.e+25,min(t.n+5,photo.GetGeoTransform()[3])],False)
    rgb = np.moveaxis(photo.ReadAsArray(*win),0,-1)
    boundary = np.asarray(read(OUT/"boundaries.json")["projected_en_m"])
    for name,title,kinds in [
        ("footprints","Buildings and available survey outlines",["building"]),
        ("access","Surfaced edges and sports grounds",["margin"]),
        ("canopies","Trees and grouped canopy estimates",["tree","canopy"]),
        ("linear","Fences, possible walls and lights",["wall","fence","pole"]),
        ("heights","Survey over DOM − DGM",list(PALETTE)),
        ("overview","Reconstructed surroundings",list(PALETTE))]:
        fig,ax = plt.subplots(figsize=(9,11),layout="constrained")
        if name=="heights":
            im=ax.imshow(Terrain(OUT/"surface.npz").z-t.z,extent=terrain,cmap="magma",vmin=0,vmax=18)
            fig.colorbar(im,ax=ax,shrink=.55,label="Above DGM (m)  ·  2020")
        else:
            ax.imshow((rgb*.76).astype(np.uint8),extent=[w,e,s,n])
        ax.plot(*boundary.T,color="#ffdc40",lw=1.5)
        for r in data["objects"]:
            k = r["kind"]
            if k not in kinds or r["status"]=="excluded":
                continue
            unresolved = r["status"]=="unresolved"
            if unresolved and name=="overview":
                continue
            color = "white" if unresolved else PALETTE[k][0]
            g = geom(r)
            if k=="building" or "paths_mm" in r:
                for p in lines(g.Boundary() if k=="building" else g):
                    ax.plot(*p.T,color=color,ls="--" if unresolved else "-",lw=1.5 if k=="building" else .85)
                if name=="footprints":
                    c = g.Centroid()
                    ax.text(c.GetX(),c.GetY(),str(r["fid"]),ha="center",va="center",size=8,
                            color="white",bbox=dict(facecolor="#102535",alpha=.85,pad=2,edgecolor="none"))
            else:
                x,y = g.GetX(),g.GetY()
                if "diameter_m" in r:
                    ax.add_patch(plt.Circle((x,y),r["diameter_m"]/2,fill=False,color=color,lw=1.3))
                ax.scatter(x,y,c=color,s=19,marker="x" if unresolved or k=="pole" else ".")
        if name=="footprints":
            mesh_outline = box(mesh)
            ax.plot(*np.array(mesh_outline.GetGeometryRef(0).GetPoints()).T,color="white",ls=":",lw=1)
            ax.set(xlim=(w,e),ylim=(s,n))
        else:
            ax.set(xlim=(t.w,t.e),ylim=(t.s,t.n))
        handles = [Line2D([],[],color=PALETTE[k][0],lw=3,label=PALETTE[k][1]) for k in kinds]
        handles.append(Line2D([],[],color="#ffdc40",lw=3,label="1824"))
        if name in ("footprints","canopies","heights"):
            handles.append(Line2D([],[],color="white",ls="--",label="Unresolved"))
        ax.legend(handles=handles,ncol=4,loc="lower center",bbox_to_anchor=(.5,1.005),
                  facecolor="#132839",labelcolor="white",framealpha=1,fontsize=8)
        ax.ticklabel_format(useOffset=False,style="plain")
        ax.set(aspect="equal",xlabel="Easting (m)    /    EPSG:31254",ylabel="Northing (m)")
        fig.suptitle("Hötting   ·   "+title,fontsize=15,fontweight="bold",color="#14334b")
        fig.supxlabel("Stadt Innsbruck  ·  Land Tirol  ·  BEV     /     CC BY     /     Provisional geometry",fontsize=9)
        fig.savefig(out/(name+".png"),dpi=155)
        plt.close(fig)


def run_cad(folder,stage):
    data = read(folder/"resolved_surroundings.json")
    require(digest(CONFIG)==data["config_sha256"] and digest(CAD)==data["property_sha256"],
            "Stale inputs, rerun prepare")
    subprocess.run([os.environ.get("CONDA_EXE") or "conda","run","-n","freecad_env","--no-capture-output",
                    "python","-Bu",ROOT/"scripts/generate_surroundings.py",folder,stage],check=True,timeout=240,
                   env=dict(os.environ,QT_QPA_PLATFORM="offscreen",LIBGL_ALWAYS_SOFTWARE="1",XDG_CACHE_HOME=str(stage)))
    result = read(folder/"validation_results.json")
    require(len(result["documents"])==2 and all(r["reopened"] and r["context"]["counts"]==data["counts"]
            for r in result["documents"]),"Failed CAD checks")
    result["geographic"]=read(folder/"geographic_validation.json")
    write(folder/"validation_results.json",result)
    return [stage/r["file"] for r in result["documents"]]


def publish(pairs,backup):
    """Rename on one filesystem and roll back earlier replacements on publication error."""
    moved = []
    try:
        for src,target in pairs:
            require(not target.is_symlink(),"Refuse symlink "+str(target))
            prior = backup/target.name if target.exists() else None
            if prior:
                target.rename(prior)
            moved.append((src,target,prior))
            src.rename(target)
    except BaseException:
        for src,target,prior in reversed(moved):
            if target.exists():
                target.rename(src)
            if prior:
                prior.rename(target)
        raise


def main(mode):
    require(mode in ("inspect","prepare","validate","cad","all"),"Use inspect, prepare, validate, cad or all")
    debug = ROOT/"processed/phase4_debug"
    if mode=="inspect":
        inspect(debug,read(CONFIG))
        return
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        stage = Path(temp)
        folder = stage/"processed" if mode=="all" else debug
        before = {p:digest(p) for p in (CONFIG,CAD,ROOT/read(CONFIG)["source"])}
        data = prepare(folder) if mode in ("prepare","all") else read(folder/"resolved_surroundings.json")
        validate(folder,data)
        diagnostics(folder,data)
        print("Geography validated",folder)
        if mode in ("cad","all"):
            docs = run_cad(folder,stage)
            dest = CAD.parent if mode=="all" else debug
            pairs = [(doc,dest/doc.name) for doc in docs]
            if mode=="all":
                pairs.append((folder,PHASE))
            lock = os.open(dest,os.O_DIRECTORY)
            try:
                fcntl.flock(lock,fcntl.LOCK_EX)
                require(all(digest(p)==expected for p,expected in before.items()),"Inputs changed during build")
                backup = stage/"backup"
                backup.mkdir()
                publish(pairs,backup)
            finally:
                os.close(lock)
            for _,target in pairs:
                print(target)
            print("Report",(PHASE if mode=="all" else folder)/"validation_results.json")


if __name__=="__main__":
    main(sys.argv[1] if len(sys.argv)>1 else "all")
