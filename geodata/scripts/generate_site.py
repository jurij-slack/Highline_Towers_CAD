"""FreeCAD-only stage. All display data are stored inside the native document."""
import FreeCAD as App
import FreeCADGui as Gui
Gui.showMainWindow()

# FreeCAD startup can clear names in __main__. Import dependencies after GUI startup.
import FreeCAD as App
import FreeCADGui as Gui
import Mesh
from pivy import coin
import Part
import hashlib
import io
import tempfile
import zipfile
import os
import sys
import time
import numpy as np
from PIL import Image, ImageDraw
from site_coordinates import OUT, CAD, SITE, MODEL, ORIGIN, check_config, require, read, write

GROUPS = ("Site_Information","Terrain","Imagery","Cadastre","Surface_Reference",
          "Reference_Geometry","Installation")
LAYERS = dict(DGM_Ground_Mesh="ground", DOM_Surface_Mesh="surface",
              Orthophoto_Visualization="photo", Property_1824_Boundary="parcel",
              Boundary_Highlight="parcel", Surrounding_Parcel_Boundaries="neighbours",
              Planar_Outline="plan", Local_Origin="frame", Site_Coordinate_System="frame",
              Above_Ground_Height_Reference="difference")


def vectors(points):
    return [App.Vector(*p) for p in points.tolist()]


def field(obj, name, value, kind="String"):
    obj.addProperty("App::Property"+kind, name, "Site")
    setattr(obj,name,value)


def feature(group, name, kind="App::FeaturePython"):
    obj = group.Document.addObject(kind,name)
    obj.Label = name.replace("_"," ")
    group.addObject(obj)
    return obj


def information(doc, meta):
    p = SITE["parcel"]
    info = doc.Site_Information
    geo = feature(info,"Geographic_Metadata")
    field(geo,"ParcelNumber",p["gnr"])
    field(geo,"CadastralCommunity",p["kg"]+" "+p["name"])
    field(geo,"CadastralStatus","E / Grundsteuerkataster / planning only")
    field(geo,"ProjectedAreaM2",p["area_m2"],"Float")
    frame = feature(info,"Coordinate_Reference")
    field(frame,"EPSG",31254,"Integer")
    field(frame,"OriginMetres",App.Vector(*ORIGIN),"Vector")
    field(frame,"Axes","X east, Y north, Z up / arbitrary origin, no survey control")
    field(frame,"MillimetresPerMetre",1000,"Integer")
    field(frame,"VerticalReference","Provisional GHA EPSG 5778 from catalogue. Delivery unconfirmed.")
    src = feature(info,"Source_Information")
    for role in ("dgm","dom","dop"):
        field(src,role.upper(),SITE["rasters"][role]["path"])
    field(src,"CadastralSource",p["path"])
    field(src,"Snapshot",SITE["snapshot_dates"][0])
    field(src,"Attribution","Land Tirol / BEV / CC BY 4.0 / cropped, triangulated and draped")
    field(src,"Resolution","0.5 m ground and surface / 0.2 m RGB")
    field(src,"MeshBoundsWSEN",str(meta["terrain"]["bounds_m"])+" m")
    field(src,"RequestedWSEN",str(meta["terrain"]["requested_m"])+" m")


def coordinates(points):
    return ",\n".join(" ".join(f"{n:.10g}" for n in p) for p in points.tolist())


def inventor(obj, body, lift):
    field(obj,"DisplayLiftMm",float(lift),"Float")
    obj.Buffer = ("#Inventor V2.1 ascii\nSeparator {\nLightModel { model BASE_COLOR }\n"
                  f"Translation {{ translation 0 0 {lift} }}\n"+body+"\n}\n")


def textured(points, faces, uv, image):
    # Pad the texture in memory on its north/east sides for older Coin/OpenGL
    # drivers. Keep every original texel and scale UVs to the occupied rectangle.
    h,w,_ = image.shape
    pw,ph = 1<<(w-1).bit_length(),1<<(h-1).bit_length()
    padded = np.pad(image[::-1],((0,ph-h),(0,pw-w),(0,0)),mode="edge")
    pixels = padded.reshape(-1,3).astype(np.uint32) @ [65536,256,1]
    texels = " ".join("0x%06x"%v for v in pixels.tolist())
    coords = coordinates(uv*[w/pw,h/ph])
    indices = ",\n".join("%d,%d,%d,-1"%tuple(t) for t in faces.tolist())
    return f"""Texture2 {{ image {pw} {ph} 3 {texels} model DECAL wrapS CLAMP wrapT CLAMP }}
TextureCoordinate2 {{ point [ {coords} ] }}
Coordinate3 {{ point [ {coordinates(points)} ] }}
IndexedFaceSet {{ coordIndex [ {indices} ] }}"""


def line_display(obj, paths, color, width, lift):
    lengths = ",".join(str(len(path)) for path in paths)
    pts = coordinates(np.vstack(paths))
    inventor(obj,f"""BaseColor {{ rgb {color} }}
DrawStyle {{ lineWidth {width} }}
Coordinate3 {{ point [ {pts} ] }}
LineSet {{ numVertices [ {lengths} ] }}""",lift)


def build(meta, boundary):
    doc = App.newDocument("Property_1824")
    for name in GROUPS:
        group = doc.addObject("App::DocumentObjectGroup",name)
        group.Label = name.replace("_"," ")
    information(doc,meta)
    for name,group,key,color in [
        ("DGM_Ground_Mesh",doc.Terrain,"terrain",(0.58,0.72,0.61)),
        ("DOM_Surface_Mesh",doc.Surface_Reference,"surface",(0.58,0.72,0.84))]:
        with np.load(OUT/f"{key}.npz") as data:
            mesh = feature(group,name,"Mesh::Feature")
            mesh.Mesh = Mesh.Mesh((vectors(data["vertices_mm"]),list(map(tuple,data["faces"].tolist()))))
            mesh.ViewObject.ShapeColor = color
            mesh.ViewObject.DisplayMode = "Shaded"
            field(mesh,"SourceRaster",meta[key]["source"])
    with np.load(OUT/"terrain.npz") as ground:
        xyz,faces = ground["vertices_mm"],ground["faces"]
        obj = feature(doc.Imagery,"Orthophoto_Visualization","App::InventorObject")
        rgb = np.asarray(Image.open(OUT/"orthophoto.png"))
        inventor(obj,textured(xyz,faces,ground["uv"],rgb), MODEL["orthophoto"]["display_lift_mm"])
        obj = feature(doc.Surface_Reference,"Above_Ground_Height_Reference","App::InventorObject")
        rc = ground["source_rc"] - ground["window_xywh"][[1,0]]
        h,w = ground["height_m"].shape
        uv = (rc[:,::-1]+.5)/[w,h]
        uv[:,1] = 1-uv[:,1]
        inventor(obj,textured(xyz,faces,uv,np.asarray(Image.open(OUT/"difference_rgb.png"))),10)
        field(obj,"Legend","DOM minus DGM in m / see diagnostics/difference.png")
    wire = feature(doc.Cadastre,"Property_1824_Boundary","Part::Feature")
    pts = np.array(boundary["draped_xyz_mm"])
    wire.Shape = Part.makePolygon(vectors(pts))
    wire.ViewObject.LineColor = (1.,.75,.05)
    wire.ViewObject.LineWidth = 3.
    field(wire,"Status","81111 / 1824 / E / Grundsteuerkataster")
    highlight = feature(doc.Cadastre,"Boundary_Highlight","App::InventorObject")
    lift = MODEL["boundary"]["highlight_lift_mm"]
    line_display(highlight,[pts],"1 0.79 0.03",5,lift)
    planar = feature(doc.Cadastre,"Planar_Outline","Part::Feature")
    xy = np.array(boundary["planar_xy_mm"])
    planar.Shape = Part.makePolygon(vectors(np.column_stack((xy,np.zeros(len(xy))))))
    if boundary["neighbours"]:
        lines = feature(doc.Cadastre,"Surrounding_Parcel_Boundaries","App::InventorObject")
        line_display(lines,[item["xyz_mm"] for item in boundary["neighbours"]],"0.1 0.95 1",2,lift/2)
    origin = feature(doc.Reference_Geometry,"Local_Origin","Part::Feature")
    origin.Shape = Part.Vertex(0,0,0)
    axes = feature(doc.Reference_Geometry,"Site_Coordinate_System","Part::Feature")
    axes.Shape = Part.makeCompound([Part.makeLine(App.Vector(),App.Vector(*p)) for p in np.eye(3)*5000])
    axes.ViewObject.LineColorArray = [(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)]
    doc.recompute()
    for name,key in LAYERS.items():
        if doc.getObject(name):
            doc.getObject(name).Visibility = MODEL["visibility"][key]
    doc.recompute()
    view = Gui.activeDocument().activeView()
    view.setAnimationEnabled(False)
    view.viewTop()
    view.fitAll()
    return doc


def digest(obj):
    return hashlib.sha256(obj.Buffer.encode()).hexdigest()


def validate(doc,meta,boundary):
    for name in GROUPS:
        require(doc.getObject(name) is not None, "Missing group "+name)
    require(all(obj in doc.getObject(group).Group for group,obj in [
        ("Terrain",doc.DGM_Ground_Mesh), ("Imagery",doc.Orthophoto_Visualization),
        ("Cadastre",doc.Property_1824_Boundary), ("Surface_Reference",doc.DOM_Surface_Mesh)]),
        "Incorrect site hierarchy")
    require(not doc.Installation.Group and doc.Coordinate_Reference.EPSG==31254
            and list(doc.Coordinate_Reference.OriginMetres)==ORIGIN.tolist()
            and doc.Geographic_Metadata.ParcelNumber=="1824"
            and doc.Source_Information.Snapshot==SITE["snapshot_dates"][0], "Invalid metadata or installation")
    for name,key in LAYERS.items():
        if name=="Surrounding_Parcel_Boundaries" and not boundary["neighbours"]:
            continue
        obj = doc.getObject(name)
        require(obj is not None and obj.Visibility==MODEL["visibility"][key], "Visibility mismatch "+name)
        if hasattr(obj,"Buffer"):
            require(digest(obj)==meta["buffers"][name] and obj.ViewObject.RootNode.getNumChildren()>0,
                    "Embedded scene lost "+name)
    result = {}
    for key,obj in [("terrain",doc.DGM_Ground_Mesh),("surface",doc.DOM_Surface_Mesh)]:
        with np.load(OUT/f"{key}.npz") as data:
            m = obj.Mesh
            vertices,faces = m.Topology
            p = np.array([list(v) for v in vertices])
            err = float(np.max(np.abs(p-data["vertices_mm"])))
            require(err < .02 and np.array_equal(faces,data["faces"]), "Changed topology or points "+key)
            require(np.allclose(obj.Placement.toMatrix().A,App.Matrix().A), "Unexpected placement")
            bbox = m.BoundBox
            dims = [bbox.XLength,bbox.YLength,bbox.ZLength]
            np.testing.assert_allclose(dims,np.ptp(data["vertices_mm"],axis=0),rtol=0,atol=.02)
            result[key] = dict(max_error_mm=err,dimensions_mm=dims,vertices=len(p),triangles=len(faces))
    wire = doc.Property_1824_Boundary.Shape
    require(wire.isValid() and wire.isClosed(),"Invalid boundary")
    points = np.array([list(v.Point) for v in wire.OrderedVertexes])
    expected = np.array(boundary["draped_xyz_mm"])
    np.testing.assert_allclose(points,expected[:len(points)],atol=1.e-5,rtol=0)
    require(len(wire.Edges)==len(expected)-1,"Incorrect boundary segmentation")
    before = doc.DGM_Ground_Mesh.Visibility
    doc.Orthophoto_Visualization.Visibility = not doc.Orthophoto_Visualization.Visibility
    require(doc.DGM_Ground_Mesh.Visibility==before,"Photo toggled ground")
    doc.Orthophoto_Visualization.Visibility = MODEL["visibility"]["photo"]
    return result


def save_document(doc, meta, boundary):
    # Qt offscreen cannot paint the built-in GL thumbnail. Supply a registered
    # plan preview through the archive thumbnail entry before the reopen test.
    CAD.parent.mkdir(exist_ok=True)
    photo = Image.open(OUT/"orthophoto.png").convert("RGB")
    gt = meta["photo"]["transform"]
    ring = [((x-gt[0])/gt[1],(y-gt[3])/gt[5]) for x,y in boundary["projected_en_m"]]
    draw = ImageDraw.Draw(photo)
    draw.line(ring, fill="#192b3a", width=12)
    draw.line(ring, fill="#ffcf32", width=7)
    photo.thumbnail((256,256))
    thumb = Image.new("RGB",(256,256),"#eaf0f2")
    thumb.paste(photo,((256-photo.width)//2,(256-photo.height)//2))
    data = io.BytesIO()
    thumb.save(data,format="PNG")
    with tempfile.TemporaryDirectory(dir=CAD.parent) as tmp:
        filename = CAD.parent / tmp / CAD.name
        doc.saveAs(str(filename))
        App.closeDocument(doc.Name)
        native = filename.with_suffix(".zip")
        with zipfile.ZipFile(filename) as src, zipfile.ZipFile(native,"w") as dst:
            for item in src.infolist():
                if item.filename!="thumbnails/Thumbnail.png":
                    dst.writestr(item,src.read(item))
            dst.writestr("thumbnails/Thumbnail.png",data.getvalue())
            dst.comment = src.comment
        os.replace(native,CAD)


def main():
    check_config()
    meta = read(OUT/"terrain_metadata.json")
    require(meta["model"]==MODEL and meta["parcel"]==SITE["parcel"],"Rerun preparation after config changes")
    boundary = read(OUT/"boundaries.json")
    start = time.perf_counter()
    if sys.argv[1:] == ["--verify"]:
        meta["buffers"] = read(OUT/"buffers.json")
    else:
        doc = build(meta,boundary)
        meta["buffers"] = {o.Name:digest(o) for o in doc.Objects if hasattr(o,"Buffer")}
        save_document(doc,meta,boundary)
        write(OUT/"buffers.json",meta["buffers"])
    saved = time.perf_counter()
    doc = App.openDocument(str(CAD))
    doc.recompute()
    opened = time.perf_counter()
    result = validate(doc,meta,boundary)
    result.update(freecad=App.Version()[:3],reopened=True,objects=len(doc.Objects),
                  embedded_buffers=meta["buffers"],bytes=CAD.stat().st_size,
                  generation_s=None if sys.argv[1:] else saved-start,reopen_s=opened-saved)
    from site_views import capture
    result["views"] = capture(doc,meta)
    write(OUT/"cad_validation.json",result)
    # Leave the rendered document open for FreeCAD/Qt teardown at process exit.
    # Closing it while Coin owns live GL resources can crash this offscreen backend.
    print("Validated native site",CAD)


if __name__=="__main__":
    main()
