"""Common FreeCAD construction and reopened checks. No GIS libraries or installation data."""
import json
import math
import hashlib

import FreeCAD as App
import Part
import Mesh
import numpy as np

from site_coordinates import require, to_local, ORIGIN

V = App.Vector
GROUPS = ["Buildings","Vegetation","Trees","Vegetation_Areas","Fences_and_Walls",
          "Roads_and_Paths","Sports_Infrastructure","Other_Obstacles"]
COLORS = dict(building=(.75,.75,.73),tree=(.31,.53,.30),canopy=(.39,.55,.33),
              margin=(.89,.81,.62),wall=(.54,.48,.41),fence=(.35,.42,.46),
              pole=(.27,.39,.50),obstacle=(.53,.39,.27))


def objects(data):
    require(data["origin_m"]==ORIGIN.tolist() and data["epsg"]==31254,"Frame mismatch")
    return {r["id"]:r for r in data["objects"] if r["status"] not in ("unresolved","excluded")}


def compound(items):
    return Part.makeCompound(items) if len(items)>1 else items[0]


def polygons(r):
    g = r["geometry"]
    coords = g["coordinates"]
    for part in coords if g["type"]=="MultiPolygon" else [coords]:
        yield [to_local([[x,y,r["base_m"]] for x,y in ring]) for ring in part]


def building(r):
    solids = []
    height = r["height_m"]*1000
    for polygon in polygons(r):
        wires = [Part.makePolygon([V(*p) for p in ring]) for ring in polygon]
        shape = Part.makeFace(wires,"Part::FaceMakerBullseye").extrude(V(0,0,height))
        if r["roof_type"]=="gabled":
            # Clip a full extrusion with a roof prism in the specified ridge frame.
            az = math.radians(r["ridge_deg"])
            u = np.array([math.cos(az),math.sin(az),0])
            v = np.array([-u[1],u[0],0])
            a,b = polygon[0]@u,polygon[0]@v
            low,high = b.min(),b.max()
            slope = (height-r["eaves_height_m"]*1000)*2/(high-low)
            section = [(low-1,-1),(high+1,-1),(high+1,height-slope*((high-low)/2+1)),
                       ((low+high)/2,height),(low-1,height-slope*((high-low)/2+1)),(low-1,-1)]
            wire = Part.makePolygon([V(*(u*(a.min()-1)+v*y+[0,0,polygon[0][0,2]+z])) for y,z in section])
            shape = shape.common(Part.Face(wire).extrude(V(*(u*(np.ptp(a)+2)))))
        solids.append(shape)
    return compound(solids)


def display_paths(r):
    paths = []
    for path in r["paths_mm"]:
        paths.append(path)
        if "display_height_m" in r:
            top = np.array(path)+[0,0,r["display_height_m"]*1000]
            paths.extend([top,[path[0],top[0]],[path[-1],top[-1]]])
    return paths


def line_shape(r):
    shapes = []
    h = r.get("height_m",r.get("display_height_m",0))*1000
    for path in r["paths_mm"]:
        points = [V(*p) for p in path]
        if "thickness_m" in r:
            for a,b in zip(points,points[1:]):
                normal = V(-(b-a).y,(b-a).x,0).normalize()*(r["thickness_m"]*500)
                face = Part.Face(Part.makePolygon([a-normal,b-normal,b+normal,a+normal,a-normal]))
                shapes.append(face.extrude(V(0,0,h)))
        else:
            shapes.append(Part.makePolygon(points))
            if h:
                raised = [p+V(0,0,h) for p in points]
                shapes.append(Part.makePolygon(raised))
                shapes.extend(Part.makeLine(points[i],raised[i]) for i in (0,-1))
    return compound(shapes)


def point_shape(r):
    x,y,z = to_local([*r["geometry"]["coordinates"],r["base_m"]])
    base = V(x,y,z)
    h = r.get("height_m",r.get("display_height_m",0))*1000
    d = r.get("diameter_m",0)*1000
    if r["kind"]=="obstacle":
        w,b = r["width_m"]*1000,r["depth_m"]*1000
        return Part.makeBox(w,b,h,V(x-w/2,y-b/2,z))
    if r["kind"]=="pole" and d:
        return Part.makeCylinder(d/2,h,base)
    return Part.makeLine(base,base+V(0,0,h))


def envelope(r):
    """Closed ellipsoid through the recorded ground point and estimated top."""
    x,y,z = to_local([*r["geometry"]["coordinates"],r["base_m"]])
    a,b = r["diameter_m"]*500,r["height_m"]*500
    around,steps = 32,16
    vertices = [V(x,y,z)]
    for i in range(1,steps):
        angle = math.pi*i/steps
        radius = a*math.sin(angle)
        for j in range(around):
            lon = 2*math.pi*j/around
            vertices.append(V(x+radius*math.cos(lon),y+radius*math.sin(lon),z+b*(1-math.cos(angle))))
    top = len(vertices)
    vertices.append(V(x,y,z+2*b))
    faces = []
    for j in range(around):
        p,q = 1+j,1+(j+1)%around
        faces.append((0,q,p))
        for _ in range(steps-2):
            faces.extend([(p,q,p+around),(q,q+around,p+around)])
            p,q = p+around,q+around
        faces.append((p,q,top))
    return Mesh.Mesh((vertices,faces))


def metadata(r):
    return dict(ContextId=r["id"],Classification=r["kind"],ReconstructionStatus=r["status"],
                GeometrySource=r["geometry_source"],SourceFeature=f'{r["layer"]} #{r["fid"]}' if "fid" in r else r["id"],
                HeightSource=r["height_source"],Confidence=r["confidence"],Notes=r.get("notes",""),
                ReferencePhotos=r.get("reference_photos",[]),SourceAttributes=json.dumps(r.get("attributes",{})),
                **{name:float(r[k]) for k,name in [("area_m2","FootprintAreaM2"),("base_m","BaseElevationM"),
                  ("height_m","HeightM"),("display_height_m","DisplayOnlyHeightM"),("diameter_m","DiameterM"),
                  ("ridge_deg","RidgeDeg"),("eaves_height_m","EavesHeightM"),("thickness_m","ThicknessM"),
                  ("width_m","WidthM"),("depth_m","DepthM")] if k in r},
                **({"RoofType":r["roof_type"]} if "roof_type" in r else {}))


def properties(obj,values):
    for key,v in values.items():
        kind = {str:"String",float:"Float",list:"StringList"}[type(v)]
        obj.addProperty("App::Property"+kind,key,"Context")
        setattr(obj,key,v)
        obj.setEditorMode(key,1)


def signature(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()


def populate(doc,data):
    def group(name,parent=None):
        obj = doc.addObject("App::DocumentObjectGroup",name)
        obj.Label = name.replace("_"," ")
        if parent:
            parent.addObject(obj)
        return obj
    top = group("Surroundings")
    properties(top,dict(ResolvedSha256=signature(data),Survey=data["source"],SourceCredit=data["attribution"],
                        Frame="EPSG:31254 ENH metres, local mm from "+str(ORIGIN.tolist()),
                        Scope="Provisional visualization. Heights derived from Land Tirol 2020 DGM/DOM unless specified."))
    groups = {}
    for name in GROUPS:
        groups[name]=group(name,groups["Vegetation"] if name in ("Trees","Vegetation_Areas") else top)
    for uid,r in objects(data).items():
        kind = r["kind"]
        overlay = kind in ("margin","wall","fence") and "height_m" not in r
        crown = kind in ("tree","canopy") and "diameter_m" in r
        feature = "App::InventorObject" if overlay else "Mesh::Feature" if crown else "Part::Feature"
        obj = doc.addObject(feature,"Context_"+uid)
        groups[r["group"]].addObject(obj)
        obj.Label = f'{kind.title()} · {uid} ' + " ".join(r.get("address_labels",[]))
        if "display_height_m" in r:
            obj.Label += " (display only)"
        properties(obj,metadata(r))
        obj.Visibility = r["visible"]
        if overlay:
            from generate_site import line_display
            line_display(obj, display_paths(r), " ".join(map(str,COLORS[kind])), 2, 15)
            continue
        if crown:
            obj.Mesh = envelope(r)
            obj.ViewObject.ShapeColor = COLORS[kind]
            obj.ViewObject.DisplayMode = "Shaded"
            continue
        shape = building(r) if kind=="building" else line_shape(r) if "paths_mm" in r else point_shape(r)
        obj.Shape = shape
        view = obj.ViewObject
        rgb = tuple(round(v*255)/255 for v in COLORS[kind])
        view.ShapeColor = view.LineColor = rgb
        view.LineWidth = 2. if kind in ("pole","fence") else 1.
        if shape.Solids:
            view.DisplayMode = "Shaded"
    for name in data["visualization"]["hidden_groups"]:
        groups[name].Visibility = False
    doc.recompute()


def validate_context(doc,data,toggle=False):
    expected = objects(data)
    require(doc.Surroundings.ResolvedSha256==signature(data),"Wrong surroundings snapshot")
    actual = {o.ContextId:o for o in doc.Objects if hasattr(o,"ContextId")}
    require(actual.keys()==expected.keys(),"Context object inventory")
    for key in GROUPS:
        group = doc.getObject(key)
        parent = doc.Vegetation if key in ("Trees","Vegetation_Areas") else doc.Surroundings
        require(group in parent.Group,"Missing group "+key)
    for uid,r in expected.items():
        o = actual[uid]
        require(o in doc.getObject(r["group"]).Group,uid+" wrong group")
        if not r["visible"]:
            require(not o.Visibility,uid+" unexpectedly visible")
        for key,v in metadata(r).items():
            require(getattr(o,key)==v,uid+" lost metadata "+key)
        if o.TypeId=="App::InventorObject":
            require(o.ViewObject.RootNode.getNumChildren()>0 and o.DisplayLiftMm==15,uid+" missing overlay")
            points = o.Buffer.split("point [")[1].split("]")[0].replace(","," ")
            xyz = np.fromstring(points,sep=" ").reshape(-1,3)
            require(np.max(abs(xyz-np.vstack(display_paths(r))))<.001,uid+" displaced drape")
            continue
        if o.TypeId=="Mesh::Feature":
            mesh = o.Mesh
            bb = mesh.BoundBox
            x,y,z = to_local([*r["geometry"]["coordinates"],r["base_m"]])
            d,h = r["diameter_m"]*1000,r["height_m"]*1000
            require(mesh.isSolid() and o.Placement.isIdentity() and mesh.Volume>0,uid+" invalid mesh")
            require(max(abs(bb.Center.x-x),abs(bb.Center.y-y),abs(bb.ZMin-z),
                        abs(bb.XLength-d),abs(bb.YLength-d),abs(bb.ZLength-h))<.03,uid+" displaced canopy")
            continue
        shape = o.Shape
        require(not shape.isNull() and shape.isValid(),uid+" invalid shape")
        if r["kind"]=="building":
            require(len(shape.Solids)==r["parts"] and shape.Volume>0,uid+" invalid solids")
            bb = shape.BoundBox
            z = (r["base_m"]-ORIGIN[2])*1000
            require(abs(bb.ZMin-z)<.001 and abs(bb.ZLength-r["height_m"]*1000)<.001,uid+" extrusion")
            if r["roof_type"]!="gabled":
                require(math.isclose(shape.Volume,r["area_m2"]*r["height_m"]*1e9,rel_tol=1e-7),uid+" footprint area")
            for part in polygons(r):
                for ring in part:
                    for p in ring[:-1]:
                        require(shape.distToShape(Part.Vertex(V(*p)))[0]<.001,uid+" displaced footprint")
        elif "paths_mm" in r:
            if "thickness_m" not in r:
                vertices = {tuple(round(c,4) for c in v.Point) for v in shape.Vertexes}
                require(all(tuple(round(c,4) for c in p) in vertices for path in r["paths_mm"] for p in path),
                        uid+" displaced wire")
        else:
            x,y,z = to_local([*r["geometry"]["coordinates"],r["base_m"]])
            h = r.get("height_m",r.get("display_height_m"))*1000
            probes = [(x,y,z),(x,y,z+h)]
            for p in probes:
                require(shape.distToShape(Part.Vertex(V(*p)))[0]<.001,uid+" displaced envelope")
    if toggle:
        visibility = {o.Name:o.Visibility for o in doc.Objects}
        for name in GROUPS:
            group = doc.getObject(name)
            state = group.Visibility
            group.Visibility = not state
            require(group.Visibility!=state,"Failed toggle "+name)
            group.Visibility = state
        # Group toggles can propagate to previously hidden children in FreeCAD.
        for o in doc.Objects:
            if o.Visibility != visibility[o.Name]:
                o.Visibility = visibility[o.Name]
    return dict(objects=len(actual),counts=data["counts"],validated_snapshot=signature(data))
