"""Optional regression and proximity report for the delivered existing_permarig pair."""
import hashlib
import zipfile
import numpy as np
from installation_geometry import ROOT, site


def boxes(r):
    """Axis-aligned local mm envelopes, split at draped path vertices."""
    height = r.get("height_m",r.get("display_height_m",0))*1000
    if "paths_mm" in r:
        pad = r.get("thickness_m",0)*500
        for path in r["paths_mm"]:
            p = np.asarray(path)
            yield (np.minimum(p[1:],p[:-1])-[pad,pad,0],
                   np.maximum(p[1:],p[:-1])+[pad,pad,height])
    elif r["kind"]=="building":
        for polygon in r["geometry"]["coordinates"]:
            p = site.to_local([[x,y,r["base_m"]] for x,y in polygon[0]])
            yield p.min(axis=0)[None,:],p.max(axis=0)[None,:]+[0,0,height]
    else:
        p = site.to_local([*r["geometry"]["coordinates"],r["base_m"]])[None,:]
        d = r.get("diameter_m",0)
        pad = np.array([r.get("width_m",d),r.get("depth_m",d),0])*500
        yield p-pad,p+pad+[0,0,height]


def proximity(plan,context):
    shapes = {}
    for r in context["objects"]:
        if r["status"] in ("excluded","unresolved") or r["kind"]=="margin":
            continue
        lo,hi = zip(*boxes(r))
        shapes[r["id"]] = (np.vstack(lo),np.vstack(hi),r["height_source"])
    def nearest(points):
        distances = []
        low = points.min(axis=0)-5000
        high = points.max(axis=0)+5000
        for uid,(a,b,source) in shapes.items():
            overlap = ((a<=high)&(b>=low)).all(axis=1)
            if not overlap.any():
                continue
            delta = np.maximum(0,np.maximum(a[overlap]-points[:,None],points[:,None]-b[overlap]))
            distance = np.linalg.norm(delta,axis=2).min()/1000
            if distance<=5:
                distances.append(dict(id=uid,box_distance_m=round(float(distance),3),height_source=source))
        return sorted(distances,key=lambda d:d["box_distance_m"])
    result = {k:nearest(np.array([p])) for k,p in plan["positions_mm"].items()}
    for key,line in plan["lines"].items():
        samples = int(np.ceil(line["straight_mm"]/250))+1
        result[key] = nearest(np.linspace(line["start_mm"],line["end_mm"],samples))
    return dict(method="Points and straight segments sampled at <=0.25 m against axis-aligned boxes. "
                "List within 5 m for review only. Unknown walls use base lines. Fence and pole display heights "
                "are assumptions. Excludes unresolved objects and surface edges. No physical clearance or safety inference.",
                nearby=result)


def main():
    before,after = "existing_permarig","existing_permarig_with_surroundings"
    first,second = [ROOT/"exports"/k for k in (before,after)]
    original,new = [site.read(p/"resolved_geometry.json") for p in (first,second)]
    check = site.read(second/"validation_results.json")
    context = site.read(site.ROOT/"processed/phase4/resolved_surroundings.json")
    reference = site.read(site.ROOT/"processed/phase4/validation_results.json")["documents"][1]
    site.require(check["surroundings"]==reference["context"] and check["site"]==reference["site"],
                 "Rebuild installation with current property")
    diffs = [k for k in original.keys()|new.keys() if original.get(k)!=new.get(k)]
    site.require(diffs==["sources"],"Resolved installation changed "+str(diffs))
    hashes = {}
    for name in ("structural_elements.csv","structural_nodes.csv"):
        site.require((first/name).read_bytes()==(second/name).read_bytes(),name+" changed")
        hashes[name] = hashlib.sha256((first/name).read_bytes()).hexdigest()
    with zipfile.ZipFile(ROOT/"cad"/(before+".FCStd")) as a, zipfile.ZipFile(ROOT/"cad"/(after+".FCStd")) as b:
        parts = [n for n in a.namelist() if n.endswith(".brp") and n!="Property_1824_Boundary.Shape.brp"]
        site.require(parts and all(a.read(n)==b.read(n) for n in parts),"Installation BRep changed")
    result = dict(byte_identical_installation_shapes=parts,identical_structure_sha256=hashes,
                  differing_plan_fields=diffs,context=check["surroundings"],**proximity(new,context))
    site.write(second/"context_check.json",result)
    print(len(parts),"identical installation shapes and matching structural CSVs",second/"context_check.json")


if __name__=="__main__":
    main()
