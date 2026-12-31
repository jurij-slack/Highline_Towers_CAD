"""Installation-independent site coordinates. Only NumPy is needed to read a mesh."""
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)
                          + "\n", encoding="utf-8")


SITE = read(ROOT / "site_config.json")
MODEL = read(ROOT / "model_config.json")
ORIGIN = np.array([MODEL["origin"][k+"_m"] for k in ("easting","northing","elevation")], float)
OUT = (ROOT / MODEL["outputs"]["processed"]).resolve()
CAD = (ROOT / MODEL["outputs"]["document"]).resolve()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_config():
    require(MODEL["schema_version"] == 1 and SITE["common_projected_epsg"] == 31254
            and SITE["cad_mm_per_m"] == 1000, "Expected schema 1 and EPSG:31254 in metres")
    p = SITE["parcel"]
    require((p["kg"], p["gnr"], p["epsg"], p["rstatus"]) == ("81111","1824",31254,"E"),
            "Unexpected parcel in site_config")
    require(np.isfinite(ORIGIN).all(), "Origin must be finite")
    require(OUT.is_relative_to(ROOT/"processed/phase2") and CAD.parent == ROOT/"cad"
            and CAD.suffix == ".FCStd", "Use dedicated processed/phase2 and cad outputs")
    m = MODEL["mesh"]
    require(m["spacing_m"] == 0.5 and m["diagonal"] == "NW-SE"
            and type(m["halo_cells"]) is int and m["halo_cells"] >= 0,
            "Expected native 0.5 m grid, NW-SE diagonal and nonnegative halo")
    require(MODEL["boundary"]["drape"] == "triangle_intersections"
            and MODEL["orthophoto"]["method"] == "embedded_inventor_uv"
            and MODEL["boundary"]["highlight_lift_mm"] > MODEL["orthophoto"]["display_lift_mm"] > 0,
            "Check display settings and positive highlight > photo lift")
    for item in [p, *(SITE["rasters"][k] for k in ("dgm","dom","dop"))]:
        path = ROOT/item["path"]
        require(path.is_file() and path.resolve().is_relative_to(ROOT/"raw"), f"Missing source {path}")


def to_local(enh, origin=ORIGIN):
    """E,N,H metres -> X,Y,Z millimetres. Input shape (...,3)."""
    return (np.asarray(enh, dtype=float) - origin) * 1000.


def to_geographic(xyz, origin=ORIGIN):
    """X,Y,Z millimetres -> projected E,N,H metres."""
    return np.asarray(xyz, dtype=float) / 1000. + origin


class Terrain:
    def __init__(self, path=OUT/"terrain.npz"):
        with np.load(path, allow_pickle=False) as data:
            self.z = data["height_m"]
            self.w, self.s, self.e, self.n = data["bounds_m"]
            self.origin = data["origin_m"]
            self.step = float(data["spacing_m"])

    def geographic(self, en):
        """Return H in metres. Reject points outside or in an invalid four-corner cell."""
        xy = np.asarray(en, dtype=float)
        require(xy.shape[-1:] == (2,), "Expected (...,2) coordinate pairs")
        x, y = xy[...,0], xy[...,1]
        r, c = (self.n-y)/self.step, (x-self.w)/self.step
        rows, cols = self.z.shape
        inside = (r >= 0) & (r <= rows-1) & (c >= 0) & (c <= cols-1)
        require(inside.all(), f"Outside terrain coverage: {xy[~inside][:3]}")
        i = np.minimum(r.astype(int), rows-2)
        j = np.minimum(c.astype(int), cols-2)
        v, u = r-i, c-j
        nw, ne = self.z[i,j], self.z[i,j+1]
        sw, se = self.z[i+1,j], self.z[i+1,j+1]
        require(np.isfinite([nw,ne,sw,se]).all(), "Invalid terrain cell (NoData)")
        return (nw*(1-np.maximum(u,v)) + ne*np.maximum(u-v,0)
                + sw*np.maximum(v-u,0) + se*np.minimum(u,v))

    def local(self, xy):
        """Return local Z in mm for local X,Y pairs in mm."""
        en = np.asarray(xy, dtype=float)/1000. + self.origin[:2]
        return (self.geographic(en)-self.origin[2])*1000.
