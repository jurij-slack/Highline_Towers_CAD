"""Property access and schematic metric geometry. No GUI or FreeCAD imports."""
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent / "geodata/scripts"))
import site_coordinates as site

FRAME = dict(frame="geodata/model_config.json", epsg=site.SITE["common_projected_epsg"],
             origin_m=site.ORIGIN.tolist(), units="mm", rotation_units="deg")
PARCEL = site.SITE["parcel"]
SITE_ID = f"KG{PARCEL['kg']}_GNR{PARCEL['gnr']}"


class Property:
    def __init__(self):
        self.terrain = site.Terrain()
        self.boundaries = site.read(site.OUT / "boundaries.json")
        self.ring = np.array(self.boundaries["planar_xy_mm"])
        if (not np.array_equal(self.terrain.origin, site.ORIGIN)
                or self.boundaries["fid"] != PARCEL["fid"]
                or self.boundaries["epsg"] != FRAME["epsg"]
                or FRAME["epsg"] != 31254 or site.SITE["cad_mm_per_m"] != 1000):
            raise ValueError("Phase 2 property and site frame disagree")

    def contains(self, xy):
        # The Phase 2 parcel is a convex quadrilateral. Include the boundary.
        dx, dy = np.diff(self.ring, axis=0).T
        x, y = (xy - self.ring[:-1]).T
        side = dx*y - dy*x
        return (side >= -1e-5).all() or (side <= 1e-5).all()

    def photo(self):
        from osgeo import gdal
        gdal.UseExceptions()
        gdal.SetConfigOption("GDAL_PAM_ENABLED", "NO")
        ds = gdal.Open(str(site.OUT / "orthophoto.tif"), gdal.GA_ReadOnly)
        gt = ds.GetGeoTransform()
        if (ds.GetSpatialRef().GetAuthorityCode(None) != str(FRAME["epsg"])
                or gt[1] <= 0 or gt[5] >= 0 or gt[2] or gt[4] or ds.RasterCount != 3):
            raise ValueError("Expected north-up Phase 2 RGB GeoTIFF")
        edges = [gdal.ApplyGeoTransform(gt, i, j) for i, j in
                 [(0, 0), (ds.RasterXSize, ds.RasterYSize)]]
        (w, n, _), (e, s, _) = site.to_local([[*en, 0] for en in edges]) / 1000
        return ds.ReadAsArray().transpose(1, 2, 0), (w, e, s, n)


def rotate(x, y, degrees):
    angle = math.radians(degrees)
    c, s = math.cos(angle), math.sin(angle)
    return c*x - s*y, s*x + c*y


def tower_to_site(local, base, degrees):
    """XYZ mm. Unknown Z never prevents a horizontal calculation."""
    x, y = rotate(*local[:2], degrees)
    return (base[0]+x, base[1]+y, None if base[2] is None else base[2]+local[2])


def site_to_tower(point, base, degrees):
    xy = rotate(point[0]-base[0], point[1]-base[1], -degrees)
    return (*xy, None if None in (point[2], base[2]) else point[2]-base[2])


def segment(start, end):
    """Directed segment. Grid azimuth clockwise from +Y, signed rise from start."""
    result = dict(start_mm=start, end_mm=end, horizontal_mm=None, straight_mm=None,
                  dz_mm=None, azimuth_deg=None, inclination_deg=None)
    if start is None or end is None:
        return result
    dx, dy = end[0]-start[0], end[1]-start[1]
    run = math.hypot(dx, dy)
    result["horizontal_mm"] = run
    if run:
        result["azimuth_deg"] = math.degrees(math.atan2(dx, dy)) % 360
    if None not in (start[2], end[2]):
        dz = end[2]-start[2]
        result.update(dz_mm=dz, straight_mm=math.hypot(run, dz))
        if run or dz:
            result["inclination_deg"] = math.degrees(math.atan2(dz, run))
    return result
