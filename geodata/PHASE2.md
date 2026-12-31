# Property 1824 · Phase 2 implementation and validation

Open [Property_1824.FCStd](cad/Property_1824.FCStd) in FreeCAD. The terrain, embedded aerial image and gold parcel outline appear in the initial top view. Use FreeCAD's top and axonometric view commands and fit the view after changing layers. The document is self-contained. The Installation group is empty.

This model supports planning and visualization. It has no surveyed tower or anchor coordinates, engineering certification or legally established boundary. The 2020 ground and surface models predate the 2025 orthophoto. The 2025-04-01 cadastral snapshot identifies KG 81111 Hötting, Grundstücksnummer `1824`, RSTATUS E (Grundsteuerkataster). See the [Phase 1 report](README.md) for the selection evidence, provenance, source licence records and limitations.

[Top](processed/phase2/diagnostics/top.png) · [Axonometric](processed/phase2/diagnostics/axonometric.png) · [Ground mesh](processed/phase2/diagnostics/ground.png) · [DOM](processed/phase2/diagnostics/surface.png) · [Tree](processed/phase2/diagnostics/tree.png) · [Registration overlay](processed/phase2/diagnostics/registration.png) · [Signed heights](processed/phase2/diagnostics/difference.png)

## Rebuild

From the repository root, run

```bash
bash geodata/scripts/generate_site.sh
```

The [entry point](scripts/generate_site.sh) records protected file hashes, runs the existing Phase 1 verifier, prepares the inputs, tests the numerical products, builds and reopens the native document, renders the GUI scene, compares the hashes and writes the [combined report](processed/phase2/validation_results.json). It stops on errors. A failed stage can leave older results on disk. Check the process exit status before using the report. Rebuilding replaces the configured generated document and named Phase 2 products. Save manual edits separately.

For debugging, append one of these arguments to the same command. Only the complete run performs the before/after preservation check.

| Argument | Work and prerequisites |
|---|---|
| `prepare` | Read [site_config.json](site_config.json), [model_config.json](model_config.json), Phase 1 inventory and raw sources. Generate raster and array products and boundary data. |
| `validate` | Run [unit tests](tests/test_phase2.py) and [geographic checks](scripts/validate_site_model.py) after preparation. |
| `cad` | Build, save, reopen, check and render the document from the prepared files. |
| `reopen` | Validate the existing file against the prepared geometry and saved scene hashes. Refresh the CAD check and views. Generation time is omitted. |
| `report` | Use existing successful validation and preservation results to regenerate the combined JSON and map diagnostics. |

**Environments.** System /usr/bin/python3 3.12.3 supplies GDAL/OGR 3.8.4, NumPy 1.26.4, Matplotlib 3.6.3 and Pillow. PyProj and SciPy are available. The grids already share a projection and require no coordinate reprojection or Delaunay triangulation. The shell uses Conda's freecad_env separately with Python 3.14.10, FreeCAD 26.3.0, FreeCADGui, Mesh, Part, NumPy 2.5.5, Pillow, PySide6 and Pivy/Coin 4.0.10. The Linux render check uses Mesa EGL and desktop OpenGL with software rendering. No packages were installed. The FCStd viewer needs neither GIS Python nor the preparation scripts.

## Geometry and coordinates

[site_coordinates.py](scripts/site_coordinates.py) reads the persistent model origin as metres. Easting, northing and elevation are always in that order. The horizontal projection is MGI / Austria GK West, EPSG:31254. X east, Y north and Z up form a right-handed frame. The arbitrary origin is independent of every installation and has no survey significance.

```text
O = (77700, 235850, 577) m
(X, Y, Z) mm = 1000 × ((E, N, H) m − O)
(E, N, H) m = O + (X, Y, Z) mm / 1000
```

The Land Tirol catalogue identifies Austrian Gebrauchshöhen (EPSG:5778). The specific GeoTIFF delivery lacks embedded vertical CRS and unit information. Elevations in metres remain provisional until the delivery and any field measurements are tied to the same reference.

The following example samples a terrain profile across the site. The coordinates are computational examples only.

```bash
PYTHONPATH=geodata/scripts /usr/bin/python3 -B - <<'PY'
from site_coordinates import Terrain, to_geographic, to_local
t = Terrain()
print(t.geographic([[77730., 235900.], [77731., 235900.]]))  # H in m
print(t.local([30000., 50000.]))                            # Z in mm
print(to_geographic(to_local([77730., 235900., 577.])))
PY
```

The transforms accept single triples or arrays ending in three components. Elevation queries accept XY pairs or arrays ending in two components. An out-of-bounds point or invalid cell raises ValueError for the batch. At internal cell edges the sampler selects the cell to the east or south, with the final row and column evaluated from inside. It conservatively rejects a selected incomplete cell even if a neighbour shares the queried edge.

### Native grids and mesh

[prepare_terrain.py](scripts/prepare_terrain.py) checks the source paths, raster projection and affine transforms against Phase 1. The schema 1 settings support an explicit west, south, east, north box or `extent.mode = "automatic"` for the whole-metre outward parcel envelope plus `automatic_margin_m`. The default 25 m margin reproduces the configured window. Bounds must contain the parcel. The mesh snaps outwards to native sample centres and the RGB crop to enclosing pixel edges. The loader rejects insufficient coverage, including the configured halo.

| Footprint | West | South | East | North |
|---|---:|---:|---:|---:|
| Requested and actual mesh (m) | 77717 | 235849 | 77815 | 235995 |
| One-cell read halo, outer centres (m) | 77716.5 | 235848.5 | 77815.5 | 235995.5 |
| RGB outer edges (m) | 77717 | 235849 | 77815 | 235995 |
| Difference raster outer edges (m) | 77716.75 | 235848.75 | 77815.25 | 235995.25 |

The one-cell halo reserves neighbouring samples and is removed before meshing. It adds no geometry. Local mesh X spans 17000–115000 mm and Y spans −1000–145000 mm. The mathematical origin lies west of the mesh.

The DGM and DOM use source window (column 434, row 10, width 197, height 293). Each sample comes from the source affine at (column + 0.5, row + 0.5). Processing uses float64. A cell needs four valid samples. Only referenced vertices are emitted. No smoothing, simplification, gap filling or resampling is applied. Every complete cell is split NW–SE with ordered triples (NW, SW, SE) and (NW, SE, NE). Both yield positive Z normals. The direction is fixed in configuration and checked on input.

In fractional column u increasing east and row v increasing south from NW, the interpolated elevation is

```text
H = (1 − max(u,v)) NW + max(u−v,0) NE + max(v−u,0) SW + min(u,v) SE
```

This evaluates the actual triangular planes. A bilinear saddle would give different results.

[terrain.npz](processed/phase2/terrain.npz) and [surface.npz](processed/phase2/surface.npz) open with NumPy and allow_pickle=False. Both contain vertices_mm, faces (zero-based), source_rc (absolute zero-based row and column), height_m (north-first), valid, complete_cells, uv, source transform and window, extents, origin, conversion, axes, native spacing and counts. See [terrain_metadata.json](processed/phase2/terrain_metadata.json) for the parallel JSON summary. [dom_minus_dgm.tif](processed/phase2/dom_minus_dgm.tif) retains signed differences on the original common grid, with −9999 for unavailable differences. No feature classification was attempted.

### Cadastre

[boundaries.json](processed/phase2/boundaries.json) stores the OGR feature from 81111GST_V2.shp, FID 899, including its original attributes and coordinates. The script checks KG, GNR, RSTATUS and source geometry against Phase 1 before use. It transforms the original XY outline to the local frame and splits each source line at all integer grid columns, rows and column-minus-row values. These are precisely the vertical, horizontal and diagonal triangle boundaries. Interpolation gives 1,096 straight segments on the ground surface. The original four corners and horizontal area are retained. The optional context shows 15 clipped line parts from other parcels in this KG. Shared edges can appear twice. These are contextual cadastral lines only.

### Image registration and FreeCAD layers

The [GeoTIFF crop](processed/phase2/orthophoto.tif) and [RGB texture](processed/phase2/orthophoto.png) use source window (1085, 25, 490, 730) and retain native 0.20 m samples. For upper-left edge (W,Ntop), positive step p and image dimensions w,h, the southwest-origin texture uses

```text
U = (E − W) / (p w)
V = 1 − (Ntop − N) / (p h)
```

The northwest pixel centre is at (0.5/w, 1−0.5/h). The source is north-first. Coin reads texture rows from the bottom. The embedded texture reverses the row order exactly once. It pads the north and east edges with edge texels to 512 × 1024 and scales embedded coordinates by (490/512, 730/1024). This accommodates power-of-two rendering without stretching or rotating the photograph. The independent PNG and NPZ UVs remain unpadded.

[generate_site.py](scripts/generate_site.py) implements **Option A** using a separate native App::InventorObject. Its Buffer embeds the image, coordinates, UVs and indexed faces. There is no custom Python ViewProvider or linked texture path. Native Mesh::Feature objects remain independently available. The document contains 20 objects in seven groups.

| Group | Behaviour |
|---|---|
| Site Information | Geographic Metadata, Coordinate Reference and Source Information expose parcel, dates, source attribution, origin, units, limits and extents. |
| Terrain | Authoritative DGM mesh, visible. Hide the image to inspect the mesh. |
| Imagery | Embedded drape, visible. Display translation +5 mm avoids coincident triangles. |
| Cadastre | Exact closed Part wire on the terrain, plus a gold highlight lifted 35 mm for visibility. Plan outline at local Z=0 and neighbouring lines lifted 17.5 mm are initially hidden. Hide both boundary entries to remove the outline. |
| Surface Reference | DOM mesh and independent signed difference visualization, initially hidden. Hide the photo and DOM to inspect the difference colours. The difference display is draped over the ground with 10 mm lift. |
| Reference Geometry | Initially hidden local origin and 5 m RGB axes. |
| Installation | Empty and reserved. |

The lifts affect only display copies. Use the exact wire and NPZ surfaces for measurements. Heights have no vertical exaggeration. The difference colour scale divides at zero with limits −0.25 and 20 m. The numerical GeoTIFF retains all signed values. The surface layer includes any elevated returns present in the delivery.

Edit `model_config.json` for the extent, halo, neighbour inclusion, default visibility and display lifts. The origin is explicitly persisted. Changing it would invalidate future registrations. Schema 1 supports only the implemented mesh, draping and texture methods. Dedicated outputs are restricted to processed/phase2 and cad. The Photo and Difference display buffers are regenerated with the geometry. The original Phase 1 configuration remains regenerable.

## Validation and reproduction evidence

The complete command succeeded twice. The second timed run took 22.8 s including hashing, verification, CAD and diagnostics. SHA-256 matched across the runs for both NPZ archives, boundaries, RGB PNG, both cropped GeoTIFF products, terrain metadata, embedded scene hash list and geometric validation JSON. FCStd archive metadata, GUI timing and runtime diagnostics may vary. A further standalone test opened a copy of the FCStd in a temporary directory, verified the single document, object count, ground vertices, surface facets, closed wire, embedded photo image and empty texture filename.

| Check on the supplied data | Result |
|---|---|
| Ground grid | 57,721 vertices, 114,464 triangles, 576.522888–578.955566 m |
| Surface grid | 57,721 vertices, 114,464 triangles, 576.553101–596.106995 m |
| Ground inside parcel | 576.915–577.802 m at included DGM centres from Phase 1 |
| Signed DOM − DGM | −0.088440 to 19.053406 m, including 1,219 negative cells |
| Both native grids | All vertices agree with source samples. Zero invalid cells, duplicate vertices, degenerate or downward faces. |
| Coordinate round trip | Maximum 1.05 × 10⁻⁸ mm, below 0.001 mm |
| Ground queries at asymmetric interior points in all 114,464 triangles | Maximum Z error 8.89 × 10⁻⁹ mm |
| Horizontal area after draping | 1,808.313817 m² |
| Maximum boundary XY and Z residuals | 1.39 × 10⁻¹¹ m and 9.30 × 10⁻⁹ mm, testing vertices and three interior points per segment for Z |
| Photo | Exact crop byte match and zero computed UV registration residual at mesh vertices |
| Reopened ground and surface | Exact face indices, maximum component errors 0 and 0.0009765625 mm respectively |
| CAD save and reopen | 5,986,025 bytes, about 3.94 s to build and save, 0.73 s to reopen in the timed run |

The 0.02 mm CAD comparison tolerance allows for single-precision mesh coordinate storage at this site's local magnitudes. Source accuracy, age and survey uncertainty are independent of these much smaller computational residuals. The four unit tests include an independent transform example, handedness, fractional windows, extent and halo rejection, synthetic NoData, a non-bilinear cell, out-of-range queries, mesh corners and a diagonal crossing.

[site_views.py](scripts/site_views.py) tested the actual reopened **FreeCADGui** scene graph through Pivy and Coin's OpenGL render action on Mesa EGL. It also captured the expanded FreeCAD Qt tree. Rendered top-view RGB at all native pixel centres gave mean absolute channel error 1.53/255 including overlay pixels. The best reversed orientation gave 40.85/255. The top frame took about 0.59 s including PNG encoding and the other views about 0.11–0.15 s each. These timings do not measure interactive frame rate.

**GUI limits.** The desktop X display was inaccessible. Qt offscreen reports OpenGL widget and thumbnail warnings, and Coin reports no GLX context. The separate EGL context rendered the reopened scene successfully. The archive thumbnail uses a registered photo and outline preview instead of Qt's unavailable thumbnail, inserted before the reopen test. Interactive desktop navigation, other graphics drivers and other FreeCAD versions remain untested. Explicitly closing the rendered document during offscreen shutdown caused a native teardown crash in development. The working batch path closes the initial document before reopening and lets the process release the final rendered document. No screenshot state is saved back over the initial view.

[The preservation check](scripts/preserve_site.py) compares SHA-256 digests of sorted relative filenames, a NUL delimiter and the binary SHA-256 of each file. [Recorded hashes](processed/phase2/preservation.json) match before and after for all 66 legacy files, 22,057 raw files and 35 pre-existing Phase 1 files. A separate per-file comparison against the pre-implementation manifest also passed. All Phase 2 files are new under geodata. No legacy generator, CAD, raw data or Phase 1 implementation was edited.

## Integration contract for a later phase

Keep installation records outside the site document. Use identifiers and separate collections for configurations, model definitions, instances, attachment points, anchors and connections. A tower instance references a model, base location and independent yaw about site +Z. Apply a model-specific base pivot and local attachment offset before rotating and translating into site millimetres. A span references two attachment IDs. Reusing an attachment's parent tower in several spans needs no change to the site frame. Ground anchors are independent site objects and may be endpoints of separate connections.

Keep geographic E/N/H, site XYZ, tower-local coordinates and legacy assembly coordinates distinct. The legacy +X follows its nominal highline. Preserve that frame and apply a separately verified transform to an external instance only when evidence is available. Label observations as surveyed, image-derived or hypothetical, and record date, height datum, uncertainty and provenance. Store the DGM query and any measured offset separately. Avoid silently snapping measured elevations to a historic terrain surface.

The next interactive phase should support inspecting points in both frames, tagging their evidence and comparing independent control residuals before committing any placement. Reconcile the vertical datum and obtain surveyed bases, orientations and attachment data first. Changing the number of spans, tower models, orientations or anchors should only change the installation data. No installation reconstruction, object classification, foundation design or structural analysis was performed here.

## Attribution

Land Tirol [orthophoto](https://www.data.gv.at/datasets/35691b6c-9ed7-4517-b4b3-688b0569729a?locale=de) and [elevation products](https://www.data.gv.at/datasets/0454f5f3-1d8c-464e-847d-541901eb021a), plus © BEV [Kataster Grafik SHP, 1 April 2025](https://data.bev.gv.at/geonetwork/srv/api/records/a343ce67-14bb-4d7c-afe0-59e9d07373db). The matching publisher records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include clipping, local coordinate conversion, triangulation, height subtraction, texturing, boundary splitting, draping, colour mapping and rendering. The exact flight dates and vertical delivery details remain unconfirmed.
