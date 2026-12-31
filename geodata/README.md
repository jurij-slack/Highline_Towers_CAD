# Phase 1 · Property and geodata inspection

> **Current site model** · [Phase 4 guide and validation](PHASE4.md) · [Enhanced FreeCAD property](cad/Property_1824_with_surroundings.FCStd) · [Configuration](surroundings_config.json) · [Orthophoto overlay](processed/phase4/diagnostics/overview.png)
>
> Run `bash geodata/scripts/generate_surroundings.sh` from the repository root to regenerate context using the existing [Phase 2 terrain](PHASE2.md). The following Phase 1 report describes the original snapshot before the additional municipal delivery. The municipal adapter reads the supplied `raw/naturstadkarte/` spelling.

**KG 81111 Hötting, Grundstücksnummer `1824`** is the only exact match in the downloaded cadastre that intersects tile 2324-39. All five rasters cover the full polygon. Its projected area is **1,808.31 m²**. This identifies the site for GIS modelling. No tower positions, local origin or CAD registration have been established.

[Tile overview](processed/diagnostics/overview.png) · [Property on the orthophoto](processed/diagnostics/property_boundary.png) · [Configuration](site_config.json) · [All 68 matches](processed/parcel_matches.csv)

## Property identification

The search used the text field `GNR` on all 731,986 GST polygons in the 350 supplied KG folders. The 68 exact matches comprise 46 in EPSG:31254 and 22 in EPSG:31255. An independent count in GNR point layers found 68 labels with the same KG distribution. Labels can be offset for cartography, so geometry comes from GST. The [65 subdivision records](processed/subdivisions.csv) retain their original strings, including slashes. Import KG and GNR as text to prevent spreadsheet date conversions.

The [complete property comparison](processed/parcel_matches.csv) records the KG number and name, original GNR, source file and zero-based OGR FID, status, MST, native EPSG, projected area, centroid, bounds, five coverage percentages and polygon WKT for each exact match. Coordinates in each row use that row's EPSG and traditional GIS order (E, N). The areas are calculated from polygons. The supplied GST attributes contain no registered area.

For each raster, the script intersects its outer pixel footprint with the parcel in the parcel's own projection. Edges are densified at 10 m before projecting between zones. Percentages use intersection area divided by polygon area. **67 polygons have zero coverage in every raster.** Both KG 81111 and KG 81136 have parcels on this tile, but only 81111 has an overlapping exact match. The script stops on multiple overlapping candidates, no overlap or incomplete coverage. This finding applies to the downloaded snapshot.

| Selected property | Value |
|---|---|
| Katastralgemeinde | Hötting, Innsbruck, KG 81111 |
| Grundstücksnummer | `1824` |
| Polygon source | [81111GST_V2.shp](raw/kataster/81111/81111GST_V2.shp), FID 899 |
| Source attributes | RSTATUS E (Grundsteuerkataster), MST 1 |
| Native grid | EPSG:31254, MGI / Austria GK West, metres |
| Area | 1,808.314 m² by planar geometry |
| Centroid E, N | 77,765.924, 235,922.447 m |
| West, south, east, north | 77,742.180, 235,875.000, 77,789.840, 235,969.260 m |
| Valid pixel centres inside | 45,205 photo, 7,236 each DGM and DOM, 7,238 each hillshade |
| Coverage | 100% by area and all sampled pixels valid for each product |

The four-corner polygon below is rounded to centimetres for reading. Use the source or full WKT in [site_config.json](site_config.json) for computation. Coordinate digits describe stored geometry, with no implication of survey accuracy.

```wkt
POLYGON ((77789.84 235964.43, 77760.53 235875.00, 77742.18 235881.02,
          77771.03 235969.26, 77789.84 235964.43))
```

The KG identifiers are in the DBF files. The names come from a separate [offline lookup](scripts/kg_names.csv) for these 68 codes, compiled from the [Tirol KG directory](https://www.katastergps.at/de/bundesland/tirol). The [Austrian EDM KG register](https://www.edm.gv.at/edm_portal/redaList.do?d-49520-o=1&d-49520-p=1&d-49520-s=2&event=changePaging&seqCode=imiq7nrvrt33rz&show=all) confirms 81111 Hötting in Innsbruck. Names play no role in the spatial selection.

## Dataset inventory

The recursive scan accounted for 22,057 files in `raw/`. There are five GeoTIFFs, two world files and 3,150 seven-file shapefile sets. No other geographic formats or standalone acquisition or licence documents were present.

### Rasters

The [raster inventory](processed/raster_inventory.json) includes paths, band layout, type, GeoTransform, resolution, axis mapping, edge bounds, valid ranges, mask counts, software tags, compression and world file checks. All five are north-up, pixel-is-area GeoTIFFs in EPSG:31254. Ranges were computed directly from valid data. Years below come from filenames. There is no exact acquisition timestamp in the inspected tags.

| Filename under raw/ | Content and format | Size in pixels | Spacing | Footprint | Elevation (m) | NoData |
|---|---|---:|---:|---|---:|---|
| dop_2324-39_2025.tif | RGB byte, JPEG | 6250 × 5000 | 0.20 m | A | — | undeclared |
| dgm_50cm_2324-39_2020.tif | ground Float32, DEFLATE | 2501 × 2001 | 0.50 m | B | 572.613–661.126 | −9999 |
| dom_50cm_2324-39_2020.tif | surface Float32, DEFLATE | 2501 × 2001 | 0.50 m | B | 572.735–669.714 | −9999 |
| dgm_50cm_shd_2324-39_2020.tif | ground hillshade byte, LZW | 2500 × 2000 | 0.50 m | A | — | undeclared |
| dom_50cm_shd_2324-39_2020.tif | surface hillshade byte, LZW | 2500 × 2000 | 0.50 m | A | — | undeclared |

* **A** covers [77500, 235000, 78750, 236000] m in west, south, east, north order. This 1,250 × 1,000 m rectangle is the shared coverage.
* **B** covers [77499.75, 234999.75, 78750.25, 236000.25] m. The outermost pixel centres lie on the edges of A. Sampling both products at the same array indices as the hillshades would introduce a half-cell shift.
* The matching `dgm_50cm_shd_2324-39_2020.tfw` and `dom_50cm_shd_2324-39_2020.tfw` agree with the embedded transforms. Their upper-left pixel centres are (77500.25, 235999.75). Both describe placement only.
* No mask-invalid pixels were found. Undeclared NoData means GDAL regards every pixel as valid. Image brightness and hillshade intensity have no elevation units.
* The photo encodes easting first. Other grids expose EPSG axis order with GDAL mapping [2,1]. EPSG authority and projection parameters were checked independently of this difference. Processing uses E, N throughout.

### Cadastral vectors

The [vector inventory](processed/vector_inventory.csv) lists every shapefile with geometry type, fields, feature count, native CRS, projected bounding box in metres, source dates, height checks and spatial counts for footprints A (`dop_intersections`) and B (`dgm_intersections`). Each row covers its same-stem .shp, .shx, .dbf, .prj, .sbn, .sbx and .shp.xml files. The .prj definitions resolve to EPSG:31254 for 1,800 layers across 200 KGs and EPSG:31255 (MGI / Austria GK Central) for 1,350 across 150 KGs. Do not mix the two grids by relabelling coordinates.

| Layer per KG | Geometry and content | Total features |
|---|---|---:|
| GST | Parcel polygons | 731,986 |
| GNR | Parcel number label points | 731,986 |
| VGG | Administrative and parcel boundary lines | 2,049,921 |
| NFL | Land use polygons | 1,681,083 |
| NSL | Land use boundaries and other lines | 986,568 |
| NSY | Land use symbol points | 1,682,482 |
| FPT | Control points | 29,403 |
| SGG | Border and boundary points | 3,805,890 |
| SSB | Other symbols and annotation points | 1,791,896 |

All XML lineages identify the **2025-04-01 snapshot**. XML creation and DBF update dates are April 8 or 9. Individual survey dates are unknown. Raster cell resolution and raster NoData do not apply to these vectors. Empty extents and unavailable heights are blank. All FPT HOEHE values are zero or missing. The [BEV SHP specification, tables 7 and 12 and section 3.2.7](https://www.bev.gv.at/dam/jcr:a6342749-e2c2-4525-9cee-3b7531474599/BEV_S_KA_Katastralmappe_SHP_V2.9.pdf) explains RSTATUS and the lack of supplied heights. No vertical control follows from those points.

### Provenance and reuse

The following publisher records match the products and list [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original download receipts and checksums are unavailable. Keep attribution and the description of changes with derived files.

* Land Tirol publishes [Orthofoto Tirol](https://www.data.gv.at/datasets/35691b6c-9ed7-4517-b4b3-688b0569729a?locale=de) and [Digitales Geländemodell Tirol](https://www.data.gv.at/datasets/0454f5f3-1d8c-464e-847d-541901eb021a), including DOM and hillshades. The latter specifies Austrian Gebrauchshöhen, EPSG:5778. The local GeoTIFFs encode only horizontal CRS and lack a band unit. Metres are used on the strength of the product description. Confirm the specific delivery and height reference before tying elevations to survey observations. The [Land Tirol flight atlas guidance](https://www.tirol.gv.at/sicherheit/geoinformationen-karten/freie-laserscandaten-und-orthofotos/) identifies how to check flight dates.
* © BEV, [Kataster Grafik SHP, 1 April 2025](https://data.bev.gv.at/geonetwork/srv/api/records/a343ce67-14bb-4d7c-afe0-59e9d07373db). Changes here include filtering, polygon measurements, coverage calculations and boundary overlays. Raster changes include cropping for display, colour mapping, annotation and DOM minus DGM.

## Diagnostic results

[Overview](processed/diagnostics/overview.png) · [Boundary](processed/diagnostics/property_boundary.png) · [DGM](processed/diagnostics/dgm.png) · [DOM](processed/diagnostics/dom.png) · [Hillshade](processed/diagnostics/hillshade.png) · [DOM minus DGM](processed/diagnostics/dom_minus_dgm.png)

Each sheet has equal horizontal and vertical map scale, projected axes, a grid north arrow and a scale bar. Keep each PNG with its .pgw, .prj and .png.aux.xml. The transform accounts for the margins. Only the map frame depicts geographic data. The hillshade uses the supplied DGM shade. The overview identifies the common footprint and annotates the extra 0.25 m rim, which is too small to distinguish at overview scale.

The [full-tile Float32 difference](processed/diagnostics/dom_minus_dgm.tif) retains the DGM grid, CRS, mask convention and signed values. The elevation grids have identical transforms, dimensions, projection and year labels. No resampling was needed. Pixel-centre inclusion gives the following parcel statistics.

| Quantity | Minimum (m) | Median (m) | Maximum (m) |
|---|---:|---:|---:|
| Ground | 576.915 | 577.331 | 577.802 |
| Surface | 577.095 | 577.523 | 589.323 |
| Surface minus ground | −0.053 | 0.112 | 11.906 |

The tile difference spans −0.910 to 37.937 m. There are 116,935 negative cells, including 75 in the parcel. Small negative differences can arise from surface reconstruction or classification. They were retained for review. Above-ground features can include trees and buildings. A high difference value cannot establish a tower height.

The 2025-labelled image shows the narrow site between the sports grounds and the road, with a thin linear feature consistent with the reported highline. Image resolution, occlusion, displacement of elevated features and the five-year difference in product labels limit registration. No base centre, anchor, azimuth or correspondence to tower A or B has been inferred.

## Existing CAD and repository

The repository contains one native document, [Highline_Permarig.FCStd](../models/models/Highline_Permarig.FCStd). Read-only inspection of its Document.xml found 48 groups, 859 PartDesign features and one Python feature. The top-level structure includes parameters, reference geometry and coordinate systems, towers A and B, ground anchors, guys, the highline assembly and a separate structural centreline model. The saved [CAD validation](../models/validation/cad_results.json) reports 264 tubes, 274 nodes and 511 elements. These are legacy results. No regeneration or CAD validation workflow was run.

* [generate_model.py](../models/src/generate_model.py) reads [geometry](../models/config/geometry.json), [truss types](../models/config/truss_types.json), [anchors](../models/config/ground_anchors.json) and material settings. Entry points are `models/scripts/generate_cad.sh` and `models/macros/GenerateHighlineTowers.FCMacro`. The generator writes the existing native document and exports. Keep it separate from site generation. Validation uses `scripts/validate_cad.sh`, `src/validate_cad.py` and `tests/test_config.py` under `models/`.
* The existing right-handed CAD frame uses mm, N and MPa. X follows the nominal highline, Y is transverse, Z points up. Tower-local coordinates rotate around Z then translate. Ground anchors are global CAD coordinates. A is at (0, 0, 0) and B at (50000, 0, 0), both at 0° rotation. Both elevations and the 50 m spacing are illustrative. No geographic transform exists.
* Each tower stacks H34V 3000 and 4000, then X34V 5000 mm. Four chords have 240 mm centre spacing and a nominal 290 mm square envelope. Chord OD × wall is 48.3 × 3 for H and 51 × 2 mm for X. Braces are 16 × 2 mm. The 500 mm pitch and 100 mm insets are provisional. Sections have separate main, diagonal and transverse groups, interface points and shared centreline nodes.
* A 350 × 350 × 20 mm plate has four provisional Ø12 holes at (±149, ±149) mm. The nominal highline attachments are at local (175, 0, 12020) and (−175, 0, 12020) mm. The 49,650 mm attachment span contains two 2,500 mm bungees and a 44,650 mm straight Dyneema segment. Configured bungee rest and maximum lengths are 1,800 and 4,000 mm. Sag is zero. Guys A1–A4 and B1–B6 terminate at provisional positions. Paired lines at A1 and A4 remain unresolved.
* `models/exports/` contains STEP sections, plate, towers, assembly and centrelines, with CSV and JSON structural data. `models/digital_twin/drawings/` holds product sheets, screenshots and line plans. `models/measurements_analysis/` contains the sketch, force data, plots and analysis scripts. These do not supply surveyed positions. See [legacy assumptions](../models/docs/assumptions.md). The root `fem/` directory is empty.

## Reproduction and environments

Run from the project root using the tested interpreter. Both commands are offline. The first replaces the generated inventories, diagnostics and site_config.json. Preserve any manual configuration changes elsewhere. Raw files open read-only with GDAL auxiliary writes disabled. The second command checks the supplied snapshot and default parcel.

```bash
MPLCONFIGDIR=/tmp/highline-mpl /usr/bin/python3 -B geodata/scripts/inspect_site.py
/usr/bin/python3 -B geodata/scripts/verify_site.py
```

[inspect_site.py](scripts/inspect_site.py) accepts `--gnr 1824` and `--margin 25`. [site_maps.py](scripts/site_maps.py) renders the sheets. The inspector targets this five-product single-tile naming scheme and DKM V2 layout. Review the reader when adding products, tiles or projection zones. Extend the KG lookup for other queries. The [checks](scripts/verify_site.py) compare source geometry, areas and IDs across all matches, all grid differences, the unassigned CAD transform, and map projection, scale and boundary alignment at every vertex.

| Import | System Python 3.12.3 | Conda freecad_env Python 3.14.10 |
|---|---|---|
| NumPy | 1.26.4 | 2.5.5 |
| Rasterio, GeoPandas, Shapely | absent | absent |
| PyProj | 3.6.1 | absent |
| Matplotlib | 3.6.3 | 3.11.2 |
| SciPy | 1.11.4 | absent |
| osgeo GDAL/OGR | 3.8.4 | absent |
| FreeCAD, Part, Mesh | absent | 26.3.0, Part and Mesh load |

FreeCAD, Part and Mesh passed a joint import and in-memory unit cube and empty mesh check. The independent Flatpak installation is 26.3.0 with a `freecadcmd` wrapper. Conda base (3.14.6) lacks the GIS stack. The eclab environment (3.12.13) has NumPy and Matplotlib but lacks the required GDAL bindings. No packages or environments were changed.

Use system GDAL/OGR, NumPy and Matplotlib for Phase 1. Keep the existing FreeCAD environment for CAD. For a portable Phase 2, a separate conda-forge environment with Python 3.12, gdal, numpy, matplotlib, scipy, pyproj, rasterio, shapely and geopandas is an option. Test its GDAL and PROJ versions against this snapshot before locking dependencies. Exchange projected arrays and explicit metadata between processes. Avoid mixing system and Conda Python binary modules.

## Phase 2 implementation plan

1. **Keep the native site grid.** Use EPSG:31254 and E, N, up in metres. The proposed [77717, 235849, 77815, 235995] m window rounds the stored polygon envelope outwards to whole metres and adds 25 m per side within shared coverage. It spans 98 × 146 m. The unrounded south bound is just below 235875. The window leaves 5 m to the tile's north edge. Obtain adjoining coverage for broader context to the north.
2. **Prepare terrain separately.** Read native DGM samples with a halo for normals and preserve grid centres, masks and edge transforms. Keep full resolution around the entire parcel. Generate a triangulated ground mesh, avoid bridging missing data and record any simplification error. Keep DOM, object heights, parcel edges and imagery on separate layers. Compute texture coordinates from the photo transform. Compare sampled mesh elevations against the source before CAD export.
3. **Resolve registration with evidence.** Confirm product dates and vertical datum. Obtain surveyed base centres, orientations, anchor and attachment coordinates, control points and their uncertainties in an identified reference frame. Reconcile the legacy geometry with those observations. Leave survey-dependent choices open until then.
4. **Record an invertible transform.** After choosing a reproducible nearby origin and rotation, subtract the origin in projected metres, rotate into the chosen right-handed frame and multiply by 1,000 for CAD. Record origin, height reference, rotation and inverse in the site metadata. Round-trip test the corners, several grid centres and independent control points. Report transformation error separately from survey residuals.
5. **Build a separate FreeCAD site document.** Import the checked terrain and draped boundary through `freecad_env`. Reference the legacy assembly separately, with placement pending verified control. Test scale, orientation, elevation, coverage and save/reopen behaviour. Keep all generated CAD outside `models/`. Phase 1 created no terrain model.
