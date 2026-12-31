# Phase 4 · Surroundings of KG 81111 Hötting, Grundstück 1824

[Combined installation](../installations/cad/existing_permarig_with_surroundings.FCStd) · [Enhanced property](cad/Property_1824_with_surroundings.FCStd) · [Surroundings only](cad/Surroundings_1824.FCStd) · [Configuration](surroundings_config.json)

![Existing rigging, terrain and reconstructed context](../installations/exports/existing_permarig_with_surroundings/complete.png)

The delivered model contains **nine provisional LoD1 buildings, six mapped trees, 19 canopy areas, 20 fence features, 35 probable wall edges, 57 surface edges and eight possible lighting positions**. All dimensions are provisional. This is a geometric planning reference. It makes no claim of current physical clearance, load capacity, measured installation geometry or legal boundary accuracy.

## Open, inspect and revise

1. Open the enhanced property in FreeCAD. Use **Axonometric** or **Top**, then **Fit all**. The original property remains in [Property_1824.FCStd](cad/Property_1824.FCStd). Each document has a separate UUID and embeds its own geometry.
2. Expand **Surroundings → Buildings** and select **Building · geb_71**. The Data tab's Context section gives source layer and FID, footprint area, base and height in metres, roof type, evidence, status and notes. See the [height table](processed/phase4/building_heights.csv) for the corresponding statistics.
3. Select **Buildings**, **Vegetation**, **Fences and Walls** or another group and press Space. Expand Vegetation for **Trees** and **Vegetation Areas**. Roads and Paths starts hidden. Sports Infrastructure contains the light candidates. Other Obstacles is available for future records. The DOM remains under Surface Reference, initially hidden. Group toggles in FreeCAD may also toggle children. To restore saved visibility, reopen without saving.
4. Edit [surroundings_config.json](surroundings_config.json), never the generated inventories. For example, add `"height_m": 11.6` and `"provenance": "user_planning"` to the existing `overrides.geb_71` record. Keep the notes and photo references. Use `base_m` for an absolute projected height. With only a base override the DOM roof elevation stays fixed. Remove an override key to return to estimation.
5. For a known flat roof set `roof_type` to `flat`. To test a gable, use `"roof_type": "gabled", "ridge_deg": 35, "eaves_height_m": 7, "height_m": 10`. These example values are fictional. The ridge runs counterclockwise from east in degrees through the centre of each part's transverse extent. Height is the ridge height above the base. The generator intersects a roof prism with the true footprint extrusion. Remove ridge and eaves keys when returning to `LoD1`. There are **zero LoD2 buildings** in this delivery.
6. Correct a mapped tree under `overrides.symbpkt1_39` using `height_m`, `diameter_m` and optionally `xy_m`. Correct a fence under `overrides.lin_1729` with `height_m`, optional `thickness_m` and optional `path_m`. A path is a list of projected E,N pairs in metres. The example below illustrates entries that can be appended to `manual` after replacing the fictional values. Neither example has been inserted.

```json
[
  {"id":"example_tree","kind":"tree","xy_m":[77752,235901],"height_m":6,
   "diameter_m":4,"provenance":"user_planning","status":"planning"},
  {"id":"example_fence","kind":"fence","path_m":[[77751,235912],[77753,235916]],
   "height_m":1.5,"provenance":"user_planning","status":"planning"}
]
```

7. Close derived documents, then regenerate from the repository root. Read the exit status and unresolved list. The first command publishes both geographic documents. The second uses the existing enhanced property and refreshes the combined installation and captures. The third compares against the original Phase 3.1 exports and adds the optional proximity diagnostic for this saved plan. The last command builds without surroundings and writes the usual Phase 3 output.

```bash
bash geodata/scripts/generate_surroundings.sh
bash installations/scripts/generate_installation.sh installations/configurations/existing_permarig.json --with-surroundings --strict --screenshots
/usr/bin/python3 -B installations/scripts/check_surroundings.py
bash installations/scripts/generate_installation.sh
```

Changing an installation only requires its own generation command. The site stage reads no plan, configuration or registration from installations. It reuses the native site checks and offscreen view helpers. Both CAD stages populate private property copies with independent UUIDs. The enhanced property's Installation group stays empty. The combined build verifies the embedded context signature against the resolved snapshot. Keep the three generated products in sync after editing surroundings. The original installation JSON is never rewritten.

## 4A · Evidence and alignment

The delivered spelling is `raw/naturstadkarte/nstk1_2324391_20261201.gpkg`. The [inventory](processed/phase4/source_inventory.json) records complete field schemas, examples, classifications and counts, native bounds from actual geometries, coordinate systems, timestamps and DATUM frequencies. The [selection](processed/phase4/municipal_selection.json) preserves full projected geometries, FIDs, attributes and layer names for all 697 intersections. The eight 2D layers total 14,026 records. Each name ends in `_2324391_20261201`.

| Layer prefix | Geometry | Entire sheet | Site | Interpretation and use |
|---|---|---:|---:|---|
| geb | MultiPolygon | 260 | 11 | Six F-HAU, one F-GAR, one F-NEB and three F-UNB building outlines |
| lin | MultiLineString | 4,326 | 225 | LAYER, TYPE and SYMB. Fence, wall and surface candidates, plus building and other drafting lines |
| symblin | MultiLineString | 1,026 | 50 | Symbol linework including L-MAUS. Kept for review |
| symbpkt1 | Point | 871 | 34 | Eight S-BAUM, eight LI00, 17 S-KANAL and one S-WASSER |
| symbpkt2 | Point | 123 | 5 | Five GDU21 rotated symbols, unresolved |
| vermpkt | Point | 7,279 | 367 | Dated survey point attributes with possible spot heights |
| hnr | Point | 135 | 4 | Address labels, associated only by containment |
| strasspkt | Point | 6 | 1 | Steinbockweg label and rotation |

The package has empty metadata and data column tables and no supplied legend. The filename suggests 1 December 2026. GeoPackage changes are stamped 30 November 2026 UTC. Individual survey records span different epochs and include placeholder date codes. Neither timestamp dates every feature. The [Stadt Innsbruck Naturstandskarte catalogue](https://www.data.gv.at/datasets/naturstandskarte-innsbruck?locale=de) identifies the 1:1,000 sheet distribution, municipal survey origin and CC BY licence. The package itself gives no licence version. Retain the source attribution with derivatives.

Class interpretation is deliberately limited. The geb polygons plus corresponding GEB linework and raster evidence support building use. Main building, garage and ancillary interpretations of HAU, GAR and NEB remain tentative. UNB subtype is unresolved. TYPE ZAUN directly supports L-ZAU. MAU2, RAK, LEI and LI00 are visual interpretations of probable wall edges, surfaced boundaries, road margins and possible lights based on placement. They have no verified codebook here. All other codes remain available in the inventory. No independent ridge, eaves, entrance, gate, net, floodlight or underground route classification was established.

**Location.** The municipal geometry spans approximately E 77500–78125 and N 235500–236000 m. Data already match EPSG:31254. OGR checks actual CRS equivalence in traditional GIS order and transforms if different. No coordinate shift or rotation was applied. All site records use E,N,H metres. [Phase 2](PHASE2.md) supplies the sole transform, subtracting (77700, 235850, 577) m and multiplying by 1,000 to obtain local XYZ mm. The existing mesh is 98 × 146 m at [77717, 235849, 77815, 235995] west, south, east, north. Schema 1 accepts a smaller `extent_wsen_m` inside the mesh. Lines are clipped to that selection, points are selected by centre and intersecting buildings retain full footprints. The maps retain the site frame as context. The building sheet shows extra raw imagery and a dotted mesh limit.

[Building outlines](processed/phase4/diagnostics/footprints.png) · [Roads and courts](processed/phase4/diagnostics/access.png) · [Vegetation](processed/phase4/diagnostics/canopies.png) · [Fences and margins](processed/phase4/diagnostics/linear.png) · [DOM minus DGM](processed/phase4/diagnostics/heights.png) · [Reconstruction](processed/phase4/diagnostics/overview.png)

Court corners, parallel street margins, the cadastral corridor and rounded residential blocks agree visually across the overlays. There is no obvious uniform translation. Elevated roof edges locally differ from image outlines. For example, the western return of 79 extends differently in the photo and the height map. Vegetation, the 2020 elevation epoch, the 2025 orthophoto and different survey dates limit interpretation. These comparisons do not give a surveyed horizontal residual. The 269 positive numeric ATT2 values at usable points minus the Phase 2 triangular DGM have median +0.078 m, P90 +0.136 m and maximum +2.775 m. Zero, blank and nonnumeric entries do not constrain heights. Point role, units and vertical datum are unconfirmed. No ATT2 value is assigned to a roof or used to shift the terrain.

**Photographs.** All 13 supplied images were decoded and visually inspected. The [photo inventory](processed/phase4/photo_inventory.json) includes full filenames, dimensions, content observations, attribution limits and hashes. No EXIF date, GPS, orientation or calibration was found. Filename dates are hints only. The ten map or street screenshots appear to come from Google Maps. Follow credits on the supplied originals. The three ground photo authors and redistribution permissions are unknown. No reference photo is embedded or republished, and no new imagery was fetched.

* Road 0 and 3 support the screened fence corridor along 1729, 1730 and 1731. Road 2 and 4 show street trees, walls, pavement and a light. Road 1 shows a ramp and rounded balconies. No surveyed ramp corners, gate widths or heights follow from the views.
* Tilted 0–3 and topview show courts, tree groups, small covers and broad planted or panelled roof decks. They support preserving the unusual corners of 67, 71, 79 and 144, using one block per footprint and leaving panel geometry out. Tilted 3 and 2 also support court perimeters 1770 and 1775. These are associations by scene, without camera pose or exact viewpoint identification.
* WA0004 and WA0005 show trusses among vegetation, a small shelter and equipment. Their footprints and permanence are unclear. The WhatsApp image facing the courts supports representing the dense sports-side strip as grouped canopy. None of these views supplied dimensions.

## 4B · Buildings

[Complete footprints](processed/phase4/buildings.geojson) · [All elevation distributions](processed/phase4/building_heights.csv) · [Resolved decisions](processed/phase4/resolved_surroundings.json)

OGR checks validity, closure, ring structure, positive area and topological duplicates. All eleven supplied footprints are valid, distinct, single-part and without holes. The code handles multiple parts and interior wires. No polygonization or rectangular replacement was needed. Original attributes and coordinates are retained. The footprint IDs below refer to the geb FIDs. Address points support 144, 71 and 79 at Tiergartenstraße 136, 138 and 140, and 182 at Steinbockweg 30.

Sample the full raw 0.5 m DGM and DOM on their native aligned grid at pixel centres. Use the median DGM in the exterior 1.5 m band for a constant base. Report the interior ground distribution separately. For roofs take the median absolute DOM after eroding the footprint by 0.75 m. If fewer than six core centres remain, revert to the full footprint. Require six ground and six paired inner samples, 80% paired support and at least 1.5 m for both median above-ground return and estimated height. Suppress automatic extrusion beyond raster centre coverage. The median roof minus the selected base gives height. P90, P95 and maxima retain evidence of raised features. Eaves and true maximum roof are unknown. A roof type of LoD1 means a horizontal volume cap without an architectural claim.

| FID | Area m² | Ring min / median / max m | Core n | DOM median / P90 / max m | Height m | Confidence |
|---|---:|---|---:|---|---:|---|
| 67 | 361.84 | 577.34 / 577.40 / 577.51 | 1214 | 589.28 / 589.45 / 591.55 | 11.88 | Moderate |
| 71 | 314.44 | 577.27 / 577.39 / 577.50 | 1048 | 589.30 / 589.46 / 591.13 | 11.91 | Moderate |
| 79 | 403.68 | 577.27 / 577.40 / 577.50 | 1361 | 589.27 / 589.40 / 591.30 | 11.87 | Moderate |
| 83 | 15.68 | 576.71 / 576.75 / 576.80 | 23 | 579.04 / 579.05 / 579.07 | 2.29 | Low |
| 144 | 392.82 | 577.31 / 577.39 / 577.46 | 1318 | 589.25 / 589.41 / 590.50 | 11.86 | Moderate |
| 150 | 10.74 | 576.77 / 576.85 / 576.88 | 12 | 579.55 / 579.56 / 579.56 | 2.69 | Low |
| 182 | 537.13 | 576.78 / 576.86 / 577.35 | 1825 | 580.17 / 582.84 / 583.94 | 3.31 | Low |
| 188 | 346.86 | 576.85 / 577.07 / 577.32 | 1120 | 584.21 / 584.78 / 586.71 | — | Sheet and elevation limit |
| 244 | 10.40 | 576.77 / 576.87 / 577.15 | 12 | 577.49 / 582.91 / 583.12 | — | Weak support |
| 248 | 9.73 | 576.65 / 576.76 / 576.86 | 10 | 579.43 / 579.46 / 579.46 | 2.66 | Low |
| 249 | 8.92 | 576.52 / 576.61 / 576.66 | 9 | 579.59 / 579.75 / 579.77 | 2.98 | Low |

Confidence is a screening heuristic. Less than 30 m² or an above-ground P90 more than 2 m above its median gives low confidence. Other accepted estimates are moderate. The 0.57 m surrounding variation at 182 and its multiple levels merit attention. The cap misses the higher tier. Local gaps or intersections at constant bases are possible. Footprints 67, 144, 150 and 182 overhang the rendered terrain, supported by the larger original elevation tiles. No terrain was added. For 188 obtain the adjoining municipal and elevation sheets north of N 236000, at least across E 77806–77836 and through the complete building plus sampling band. For 244 a near-ground majority and a few much higher returns could reflect vegetation or change. Verify the small northern structures in the field.

## 4C · Vegetation

[Vegetation records](processed/phase4/vegetation.geojson) · [FreeCAD view](processed/phase4/diagnostics/vegetation.png)

All eight S-BAUM points retain their municipal coordinates. FIDs 16, 39, 40, 41, 381 and 382 have supporting heights of about 5.17–8.67 m. Points 354 and 355 have near-ground returns in the 2020 grid. Their current status needs checking. No species or trunk diameter is inferred.

The 19 additional `canopy_*` records mark significant elevated patches read manually from the height map and checked against aerial and ground context. They include the sports-side edge, park groups, northern court corner, garden and roadside fringe. Their centres and circular widths are approximate. They do not identify individual stems. The 2020 surface can miss newer trees or include vegetation subsequently removed. This is especially relevant at the open-looking north end of the parcel and where small structures adjoin foliage.

Use P90 of DOM minus DGM at native centres within half the configured approximate diameter, capped at 3 m, or a 1.75 m search when width is unknown. Require six finite samples and a median over 1 m. Record edge clipping, distribution and sample count. Patch heights are approximately 4.44–17.17 m with low confidence. Ellipsoids run from sampled ground to estimated top. They are closed, separately selectable Mesh features with 32 angular divisions and 16 polar steps. They indicate an envelope only. No crown clearance below the lower branches is implied. Unknown width gives a vertical height reference only. Missing height support leaves the record unresolved unless manually corrected.

## 4D · Infrastructure

[Infrastructure records](processed/phase4/infrastructure.geojson) · [FreeCAD view without imagery](processed/phase4/diagnostics/infrastructure.png)

The 20 L-ZAU features include long segments along Steinbockweg, garden divisions and sports ground perimeters. The 35 L-MAU2 features include short returns and paired edges. Counts describe source records. Two edges may represent the same wall. The 32 L-LEI and 25 L-RAK candidates show likely road, parking, path and court margins. No road thickness or sports surface was extruded. The eight LI00 positions are interpreted as possible lighting markers, with no verified electrical or sports function. Gates, equipment, the shelter, possible containers and other unmatched objects need identifiable plans or field coordinates.

The retained lines follow Phase 2's NW–SE triangles. The sampler splits segments at rows, columns and triangle diagonals before calculating Z. Exact `paths_mm` are in the resolved file. Native Inventor overlays use a 15 mm display lift to stay above the photo. **Fence outlines use an assumed display height of 1.6 m. Light candidates use 4 m display lines.** These decisions are editable in `visualization`. Both retain unresolved physical heights. Walls without heights show only mapped ground paths. Explicit fence or wall heights create Part wires, with optional thickness producing individual segment prisms. Corners are unmitred. Optional pole diameter plus a height creates a cylinder. Manual `obstacle` records take `xy_m`, `width_m`, `depth_m` and `height_m` for an axis-aligned box centred horizontally on the point and based at its terrain elevation. No hypothetical obstacles are enabled.

## 4E · Processing and persistence

* The [schema 1 configuration](surroundings_config.json) stores source path and SHA-256, attribution, code interpretation, scene settings, decisions keyed by prefix and numeric FID, exclusions, manual records and per-file photo review. Provenance values are `municipal_survey`, `raster_estimate`, `photo_interpretation`, `user_planning`, `field_measurement` and `unresolved`. Status defaults to `provisional`. Alternatives are `planning`, `unresolved` and `measured`. Measured requires an explicit field height and evidence notes. Document exactly which dimension was observed. It does not certify the other attributes.
* `visible: false` hides an object. `include: false` omits it. The `excluded` list also accepts source IDs. `notes` and `reference_photos` stay with the object. New manual records require a unique ID, kind and provenance. Use `tree`, `canopy`, `pole`, `obstacle`, `fence`, `wall` or `margin`. Use `xy_m` for points and `path_m` for linear features. Manual objects are edited in place. Omit optional numeric keys when unknown. Positive dimensions are in metres.
* Replaced survey bytes stop generation. Reconcile all FIDs, geometry, classes, exclusions and overrides against a new delivery before updating the configured digest or layer adapter. A missing ID stops resolution. Existing source IDs outside a smaller selection are reported as inactive. Changed reference images invalidate their review hash. Unreviewed linked photos stop publication. Keep the originals private and intact.
* [Inspection](scripts/inspect_surroundings.py) scans both directory spellings and the reference tree recursively. This adapter accepts the one supplied GeoPackage and stops on unreviewed survey files. [Preparation](scripts/prepare_surroundings.py) generates source and resolved products. GeoJSON uses projected EPSG:31254 metres with a named CRS, intended for GIS readers supporting projected GeoJSON. The original source selection stays separate from corrections. The resolved JSON adds local line coordinates, statistics and provenance. [Validation](scripts/validate_surroundings.py) checks the source, native grids, drape and transformation, draws overlays and orchestrates publication. [Native generation](scripts/generate_surroundings.py) and [shared CAD checks](scripts/surroundings_cad.py) use FreeCAD 26.3.0, Part, Mesh, NumPy, Pivy and PySide6 in freecad_env. System Python supplies GDAL/OGR, NumPy, Pillow and Matplotlib, with PyProj for the independent transform test. No environment changes were required.
* For debugging append `inspect`, `prepare`, `validate` or `cad` to `bash geodata/scripts/generate_surroundings.sh`. These use `processed/phase4_debug`. Prepare includes inspection, geographic validation and maps. Validate and cad consume the debug preparation. Only the complete command publishes to `processed/phase4` and `cad`. It builds in temporary storage, rechecks input hashes, stages both documents and replaces the previous results under a lock with rollback on publication errors. A hard interruption between renames is outside that protection. Keep custom files outside generated directories.
* The installation command defaults to the original Phase 2 property. With `--with-surroundings` it targets a distinct CAD and export stem ending in `_with_surroundings`. See [installation instructions](../installations/README.md). Generate screenshots again after changes and rerun the comparison command to refresh its optional output. The two plan versions must match for that comparison.

## 4F · Delivered validation

[Geographic and CAD report](processed/phase4/validation_results.json) · [Combined installation report](../installations/exports/existing_permarig_with_surroundings/validation_results.json) · [Comparison and proximity](../installations/exports/existing_permarig_with_surroundings/context_check.json) · [Preservation record](PHASE4_preservation.json)

| Document | Bytes | Objects | Native build and save | Reopen and recompute |
|---|---:|---:|---:|---:|
| Surroundings_1824.FCStd | 513,945 | 163 | 0.39 s | 0.12 s |
| Property_1824_with_surroundings.FCStd | 6,403,089 | 183 | 3.11 s | 0.78 s |
| existing_permarig_with_surroundings.FCStd | 6,607,807 | 264 | 5.11 s | 1.05 s |

Times exclude preprocessing, post-open checks and captures. Native files may vary in size, timing and UUID across runs. All 154 context records in the scene were checked in each reopened document. Tests covered object membership, metadata, saved tree and visibility, group toggles, solids, original footprint vertices, heights, volumes, mesh closure and bounds, wire locations and embedded line coordinates. A separate process opened three renamed copies together with distinct UUIDs and no invalid objects. A fresh standalone combined copy also passed.

The 10,017 checked coordinates had zero observed round-trip residual at stored precision. Phase 2 mesh, image, boundary and difference checks reproduced the stored geographic results. Each native site mesh retained 57,721 vertices and 114,464 faces. Maximum local vertex error was 0 mm for ground and 0.000977 mm for DOM. Four embedded display hashes, exact triangle indices, 1,096 boundary edges and the orthophoto pixel and UV checks passed. The parcel wire serialization changed on an additional CAD save. Its geometric checks still passed. No source was shifted to fit a picture.

Phase 3.1 comparison found identical resolved data except the property source. This includes A and B at (60789.158, 56666.269, 366.149) and (76046.953, 105372.688, 229.241) mm, both at 70°, all 12 anchors, all 12 individual guy references, both AB attachment points and every straight connection. All 70 installation BRep entries match byte for byte, including truss and drilled plate compounds. Both structural CSVs match byte for byte, preserving 262 nodes and 498 elements. The [12 provisional termination coordinates and missing graph associations](../installations/PHASE3.1.md) remain unchanged. The plain generator was tested with an isolated output and reopened 101 objects.

Before and after SHA-256 checks matched all 22,216 protected inputs and baseline products. This includes the raw data, reference photos, Phase 1 and 2 products, original property, legacy files, saved plans, backups, catalogue and original installation CAD and exports. The legacy generator was never run.

### Test commands and results

```bash
/usr/bin/python3 -B geodata/scripts/verify_site.py
/usr/bin/python3 -B installations/scripts/validate_installation.py
TEST_FREECAD=1 PYTHONPATH=geodata/scripts MPLCONFIGDIR=/tmp/highline-mpl /usr/bin/python3 -B -m unittest discover -s geodata/tests -v
QT_QPA_PLATFORM=offscreen TEST_FREECAD=1 /usr/bin/python3 -B -m unittest discover -s installations/tests -v
/usr/bin/python3 -B -m unittest discover -s models/tests -v
```

All 50 tests passed, including four Phase 2 checks, eleven Phase 4 tests, 31 installation tests and four legacy configuration tests. The Phase 1 inventory, parcel, full difference and map verifier and the installation CLI also passed. [Phase 4 tests](tests/test_phase4.py) cover layer extraction, true reprojection, rings and multipart polygons, self-intersection rejection, outliers, NoData, out-of-bounds inputs, tree estimates, manual persistence, invalid values, stale IDs, draping, publication rollback and native integration. A temporary [native fixture](tests/native_surroundings.py) checks a gable, hidden building, corrected canopy dimensions and thick fence segments on reopen. The self-intersection warning in that suite is expected.

[Complete property](processed/phase4/diagnostics/complete.png) · [Top](processed/phase4/diagnostics/top.png) · [Axonometric](processed/phase4/diagnostics/axonometric.png) · [Buildings](processed/phase4/diagnostics/buildings.png) · [Vegetation](processed/phase4/diagnostics/vegetation.png) · [Infrastructure](processed/phase4/diagnostics/infrastructure.png) · [Property tree](processed/phase4/diagnostics/tree.png) · [Rigging](../installations/exports/existing_permarig_with_surroundings/axonometric.png) · [Combined tree](../installations/exports/existing_permarig_with_surroundings/tree.png)

These are inspected **offscreen FreeCADGui** scenes rendered via Coin and Mesa EGL, plus Qt tree captures. Qt's offscreen widget and thumbnail GL context emitted warnings. A direct cold batch open could stall before Qt startup events were processed, including on the unchanged Phase 3.1 file. A separate shutdown probe encountered a Qt teardown crash. The successful standalone test runs Gui.updateGui before opening and processes deferred deletion after closing. The normal generation and validation paths passed. Interactive desktop navigation, thumbnails and other FreeCAD versions remain unverified.

### What to investigate next

The optional [comparison script](../installations/scripts/check_surroundings.py) reports nearby axis-aligned boxes within a 5 m review window. It tests point positions and samples schematic lines at intervals up to 0.25 m, with one box per draped segment, one per building part and one per vegetation or point envelope. Sample spacing alone can miss a minimum by up to 0.125 m. Unknown walls use base lines. Display heights influence candidate distances. Unresolved objects and surface margins are excluded. The A3, B1 and B2 guy paths reach estimated canopy boxes. A zero box distance can occur outside an actual crown. Neither these results nor an empty list establish a physical clearance. No sag, movement or equilibrium has been modelled.

Prioritize field checks along those corridors, the uncertain stem locations and fence breaks, the small shelters, the stepped roof at Steinbockweg 30 and the north sheet cut. Obtain survey dates, a municipal symbol key, verified vertical references, current canopy extents, installation control and termination measurements before more detailed clearance work.

**Attribution.** Stadt Innsbruck, [Naturstandskarte Innsbruck](https://www.data.gv.at/datasets/naturstandskarte-innsbruck?locale=de), CC BY. © Land Tirol, 2020-labelled DGM and DOM and 2025-labelled orthophoto. © BEV, cadastral snapshot 2025-04-01. See [Phase 1 licence and product links](README.md#provenance-and-reuse) for the matching CC BY 4.0 records. Changes include filtering, spatial selection, height sampling, coordinate conversion, terrain draping, simplified geometry, rendering and annotation. Image and survey accuracy, timing and exact vertical delivery remain separate from computational precision.
