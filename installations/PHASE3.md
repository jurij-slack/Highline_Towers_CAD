# Phase 3 · FreeCAD installation for Hötting 1824

> **Historical Phase 3 results.** [Phase 3.1](PHASE3.1.md) supersedes the attachment assignments, counts and guy lengths below. The linked assembly, exports and screenshots show the current revision. The [original configuration](backups/existing_permarig.phase-3.json) is preserved.

[Generated FCStd](cad/existing_permarig.FCStd) · [Edit and regenerate](README.md#from-saved-plan-to-freecad) · [Saved input](configurations/existing_permarig.json) · [Resolved JSON](exports/existing_permarig/resolved_geometry.json) · [Run report](exports/existing_permarig/validation_results.json)

The strict run produced two complete truss towers, twelve centred ground references, twelve hidden attachment references, one highline assembly and twelve individual guys. All requested installation endpoints resolved. No planning placeholders or omitted lines were necessary. All fourteen ground positions fell inside the parcel and DGM coverage. The numeric configuration fields supersede the older “awaiting registration” notes. The geometry is for planning. No field verification or structural analysis has been performed.

**Review the guy terminations before further work.** All twelve saved guys reference `highline_pos_x`, including those on B. The highline itself uses A positive X and B negative X. The twelve saved choices differ from the legacy corner offsets. B's legacy plate graph contains no positive-X highline node. The generator reports these thirteen warnings, retains the saved endpoints and adds no rigid link. A confirmed editor record does not verify physical availability.

[Axonometric](exports/existing_permarig/axonometric.png) · [Top](exports/existing_permarig/top.png) · [Guy detail](exports/existing_permarig/guys.png) · [Tower](exports/existing_permarig/tower.png) · [Plate](exports/existing_permarig/plate.png) · [Tree](exports/existing_permarig/tree.png) · [Structural reference](exports/existing_permarig/structure.png) · [Interface](exports/existing_permarig/interface.png)

## Saved positioning and straight lengths

| Tower | East X mm | North Y mm | Up Z mm | Yaw |
|---|---:|---:|---:|---:|
| A | 60789.158 | 56666.269 | 366.149 | 70° |
| B | 76046.953 | 105372.688 | 229.241 | 70° |

Horizontal base separation is 51040.332 mm. The nominal 50000 mm serves only for comparison. The table rounds the reproducible computations to 0.001 mm. This precision says nothing about survey accuracy. ΔZ is end minus start. Inclinations run from tower to anchor or A to B.

| ID | Horizontal mm | ΔZ mm | Straight 3D mm | Inclination ° |
|---|---:|---:|---:|---:|
| AB | 50690.697 | -136.908 | 50690.882 | -0.155 |
| Guy_A1.0 | 13147.897 | -11797.817 | 17665.098 | -41.902 |
| Guy_A1.1 | 14724.450 | -11719.180 | 18818.836 | -38.516 |
| Guy_A2 | 9523.629 | -11948.357 | 15279.488 | -51.443 |
| Guy_A3 | 11870.791 | -12011.410 | 16887.559 | -45.337 |
| Guy_A4.0 | 13880.756 | -11902.548 | 18285.132 | -40.613 |
| Guy_A4.1 | 13890.276 | -11942.308 | 18318.255 | -40.688 |
| Guy_B1 | 10663.007 | -11700.721 | 15830.559 | -47.657 |
| Guy_B2 | 12494.540 | -11967.409 | 17301.226 | -43.766 |
| Guy_B3 | 9762.648 | -11980.335 | 15454.376 | -50.824 |
| Guy_B4 | 9774.753 | -12053.175 | 15518.532 | -50.959 |
| Guy_B5 | 12927.344 | -11956.558 | 17608.961 | -42.766 |
| Guy_B6 | 12341.396 | -12025.866 | 17231.701 | -44.258 |

## 3A · Native tower reuse

The [catalogue](catalogue/tower_types.json) binds `legacy_12m` to [geometry.json](../models/config/geometry.json). The [adapter](scripts/tower_reference.py) checks this association, the stack height, nominal footprint and six named offsets. [build_cad.py](scripts/build_cad.py) reads [Highline_Permarig.FCStd](../models/models/Highline_Permarig.FCStd) once. The legacy script generates a whole installation and writes exports at import, so the generator never invokes it. STEP would lose the native member associations. No separate template file is needed.

Legacy A is already centred at the origin with zero yaw. The adapter checks this before copying the hollow tubes and drilled plate. Each instance has three native compounds per segment for chords, diagonals and transverse braces, plus a plate compound. These ten Part features preserve 132 individual tube solids and one plate solid. The ordered SourceMembers and MemberIds properties identify original solids and instance members. This trades individual feature editing for a smaller tree. The shapes remain unfused and retain the original overlapping tube ends.

* H34V lengths are 3000 and 4000 mm. X34V is 5000 mm. Interfaces occur at 3000 and 7000 mm. The 350 × 350 × 20 mm plate extends from 12000 to 12020 mm.
* The 290 mm nominal footprint is rounded. At 240 mm centres, the configured 48.3 and 51 mm chords imply 288.3 and 291 mm across the chords. Nothing was rescaled. The legacy 500 mm nominal pitch, 100 mm insets, weld intersections and plate links remain provisional.
* The six catalogue points match native markers after inverse placement and lie on the plate surface. The two highline alternatives are (±175, 0, 12020) and four provisional guy points are (±175, ±149, 12020) mm. These are edge references. The four 12 mm holes have centres at (±149, ±149), distinct from those references. Do not equate markers with drilled connections. See [source limitations](../models/docs/assumptions.md).

## 3B · Independent instances

[generate_installation.py](scripts/generate_installation.py) uses the editor's schema 1 loader and the validator's shared `Installation.resolved()` interface under /usr/bin/python3. It reads the [Phase 2 frame and terrain sampler](../geodata/scripts/site_coordinates.py). EPSG:31254 projected origin (77700, 235850, 577) m maps to local zero. X points east, Y north and Z up. The geographic datum limitations in [Phase 2](../geodata/PHASE2.md) still apply. The 2020 ground grid and 2025 orthophoto are approximate site evidence.

Each native Placement applies the configured counterclockwise yaw around +Z, then the resolved base translation, in mm. There is no terrain tilt or automatic facing. The current two bases and all anchors use triangle-interpolated DGM elevations with zero offset. Manual Z takes precedence in manual mode. Outside-parcel positions, coverage gaps and signed DGM offsets produce diagnostics. Missing coordinates stay unresolved. The original source records and attachment status remain available in CAD and JSON.

Each orange marker contains a vertex at the exact anchor and a centred 150 mm radius display sphere. It has no foundation meaning. The [revised drawing](../models/digital_twin/drawings/Lineplan.svg) confirms the decimal strings A1.0, A1.1, A4.0, A4.1 along with A2, A3 and B1–B6. No drawing or legacy ground positions enter placement. Hidden markers include local RGB axes. CAD names are sanitized and FreeCAD disambiguates collisions. Reference checks use stored IDs.

The generator iterates records and resolves each type separately. Planning types get only a labelled point and, when defined, their own transformed offsets. They count as incomplete even with known dimensions. An unsupported physical type fails. A future implemented type needs its own native adapter, pivot and structural definitions. Connections and site coordinates remain independent. No reinforced tower or distinct C model has been assumed.

## 3C · Straight connections

Each turquoise guy is a directed Part edge with its references, evidence, endpoints, distances and signed inclination. Optional cylinders use legacy nominal 8 mm for B2 and B5, 6 mm for B3 and B4 where the original identities match. Other guys use a configurable 8 mm display fallback. The named measurements under models are time series and do not supply installation coordinates. The generator makes no load or material inference from them.

Each highline group spans its selected points. The current orange end sections use 2500 mm each along the 3D unit direction. They leave 45690.882 mm of pink schematic Dyneema. The legacy bungee rest and maximum lengths are 1800 and 4000 mm. The illustrated 2500 mm is a display choice. Installed webbing and unstretched webbing lengths are both unknown. The [guide](README.md#from-saved-plan-to-freecad) covers asymmetric lengths and optional omitted ends. Zero-length lines, out-of-range bungees and overlaps fail. There is no sag, pretension, extension solution, force or energy calculation.

## 3D · Site and structural references

A test with a disposable copy returned “PropertyLinkList does not support external object” for a group link. Individual links to the mesh, image and highlight reopened with a second document and a relative source path. Moving the source broke all three links. The generator instead opens a private byte copy of the property, assigns a fresh FreeCAD UUID, populates its empty Installation group and saves a separate FCStd. Save As alone retained the property UUID and simultaneous opening stalled during testing. The independent UUID passed a renamed-file test with the original property open. No external document, Python view provider or image path is needed for viewing.

The original site groups remain at the top level. Both meshes, cadastral wire, embedded image and UVs, difference visualization, neighbours, lifts and metadata are retained. The saved view is axonometric. Ground, photo, parcel, trusses, anchors and connections start visible. DOM, neighbours, local markers, centrelines and nodes start hidden. The independently toggled layers also appear in the [tree](exports/existing_permarig/tree.png).

[Nodes](exports/existing_permarig/structural_nodes.csv) and [elements](exports/existing_permarig/structural_elements.csv) contain 131 nodes and 249 elements per supported tower. The adapter reads the legacy [export tables](../models/exports/), selects only beams and rigid links, retains the isolated base reference, and records support and interface names. Source node coordinates are inverse-transformed before instance placement. This removes the old B translation of 50000 mm. Local IDs remain intact. Global IDs prefix the instance and a slash. Cross sections refer to [cross_sections.csv](../models/exports/cross_sections.csv) and materials to [materials.json](../models/config/materials.json).

The physical stacks match, while the two legacy structural graphs differ in highline offset. An exclusively negative-X highline choice selects graph B. Other cases use A. Additional endpoints without matching nodes trigger warnings. Each graph retains its original rigid offsets even when unused by the new lines. No coincident nodes are merged, no cable graph is inferred and no mechanical coupling is added. Structural Reference contains separate edge and vertex compounds keyed to the CSV IDs. This is a geometric handover only.

## 3E · Reproduction and checks

Both commands ran from the repository root. The second produced the delivered file and all eight captures.

```bash
bash installations/scripts/generate_installation.sh
bash installations/scripts/generate_installation.sh installations/configurations/existing_permarig.json --strict --screenshots
```

System Python prepares the JSON and CSV snapshots. Conda runs FreeCAD 26.3.0 in `freecad_env`, with Qt offscreen. Each run builds in temporary directories, closes the candidate, then reopens it and runs [native validation](scripts/validate_cad_installation.py). Output requires the correct installation ID and source path. A changed input hash, invalid configuration, strict-mode omission, failed FreeCAD process or unsuccessful validation stops publication. The final FCStd replacement is atomic. Sidecar files are replaced individually before the CAD file. Check the report hash if publication itself is interrupted. The default and strict runs gave identical SHA-256 values for the resolved JSON and both CSVs. Archive timestamps, UUID and timings can differ.

| Delivered run | Result |
|---|---|
| Saved document | 6,094,734 bytes, 99 objects, no external links |
| Native generation including source loading and save | 4.735 s |
| Reopen and recompute | 0.905 s |
| Reopened checks | 0.943 s |
| Geometry | Valid compounds, individual member volume ratios, centroids, representative vertices, vertical axes, yaw, base, markers and 498 directed structural edges checked. Point and length tolerance 0.00001 mm. |
| Connections | All references, signed elevations, endpoint order, straight lengths, highline splits and continuity passed. |
| Site | Both meshes retain 57,721 vertices and 114,464 triangles each. DGM coordinate residual 0 mm and maximum DOM residual 0.000977 mm within 0.02 mm. All 1,096 boundary edges retained. Four embedded scene hashes matched Phase 2. |
| Persistence | Tree, styles, visibility, metadata and placements passed. A renamed standalone copy opened beside the source property. Independent toggles for towers, guys, highline and imagery passed. |

[Offscreen rendering](scripts/installation_views.py) used the reopened FreeCADGui scene, Pivy/Coin and the Phase 2 Mesa EGL context. The Qt tree and seven scene views were captured and visually inspected. Render plus PNG encoding took 0.065–0.654 s per view. The inaccessible X display prevented interactive responsiveness testing. Qt reported missing widget GL and thumbnail context, and Coin warned about GLX. The separate EGL renderer succeeded. Desktop navigation, OS file association and other FreeCAD versions remain untested. No runtime, driver, Flatpak or package changes were made.

### Regression evidence

```bash
TEST_FREECAD=1 QT_QPA_PLATFORM=offscreen /usr/bin/python3 -B -m unittest discover -s installations/tests -v
/usr/bin/python3 -B installations/scripts/validate_installation.py
/usr/bin/python3 -B geodata/scripts/verify_site.py
PYTHONPATH=geodata/scripts /usr/bin/python3 -B -m unittest discover -s geodata/tests -v
/usr/bin/python3 -B -m unittest discover -s models/tests -v
```

* All 25 installation tests passed, including simulated editor actions and a native round-trip test using temporary plans. Four original regressions initially assumed the saved positions were blank, rotations were zero or guys used the older offsets. The tests now compare against the loaded record and set synthetic corner geometry explicitly. The menu test mocks process launch and checks the unsaved guard. Native generation runs separately through the actual shell entry point.
* The native test rebuilt identical input, changed the tower position, yaw and manual elevation and moved one anchor. It checked independent objects, alternate bungees, optional cylinders, protected output, distinct UUIDs and a separate variant. A synthetic third instance reused the existing stack solely to exercise the loop. Its second highline shared A and an extra guy shared an anchor. A planning marker, missing anchor, and colliding sanitized IDs exercised partial output. Additional system tests varied positions, yaw and anchor independently and covered a fictional second type, missing Z, unresolved offsets, invalid references, unsupported geometry, protected paths and split lengths. Tests include 0°, 90° and non-cardinal yaw.
* The Phase 1 verifier passed inventories, exact parcel geometry, difference raster and six maps. All four Phase 2 utility tests and four legacy configuration tests passed. Direct calls to the existing Phase 2 validator's check_mesh for both grids, check_boundary, check_photo and check_diff matched the stored geometry report. No geographic or legacy rebuild ran.
* Sorted per-file SHA-256 manifests matched across all 22,192 files in geodata, models, installations/configurations, installations/catalogue and installations/backups. Manifest digest was `dc569e141c89583b7814afaedbcf2439042b623648f33df1ddfa143b00922855`. The saved configuration digest was `adc947e632f223461b7abaf6a14e9159951b272a7e92539f55d67c0cbe82f72b`.

### Next checks

Confirm the individual guy terminations and B's missing graph association against field evidence. Reconcile surveyed base and anchor positions, heights, datum, yaw, plate hardware and bracing before any engineering use. Separate foundation, cable mechanics and structural modelling require additional inputs.

Orthophoto and elevations © Land Tirol, cadastre © BEV, CC BY 4.0. Views show the Phase 2 crop and drape with CAD overlays. See [source and licence records](../geodata/README.md#provenance-and-reuse).
