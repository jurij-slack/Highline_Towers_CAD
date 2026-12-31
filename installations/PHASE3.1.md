# Phase 3.1 · Individual top plate attachments

[FreeCAD assembly](cad/existing_permarig.FCStd) · [Installation view](exports/existing_permarig/axonometric.png) · [Configuration](configurations/existing_permarig.json) · [Phase 3 backup](backups/existing_permarig.phase-3.json) · [Resolved geometry](exports/existing_permarig/resolved_geometry.json) · [Validation](exports/existing_permarig/validation_results.json)

The corrected installation has six individual guy points and one highline point on each plate. The twelve guys previously used `highline_pos_x`. Each now uses the matching `guy_<anchor ID>` point. AB retains its two original references. **All twelve guy locations are provisional schematic coordinates.** Their mechanical associations remain unresolved.

## Review the reopened plates

These top views look along local −Z with local +X to the right and +Y up. The camera follows yaw. The site and towers retain their original placements. Labels are projected from the saved CAD marker vertices. Teal marks guys and pink marks AB. The four unlabelled holes on each plate are the existing physical CAD cutouts.

![Tower A labelled FreeCAD top view](exports/existing_permarig/plate_A_top.png)

[Tower A oblique close-up](exports/existing_permarig/plate_A.png) · [Tower A diagram without rigging](exports/existing_permarig/plate_A_diagram.png)

![Tower B labelled FreeCAD top view](exports/existing_permarig/plate_B_top.png)

[Tower B oblique close-up](exports/existing_permarig/plate_B.png) · [Tower B diagram without rigging](exports/existing_permarig/plate_B_diagram.png)

## Coordinates and directed straight lengths

All XYZ values are tower-local millimetres. Guy XY comes from the indicated path in the [revised Lineplan.svg](../models/digital_twin/drawings/Lineplan.svg). AB uses the [legacy CAD offsets](../models/config/geometry.json) confirmed by the edge arrangement of path5. Z is the CAD top surface in every case. No coordinates in this table are field measurements.

| Connection | Current attachment | Local X | Local Y | Local Z | XY source and status | 3D length m |
|---|---|---:|---:|---:|---|---:|
| Guy_A1.0 | `guy_A1.0` | -175 | 175 | 12020 | path3 · provisional | 17.3794 |
| Guy_A1.1 | `guy_A1.1` | -19.99 | 175 | 12020 | path3-6 · provisional | 18.6170 |
| Guy_A2 | `guy_A2` | 175 | 175 | 12020 | path6 · provisional | 15.2144 |
| Guy_A3 | `guy_A3` | 175 | -175 | 12020 | path7 · provisional | 16.8134 |
| Guy_A4.0 | `guy_A4.0` | -19.56 | -175 | 12020 | path4-5 · provisional | 18.0884 |
| Guy_A4.1 | `guy_A4.1` | -175 | -175 | 12020 | path4 · provisional | 18.0258 |
| AB at A | `highline_pos_x` | 175 | 0 | 12020 | CAD A · legacy | 50.6909 |
| Guy_B1 | `guy_B1` | -175 | 175 | 12020 | path8 · provisional | 15.5831 |
| Guy_B2 | `guy_B2` | 175 | 175 | 12020 | path10 · provisional | 17.2201 |
| Guy_B3 | `guy_B3` | 175 | 32.62 | 12020 | path11 · provisional | 15.4498 |
| Guy_B4 | `guy_B4` | 175 | 6.22 | 12020 | path12 · provisional | 15.5188 |
| Guy_B5 | `guy_B5` | 175 | -175 | 12020 | path13 · provisional | 17.5315 |
| Guy_B6 | `guy_B6` | -175 | -175 | 12020 | path9 · provisional | 16.9657 |
| AB at B | `highline_neg_x` | -175 | 0 | 12020 | CAD B · legacy | 50.6909 |

AB is a single span. The two rows identify its endpoints. Both 2500 mm schematic bungees and the 45690.882 mm central section are unchanged. Display precision is for reproducible comparisons only.

## Reading the SVG

The revised drawing contains two untransformed 10 × 10 rectangles under an untransformed layer. Their centres are (50.167366, 44.919350) and (162.565220, 44.626030) in SVG units. The [drawing test](tests/test_lineplan.py) reads the actual cubic paths, resolves relative commands, and applies the translation (−19.738518, −4.0899631) on paths 3, 4, 6 and 7. It checks the labelled guy ends against the assignments in the table. The tower end is the initial move of each guy path. Path5 runs from A to B.

For SVG point (u, v) and rectangle centre (cx, cy), the nominal plate mapping is X = 35(u − cx) and Y = 35(cy − v) mm. The sign reversal accounts for SVG Y increasing downwards. The path starts do not align exactly with the drawn edges. I interpreted coordinates within 0.4 drawing units of a rectangle side as that edge, using its exact ±175 mm coordinate. This tolerance covers the stroke and endpoint scatter in this drawing. I retained each remaining along-edge coordinate to 0.01 mm. It is a visualization convention specific to this drawing.

* A1.1 and A4.0 start at u = 49.596218 and 49.608439. Both lie just left of the edge midpoint. Their positions are about 155 mm from the adjacent left corners. Moving them closer would change the proportions in the SVG.
* B3 and B4 start at v = 43.693973 and 44.448417. Both are above the right-edge midpoint, with B3 26.40 mm above B4. B4's outgoing path slopes down.
* Path5 would map to approximately (+171.85, +4.28) and (−179.44, +2.77) mm. The specified edge centres preserve the exact saved AB endpoints.
* The existing plate is 350 × 350 × 20 mm. It spans Z = 12000 to 12020. Its four Ø12 mm holes are centred at (±149, ±149) mm. The eight corner guy references use (±175, ±175) mm, while the legacy guy offset nodes use (±175, ±149) mm. These locations serve separate purposes. No hardware, holes or plate solids were added or moved.

## Configuration, editing and structural limits

The [catalogue](catalogue/tower_types.json) keeps one `legacy_12m` geometry model with two complete `attachment_layouts`. The two tower records select `lineplan_A` and `lineplan_B` via `attachment_layout`. Omitting the key retains the default points for older plans. A named layout only resolves its own points. The generator iterates the selected definitions, independent of tower names and connection counts.

Each layout point has its own `xyz_mm`, label, role, source and status. Edit these fields in the catalogue and restart the editor. Copy the layout under a new key for an independent variant. Keep the provenance current when changing coordinates. Regeneration reads the catalogue and leaves user changes intact. The SVG is a reference for the initial mapping and tests.

The [editor](exports/plate_editor.png) displays local axes and available points when selecting a tower or guy. Gold highlights the selected point. **Edit** on a tower selects its layout. **Edit** on a guy selects its named point and previews the choice. A highline-only assignment produces a warning in the form, inspector, validator and generation pipeline. A layout change that invalidates existing assignments requires first setting those ends to unresolved.

The JSON fields `attachment_definitions` and `attachments_mm` give active local definitions and transformed coordinates keyed by tower and attachment. The report includes distances to plate geometry and the reopened bore references. All fourteen points lie on the plate in CAD. Each new guy point has an empty list of coincident graph nodes and a null mechanical association. The AB points coincide geometrically with A/N00127 and B/N00258. Those existing idealized graph offsets do not establish verified load transfer. No nodes, rigid links or constraints were added. There are 12 provisional-coordinate warnings and 12 missing-node warnings. No intended geometric connections are incomplete.

## Reproduction and validation

From the repository root, run

```bash
bash installations/scripts/generate_installation.sh installations/configurations/existing_permarig.json --strict --screenshots
TEST_FREECAD=1 QT_QPA_PLATFORM=offscreen /usr/bin/python3 -B -m unittest discover -s installations/tests -v
```

* All 31 tests passed, including transformed SVG endpoints, assignment and ordering, yaw 0°, 90°, −37° and 70°, local edits, warning behaviour, editor interaction, variants and native round trips. Geometry checks include every directed edge endpoint, the drilled plates and all physical member placements.
* The strict run saved and reopened 101 objects in FreeCAD 26.3.0. The archive is 6,097,932 bytes. Native generation took 4.85 s, reopen 0.91 s and checks 0.95 s. Captures used the reopened FreeCADGui scene with offscreen EGL and Qt labels. Interactive desktop operation was not tested.
* Reversing the two new layout references and twelve changed attachment IDs reproduces the entire backed-up JSON. User notes and statuses, including historical descriptions, remain as saved. Backup SHA-256 is `adc947e632f223461b7abaf6a14e9159951b272a7e92539f55d67c0cbe82f72b`. The corrected JSON digest is `054cb8c36fd1b3ff359d3e780a388514a1450bb4f516e0b645a28b0b4c9e440d`.
* All fourteen site coordinates and terrain samples match the Phase 3 export exactly. A remains at (60789.158, 56666.269, 366.149) mm and B at (76046.953, 105372.688, 229.241) mm, both at 70°. All twelve guy ground endpoints and the complete AB line record match.
* Comparing the previous and regenerated archives found 45 byte-identical shared shape entries, including all 20 tower compounds, 12 anchor markers and three AB components. The twelve changed shared shape entries were the guy edges. The attachment markers were regenerated. Both structural CSVs are byte-identical, retaining 262 nodes and 498 elements. Site mesh and embedded scene signatures matched.
* Before and after manifests matched for 22,189 files under models and geodata. No legacy or geographic model was regenerated.

The next evidence needed is measured termination positions and the actual plate and hardware load path. This model documents schematic placement only. Imagery and elevations © Land Tirol, cadastre © BEV, CC BY 4.0. See the [source records](../geodata/README.md#provenance-and-reuse).
