# Hötting 1824 · Site editor and FreeCAD installation

Open a plan on the [Phase 2 property](../geodata/PHASE2.md), position towers and anchors, then inspect the straight connections. **Orthophoto placements and terrain elevations are approximate planning information.** The site has no surveyed installation coordinates in the supplied files. The editor makes no assessment of structural safety.

[Existing plan](configurations/existing_permarig.json) · [Tower catalogue](catalogue/tower_types.json) · [Implementation and test report](REPORT.md)

## From saved plan to FreeCAD

[Open the generated assembly](cad/existing_permarig.FCStd) · [Top view](exports/existing_permarig/top.png) · [Plate geometry and validation](PHASE3.1.md) · [Phase 3 architecture](PHASE3.md) · [Validation JSON](exports/existing_permarig/validation_results.json)

![Reopened installation over the Phase 2 drape](exports/existing_permarig/axonometric.png)

**The supplied configuration already has both towers and all twelve anchors placed.** Each tower has six separate guy references and one highline point. The guy points follow the revised schematic drawing. Inspect [Tower A](exports/existing_permarig/plate_A_top.png) and [Tower B](exports/existing_permarig/plate_B_top.png) before use. Connection status is independent of evidence for the hardware. This assembly is for geometric planning only.

1. Run `bash installations/scripts/edit_installation.sh` from the project root. Select a tower or anchor and choose **Edit** or **Place / move**. Edit a connection to change its endpoints. Leave uncertain attachments unresolved.
2. Choose **Review**, then **Save** (Ctrl+S). The generator only reads the saved JSON.
3. Choose **Installation → Generate FreeCAD Model**, or run the first command below. The menu refuses unsaved changes and offers to open the result through the desktop file association. The second command explicitly selects the same input, requires complete geometry and refreshes the screenshots.
4. Read the warnings. Open `installations/cad/existing_permarig.FCStd` with **File → Open** in FreeCAD. Use **Top** or **Axonometric** and **Fit all**. Toggle items with Space. Hide **Towers** and enable **Structural Reference** to see members and nodes. Enable **Attachment Points** for the local axes and reference locations.
5. For revisions, close the generated document, edit the plan, save, repeat generation and reopen. **Generated documents are derived artifacts.** Keep any manual CAD work in a separate file. There is no synchronization back to the editor.
6. For an alternative, use **Duplicate** (Ctrl+D), give it a new ID such as `variant_01`, then save to a separate file. Run the third command after creating that file. The result is `installations/cad/variant_01.FCStd`. **Save as** retains the old identity. Use a distinct ID or an explicit unused output for a different source path.

```bash
bash installations/scripts/generate_installation.sh
bash installations/scripts/generate_installation.sh installations/configurations/existing_permarig.json --strict --screenshots
bash installations/scripts/generate_installation.sh installations/configurations/variant_01.json
```

The Linux generator needs system Python with NumPy, the Phase 2 products, the legacy model and exports, and Conda's `freecad_env`. Use `CONDA_EXE` if Conda is outside PATH. No GIS libraries or external CAD references are required to view the result. The separate editor uses system GDAL, Matplotlib and PyQt5.

| Option | Effect |
|---|---|
| `--output /tmp/study.FCStd` | Choose an output. Nondefault paths use a sibling `study.exports/`. Existing documents must match both ID and source path. |
| `--strict` | Stop for incomplete geometry, including planning markers. Warnings such as provisional evidence are retained. The default allows explicitly reported omissions. Invalid inputs block both modes. |
| `--bungees-mm 2200 2600` | Start and end display lengths in mm. Default 2500 each. Both values must lie in the legacy 1800–4000 interval and leave positive central webbing. |
| `--guy-solids --guy-diameter-mm 8` | Add optional display cylinders around the exact guy edges. The fallback applies to unknown diameters only. |
| `--screenshots` | Capture the reopened FreeCADGui scene via Mesa EGL. Run again after edits to refresh PNGs. Only a report with `views` records a fresh capture. |

For a per-span illustration, the optional schema 1 field `planning_metadata.schematic_bungees_mm` accepts a pair such as `[2000, 3000]`. It overrides the command default for that span. Use `null` at a particular end to omit its bungee. The editor preserves this optional metadata. Neither generation nor display settings change the saved plan. Straight distances and the illustrated webbing section cannot establish actual installed or unstretched length.

Inspect `installations/exports/<safe-id>/` for `resolved_geometry.json`, `structural_nodes.csv`, `structural_elements.csv` and `validation_results.json`. These files describe the last successful run. A failed build leaves the previous CAD document in place. Check the command exit code and source hash before using older results.

## Include the Phase 4 surroundings

[Combined FreeCAD installation](cad/existing_permarig_with_surroundings.FCStd) · [Complete scene](exports/existing_permarig_with_surroundings/complete.png) · [Site configuration, tutorial and validation](../geodata/PHASE4.md)

Run the site command once or after editing surroundings. Reuse that property for installation changes.

```bash
bash geodata/scripts/generate_surroundings.sh
bash installations/scripts/generate_installation.sh installations/configurations/existing_permarig.json --with-surroundings --strict --screenshots
```

The optional `--with-surroundings` flag selects the enhanced property, checks the saved context against its resolved snapshot and adds `_with_surroundings` to the default output and export names. Without it, the standard generation command uses the original property. Select Surroundings, Buildings or Vegetation and press Space to toggle visibility. Heights and canopy envelopes are provisional. Fence and potential light heights are display assumptions. For the matching existing installation pair, run `/usr/bin/python3 -B installations/scripts/check_surroundings.py` to refresh the [regression and nearby box report](exports/existing_permarig_with_surroundings/context_check.json). These straight-line comparisons cannot establish physical clearance.

## Run the editor

From the repository root, in a graphical desktop session, use either command.

```bash
bash installations/scripts/edit_installation.sh
/usr/bin/python3 -B installations/scripts/site_editor.py installations/configurations/existing_permarig.json
```

The wrapper also accepts a JSON path relative to the current directory or an absolute path. With no argument both commands open the existing permarig. Use system Python, which supplies NumPy, GDAL, Matplotlib and the PyQt5 binding for its QtAgg backend. Editing alone requires neither FreeCAD nor Conda. The existing Phase 2 products must be present. No site generation runs at startup.

![Historical Phase 2.1 view before registration, captured in offscreen Qt](exports/editor.png)

## Positioning and editing controls

1. **Identify A and B.** The gold line outlines KG 81111, parcel 1824. Use the toolbar magnifier and pan tool to inspect the image. Home restores the full crop. Confirm tower identity and base locations against site knowledge or field records. A thin elevated feature can appear displaced in an aerial image. It cannot reliably identify either base or tell A from B. Leave uncertain locations blank.
2. **Place the towers.** Turn off pan and zoom. Select row A, press **Place / move**, then left-click the map once. Repeat for B. Esc cancels placement. Ordinary map clicks select objects. Blue squares mark towers, arrows show local +X and the footprint appears at actual scale when defined. Zoom in to see the small truss envelope. Any map placement sets `orthophoto_estimate` and clears the previous uncertainty. A new tower starts at 0°. Both saved towers have 70° yaw.
3. **Refine positions.** Double-click a row or choose **Edit**. Enter local X and Y in **millimetres**, set yaw and elevation mode, then choose the source and uncertainty. Numeric XY edits default to `user_defined` and clear stale uncertainty. Supply a measurement source only with evidence. Enter the observation date, reference and uncertainty interpretation in Notes. Clear both coordinates and use `unassigned` to remove a placement.
4. **Place anchors** A1.0, A1.1, A2, A3, A4.0, A4.1 and B1–B6 the same way, using independent evidence for each. Orange circles identify anchors. The schematic and CAD ground coordinates supply no registration.
5. **Review connections.** Select AB and each guy by row or click a visible line. Use the row list for coincident objects. Green marks spans, cream marks guys and pink highlights the selection. Dashed lines signal incomplete geometry or unresolved connections. The display can connect to a tower centre as a visual fallback for an unknown attachment. Calculations leave the corresponding endpoint unavailable. A missing horizontal position suppresses that line. Toggle neighbours, spans and guys below the map. **Review** lists all warnings and incomplete entries.
6. **Save** with Ctrl+S. This updates the open JSON. Use **Installation → Save as** (Ctrl+Shift+S) for another filename with the same installation identity. Saving uses a temporary file in the destination directory, flush, fsync and atomic replacement. An asterisk marks changes. New, Open and Close check for unsaved work. The editor refuses configuration writes into geodata, models or the catalogue.
7. **Duplicate** (Ctrl+D) for future planning. Supply a distinct ID and name. The copy starts without a file path. Save it under a new filename. **Compare** (Ctrl+K) reads a second saved plan alongside the current in-memory one and matches objects by kind and ID. It shows local XYZ, tower type and rotation, connection endpoints and straight 3D distances. A rename appears as an absence on either side.
8. **Add Tower C** with **+ Tower**. Choose `planning` for unknown geometry or a specific catalogue type for an explicit hypothesis. Leave XY blank and click the map after accepting, or enter coordinates directly. Use **+ Highline** to create AC. Choose A and C independently and select the attachment at each end. Choose **Unresolved** where no definition exists. Keep AB intact. For a future A with two defined offsets, add a separate planning type to the catalogue as described below, then assign each connection explicitly.

**Installation → New** (Ctrl+N) starts empty. **Open** (Ctrl+O) switches files. **Details** edits the installation metadata. **+ Anchor** adds an independent point. **+ Guy line** selects a tower, attachment and anchor. Multiple lines can share any tower, attachment or anchor. Edit a connection to redirect it. Renames propagate to all references. Delete lists blocking references before any removal. Redirect or delete those lines first. To change to an incompatible tower type, edit the listed line ends to **Unresolved**, change the type, then assign the new attachments.

![Offscreen Qt window showing a fictional placement test. All locations in this image are synthetic.](exports/synthetic.png)

*The second screenshot uses fictional inputs only. No test placements were saved to the existing plan.*

## Files and schema 1

| Location | Role |
|---|---|
| `configurations/*.json` | One independent installation per file |
| `catalogue/tower_types.json` | Shared local dimensions and named offsets |
| `scripts/installation_geometry.py` | Phase 2 access, yaw transforms and straight segments |
| `scripts/installation_config.py` | Schema checks, editing, resolution and atomic persistence |
| `scripts/site_editor.py`, `scripts/edit_installation.sh` | Desktop editor and launcher |
| `scripts/validate_installation.py` | GUI-independent CLI and resolved JSON output |
| `tests/`, `exports/`, `cad/` | Regression tests, snapshots, CSV references and generated documents |

The root contains integer `schema_version` 1, nonempty `id` and `name`, text `description`, optional `notes`, `site_id` and `coordinate_system`, plus four arrays below. Use distinct installation IDs for alternatives. Save As retains the ID. There is no global registry. Object IDs are nonempty strings unique across all four arrays in one file. Unknown planning metadata is retained.

```json
{
  "site_id": "KG81111_GNR1824",
  "coordinate_system": {
    "frame": "geodata/model_config.json",
    "epsg": 31254,
    "origin_m": [77700, 235850, 577],
    "units": "mm",
    "rotation_units": "deg"
  }
}
```

| Collection | Fields besides id |
|---|---|
| `ground_anchors` | `position` with `x_mm`, `y_mm` both numbers or both null. `elevation_mode`, `elevation_offset_mm`, `position_source`. Optional `manual_z_mm`, nonnegative `position_uncertainty_mm`, `notes`. |
| `towers` | Same point fields plus `tower_type`, `rotation_deg` and optional `attachment_layout`. |
| `highlines` | `start` and `end` each contain `tower_id`, `attachment_id`. Optional positive `nominal_base_mm` and `installed_webbing_mm` or null. |
| `guy_lines` | `tower_id`, `attachment_id`, `anchor_id`. |

Both connection kinds accept `description`, `planning_metadata` and `status` (planning by default, provisional, unresolved or confirmed). A null attachment denotes an open decision. Connection status is independent of evidence for the attachment itself.

Position sources are `unassigned`, `orthophoto_estimate`, `user_defined`, `field_measurement` and `surveyed`. Only unassigned objects have null XY. Placement evidence, rotation, terrain and manual Z are independent. In terrain mode local Z equals the Phase 2 DGM sample plus `elevation_offset_mm`. Manual mode uses `manual_z_mm` directly and retains the inactive offset. Moving an object resamples the DGM and preserves manual Z. Derived elevations stay out of the installation file.

## Revised line plan and legacy CAD correspondence

The [revised Lineplan.svg](../models/digital_twin/drawings/Lineplan.svg) defines six individual guys per tower, twelve anchor records and one highline AB. The copy under `measurements_analysis/` predates the revision. The [legacy CAD configuration](../models/config/ground_anchors.json) and [Phase 2.1 backup](backups/existing_permarig.phase-2.1.json) still use the grouped IDs.

| Legacy anchor | Current anchors | Current guy IDs | Earlier provisional local attachment |
|---|---|---|---|
| A1 | A1.0, A1.1 | Guy_A1.0, Guy_A1.1 | `guy_neg_x_pos_y` |
| A4 | A4.0, A4.1 | Guy_A4.0, Guy_A4.1 | `guy_neg_x_neg_y` |

Keep the full IDs as strings, including trailing zeros. The table documents the earlier mapping. The saved plan supersedes it and gives each anchor an independent coordinate. Separate records do not establish independent foundations. The drawing supplies the schematic plate arrangement only. The saved plan supplies all site positions.

## Top plate layouts

The current plan selects `lineplan_A` and `lineplan_B` on the same legacy stack. Select a guy to see the attachment label and [a local plate preview](exports/plate_editor.png). Gold highlights the selected point. Choose **Edit** to change it. The editor warns when a guy uses a highline-only point. Select **Edit** on a tower to choose a different layout. Resolve incompatible assignments before switching.

In [tower_types.json](catalogue/tower_types.json), each type may define `attachment_layouts` keyed by layout ID. Each layout contains a name and a complete attachments dictionary. A tower without a layout uses the default dictionary. For an independent design copy a layout under a new ID, edit individual local `xyz_mm`, label, status, role and source entries, then reopen the editor. See the [Phase 3.1 report](PHASE3.1.md) for all coordinates and SVG derivations.

The current strict build reports twelve provisional points and twelve unresolved structural associations. The legacy graph has no matching guy nodes. The new references are geometric markers only. Mechanical verification remains open.

## Catalogue and local geometry

The catalogue uses `schema_version` 1, `local_frame` set to `base_centre_xyz_up_mm`, and a `types` object keyed by unique type ID. The pivot is the base centre. Each type records `name`, `geometry_status` (legacy_cad or planning), `height_mm` including the top plate, `footprint_mm` as local X and Y widths, `cad_reference`, `attachments` and `notes`. Unknown dimensions may be null.

* **legacy_12m** reproduces the configured H34V 3 m + 4 m and X34V 5 m stack and 20 mm top plate. The 290 × 290 mm nominal truss base envelope differs from the 350 × 350 mm top plate. The two highline choices are the legacy A (+175, 0, 12020) and B (−175, 0, 12020) mm offsets. They describe the two CAD alternatives. Simultaneous physical availability on one tower is unverified. The four earlier guy offsets (±175, ±149, 12020) mm remain in the default layout for compatibility. See [legacy assumptions](../models/docs/assumptions.md).
* **planning** provides a generic marker without dimensions or attachments. To define a new type, copy this entry under a new key in the catalogue, edit dimensions by hand and restart the editor. Set `geometry_status` to `planning` and keep `cad_reference` null. Use new IDs when revising geometry so saved alternatives remain reproducible. Each named attachment contains `xyz_mm` as three local numbers or null, and `status` chosen from `legacy_cad`, `provisional`, `planning`, `confirmed`. For example, two pending points can be recorded as follows.

```json
{
  "span_one": {"status": "planning", "xyz_mm": null},
  "span_two": {"status": "planning", "xyz_mm": null}
}
```

The map uses local metres, +X east, +Y north, +Z up. The Phase 2 [site coordinate module](../geodata/scripts/site_coordinates.py) converts EPSG:31254 projected E, N and elevation H in metres to local XYZ millimetres and back. The configuration checks its stored frame against that origin. The legacy installation's nominal highline X axis remains separate.

The north-first 490 × 730 RGB array comes from the cropped GeoTIFF at 0.20 m per pixel. The editor uses the projected outer pixel edges and equal aspect. Local bounds are X 17–115 m and Y −1–145 m. The 2020 DGM sampler interpolates the existing NW–SE triangles. It returns no ground estimate outside coverage or over missing data. The 2025 orthophoto and earlier terrain can differ. The exact height datum of the delivery still needs confirmation before combining field heights.

Yaw is counterclockwise from site +X about +Z. Apply `Rz(yaw) × local + base` in millimetres. Invert by subtracting the base and rotating by negative yaw. Grid azimuth runs clockwise from north. A connection uses horizontal run, signed endpoint ΔZ (end minus start), and the hypotenuse of run and ΔZ. Guy inclination uses atan2(ΔZ, run) from tower to anchor, so a descending guy is negative. Vertical segments have no grid azimuth. Coincident endpoints have no inclination. For highlines the inspector distinguishes base and attachment distances, each horizontal and 3D. A nominal spacing comparison subtracts the stored nominal from the horizontal base distance. No placement is rescaled. Installed webbing length remains unavailable until supplied explicitly.

## Validation and CAD access

```bash
/usr/bin/python3 -B installations/scripts/validate_installation.py
/usr/bin/python3 -B installations/scripts/validate_installation.py --json installations/configurations/existing_permarig.json
QT_QPA_PLATFORM=offscreen /usr/bin/python3 -B -m unittest discover -s installations/tests -v
```

Errors block loading or committing an edit. Examples include a mismatched schema, unit or frame, duplicate IDs, an unknown type, missing tower or anchor, invalid source, invalid mode or nonfinite number. The CLI exits 1 on invalid input. Warnings cover parcel or DGM limits, provisional points and connections, and planning types. Incomplete items include unassigned locations, unavailable elevations, missing dimensions, unresolved attachment IDs or coordinates, unresolved lines and unavailable endpoints. Warnings and incomplete items remain saveable and return exit 0. Review them before consuming the data.

Use the API from a Python process with NumPy and `installations/scripts` on its module path. GDAL is imported only for the photo. The CLI JSON also supports a separate CAD process.

```bash
PYTHONPATH=installations/scripts /usr/bin/python3 -B - <<'PY'
from installation_config import Installation
from installation_geometry import site, tower_to_site, site_to_tower

plan = Installation.load()
for tower in plan.data["towers"]:
    key = tower["id"]
    print(key, plan.types[tower["tower_type"]]["name"], tower["rotation_deg"])
    print(plan.positions[key], plan.ground[key], plan.attachments[key])
print(plan.lines["AB"], plan.issues)
PY
```

Treat snapshots as read-only. `edit`, `moved`, `remove` and `duplicate` return new validated snapshots. `save(path)` persists the source record. `positions` includes tower bases and independent anchors. An unassigned position is None, and known XY may have a missing Z. `attachments` is keyed by tower then attachment. `lines` contains directed endpoint geometry, status of referenced points, and the separate `bases` segment for each highline. Topology and status remain in `data`. Inspect `issues` before using any coordinate. The generator uses the same `resolved()` snapshot as the JSON validator, with additional CAD diagnostics and display settings. No sag, loads or simulations are calculated.

Imagery and elevation © Land Tirol, cadastre © BEV, CC BY 4.0. Screenshots show the Phase 2 crop with local axes, boundary and editor overlays. See [source records and limitations](../geodata/README.md#provenance-and-reuse).

## Recessed towers for FEM 2

The [recessed variant](configurations/fem2_permarig.json) keeps the original XY positions, yaw, anchor coordinates and full truss lengths. Both tower elevation offsets are −300 mm. Its optional `bottom_plate` object drives the H34V plate and connector geometry. [Open the assembly](cad/fem2_permarig.FCStd), inspect the [exposed foot](exports/fem2_permarig/recess.png) and [isolated plate](exports/fem2_permarig/bottom_plate.png), or see [FEM2.md](../reports/FEM2.md) for bearing, clearance and contact assumptions. The source terrain remains intact. The close-ups hide terrain for inspection.

```bash
bash installations/scripts/generate_installation.sh installations/configurations/fem2_permarig.json --strict --screenshots
```

The original plan and default generator targets remain the FEM 1 reference.
