# Phase 2.1.1 · Revised line plan

The [updated installation](configurations/existing_permarig.json) has two towers, twelve anchors, twelve individual guys and one highline. See the [legacy ID mapping](README.md#revised-line-plan-and-legacy-cad-correspondence) and [original configuration](backups/existing_permarig.phase-2.1.json). The four new anchors have no assigned positions. Each pair shares a provisional catalogue offset pending physical confirmation. Schema 1, the catalogue and editor code are unchanged.

All 16 installation tests passed, including the three-tower fixture, JSON export and offscreen Qt selection, editing, annotation and comparison of the decimal IDs. The updated screenshots show the revised topology. The original report below records the earlier configuration and test results.

## Phase 2.1 · Original implementation report

## Outcome

The [site editor](scripts/site_editor.py) edits independent installations over the existing Hötting 1824 property. It supports point placement and numeric editing, attachment selection, shared anchors, arbitrary tower and connection counts, terrain and manual base elevations, line measurements, validation, atomic saves, duplication and side-by-side comparison. The [operator guide](README.md) includes controls, the [schema](README.md#files-and-schema-1), catalogue editing and the [CAD handover API](README.md#validation-and-future-cad-access).

All new files are under `installations/`. No existing file was changed.

| New files | Purpose |
|---|---|
| [existing_permarig.json](configurations/existing_permarig.json), [tower_types.json](catalogue/tower_types.json) | Version 1 installation and tower catalogue |
| [installation_config.py](scripts/installation_config.py), [installation_geometry.py](scripts/installation_geometry.py) | GUI-independent validation, editing and resolved geometry |
| [site_editor.py](scripts/site_editor.py), [edit_installation.sh](scripts/edit_installation.sh), [validate_installation.py](scripts/validate_installation.py) | Interactive editor, launcher and command-line validation |
| [test_installation.py](tests/test_installation.py), [test_editor.py](tests/test_editor.py) | Numeric, configuration and simulated GUI regressions |
| [editor.png](exports/editor.png), [synthetic.png](exports/synthetic.png) | Offscreen window captures with unplaced and fictional points |
| [README.md](README.md), [REPORT.md](REPORT.md), `cad/.gitkeep` | Operating instructions, report and reserved directory |

## Registration and decisions

* The existing file has A, B, AB, ten independent anchors A1–A4 and B1–B6, and ten schematic guy records. All twelve locations start unassigned. Both rotations start at 0° pending registration. The legacy 50 m spacing is only a comparison value for AB. Neither legacy XY nor visible image features supplied base positions.
* The catalogue represents the CAD stack as one `legacy_12m` type, 12,020 mm overall including the top plate, with a nominal 290 mm square base. Two highline alternatives and four provisional guy offsets retain the configured local coordinates. Equal offsets share a name while each connection keeps a separate ID. CAD agreement establishes no as-built dimensions. A1 and A4 retain one unresolved record apiece pending individual terminations. Additional lines and the other guy assignments need field confirmation.
* The second type, `planning`, has no CAD reference, dimensions or attachment coordinates. Additional types are configured in the shared catalogue. The two-offset future scenario uses a synthetic fixture only in tests. No reinforced tower design was assumed.
* The UI uses the installed QtAgg backend, explicit select-then-click placement and a row for every object. The object list supports overlapping and unplaced items. Ctrl+S saves the open plan. Ctrl+D creates a separate identity with no output path. Ctrl+K compares against a saved file by object kind and ID. Schema 1 stores only source fields. Elevations and segments are recomputed on load and edit. The copy of the frame in the JSON guards against accidental re-registration.
* Unknown attachments remain incomplete and editable. A dashed centre fallback is only a map cue. Unknown Z permits horizontal calculations. Guy inclination is signed from tower to anchor. The parcel test uses the known convex Phase 2 outline. A future nonconvex property would need a different containment test.

## Verification

System Python 3.12.3 was used with bytecode writes disabled. No packages, FreeCAD environment or graphics runtime were changed.

| Check | Result |
|---|---|
| `/usr/bin/python3 -B -m unittest discover -s installations/tests -v` | 14 passed. Eleven non-GUI tests cover legacy agreement, synthetic A–B and A–C, rotations and inverse transforms, projected coordinates, image edges, terrain triangle sampling, manual elevations, offsets, coverage, segment values, editing, invalid data and persistence. Three offscreen Qt tests cover the editor. |
| Default validator and `--json` | Successful. 18 warnings and 25 incomplete entries, including the unassigned locations, unavailable segments, provisional offsets and unresolved pairs. No schema or object reference errors. |
| QtAgg window and launcher | Offscreen startup, event loop and clean close succeeded through the Python entry point. The shell launcher accepted the explicit path and remained open until the smoke-test timeout. The comparison window showed 23 object rows. |
| Qt simulated interaction | Passed map clicks, selection, pan and zoom guards, Esc, edits, renaming, manual Z retention, layers, connection dialogs, deletion guards, dirty close cancellation, duplication, save, new and reopen. Tests substituted file picker responses and confirmation choices. |
| Phase 1 verifier | Passed inventories, parcel geometry, difference grid and six map checks. |
| Phase 2 | Four unit tests passed. Called `check_mesh` for both surfaces, `check_boundary`, `check_photo` and `check_diff` directly from the existing validator to avoid rewriting its output. Results matched the saved geometry report exactly. Maximum ground interpolation residual was 8.89 × 10⁻⁹ mm across 114,464 triangles. |
| Legacy and preservation | All four legacy configuration tests passed. Read both FCStd archives and their document XML without regenerating either. The existing property retains its reserved Installation group. Sorted SHA-256 manifests matched across all 22,189 files under geodata and models, including raw data, measurements, scripts, CAD, exports and validation records. |

Both manifests were produced with `find models geodata -type f -print0 | sort -z | xargs -0 sha256sum`. The SHA-256 of each manifest was `e1899c3fa63e7a12851cf3f0148877332dd0a13db196373b233c126054c4183e`.

## Limits and next phase

The desktop X display was inaccessible. **GUI checks used real Qt widgets and the Matplotlib canvas offscreen with simulated input.** Physical desktop interaction, native file dialogs and live desktop rendering remain untested. Qt reported offscreen size-hint warnings. Neither the geographic generation pipeline nor a FreeCAD generator was rerun. The earlier property and legacy CAD documents remain unchanged.

Next, collect and reconcile base and anchor observations, datum, yaw, attachment evidence and guy counts. Test the editor on the target desktop. Then use resolved configurations for a separate, read-only placement preview in FreeCAD. Keep missing or provisional endpoints visibly identified and preserve the original property and legacy model.
