# Highline permarig — preliminary FreeCAD model

Open [models/Highline_Permarig.FCStd](models/Highline_Permarig.FCStd) in FreeCAD. This is a preliminary model of two guyed towers, their plates, highline and bungees, with a separate structural-centreline group. The centreline group is hidden initially; turn it on and hide the solid tower groups to inspect it. Tube members and their matching beam elements have individual identifiers.

The CAD geometry and its exports pass the checks described in [docs/validation_report.md](docs/validation_report.md). This does **not** verify the physical installation or its structural safety. The 500 mm bracing pitch, end details and face orientations are provisional. The site drawing has no anchor coordinates; the configured positions and many attachments are invented for illustration. The two drawn lines toward each of A1 and A4 are not yet represented individually. See [docs/data_inventory.md](docs/data_inventory.md) and [docs/assumptions.md](docs/assumptions.md) before use.

## Regenerate and validate

The JSON files in `config/` are the authoritative parameters; edit them and regenerate. Units are mm, N and MPa. The scripts use `/home/jurij/miniconda3/bin/conda` and the `freecad_env` environment; set `CONDA_EXE` for a different Conda executable. Python must be able to import `FreeCAD` and `Part`.

```bash
scripts/generate_cad.sh
scripts/validate_cad.sh
```

Generation uses an offscreen FreeCAD view to save colors and visibility without an interactive display. Set `HIGHLINE_VIEW=0` when only the headless geometry engine is available; this generates geometry without saved view styling. The macro in `macros/` provides an alternative GUI entry point. Regeneration replaces generated files, including the native document, so retain any manual edits separately.

`exports/` contains the truss assembly, individual towers (including plates), H34V and X34V sections, top plate, and structural-centreline STEP files, as well as node, element, section and attachment/support CSVs and centreline JSON. The configuration includes material and preliminary load-case JSON. STEP files are exchange geometry, not structural models. Details of the graph and its limitations are in [docs/fem_handover.md](docs/fem_handover.md).
