# Phase 0: source inventory

Original files under `measurements_analysis/` and `digital_twin/drawings/` were inspected without modification. Lengths are mm unless noted.

| Evidence | Extracted information | Limits |
|---|---|---|
| `digital_twin/drawings/Datenblatt Litetruss H34V DE.pdf` | 290 × 290 nominal envelope, 240 nominal chord centres, 48.3 × 3 chords, 16 × 2 filling members, EN AW-6082 T6 | Rounded cross-section dimensions; no dimensioned bracing pitch, face phase, tube-end detail or drawing revision. |
| `digital_twin/drawings/Datenblatt Litetruss X34V DE.pdf` | 290 × 290 nominal, 240 nominal centres, 51 × 2 chords, 16 × 2 filling members, EN AW-6082 T6 | Same missing detail. 240 + 51 = 291, and 240 + 48.3 = 288.3; the quoted nominal values are rounded, not mutually exact. |
| Screenshots of H34V and X34V straights | Alternating triangulation and end-region tubes are visible | Perspective illustrations, not dimensioned drawings; section length and exact member counts not established. |
| Connector and base-plate screenshots | Product images for compatible connectors and base plate | Not evidence of installation-specific top plate or anchor locations. |
| `measurements_analysis/Lineplan.svg` and `.png` | Plan topology: A1–A4 and B1–B6; two drawn lines toward A1 and A4, one toward the other labels; B3 and B4 lie near the longitudinal direction | No scale, coordinates, heights, line materials or dimensions. Do not infer survey coordinates or a reliable count from line overlap. |
| `B2_abspannung`, `B5_abspannung` | Named Dyneema measurements at 45° | Force-time data, not surveyed geometry or guaranteed pretension. |
| `B3_abspannung`, `B4_abspannung` | Named carbon measurements at 5° and 15° | Angles are measurement labels; their reference plane and relation to true 3D geometry are not established. |
| `B6_abspannung` | Named “half marathon” measurement at 45° | Material not conclusively specified by file name. |
| CSV files, PDFs and PNG plots in those five folders, `analysis.py`, `interactive.py` | Time-series force measurements and analysis/FFT visualizations | Not tower, anchor, bracing or rope stiffness measurements. Do not convert measurements into pretensions without an agreed interpretation. |
| User specification | Three-section 3000/4000/5000 stack, two 12 m towers, nominal 50 m separation, 350 × 350 × 20 plate, 12 holes, 26 corner offset; highline and bungee data | These are supplied requirements, not independently surveyed in the repository. |

Manufacturer research: [H34V manufacturer sheet](https://www.litetruss.de/fileadmin/datenblatt/Datenblatt_H34V.pdf), [H34V manufacturer product page](https://www.litetruss.de/traversen/4-punkt-traversen/h34v/), [X34V manufacturer product page](https://www.litetruss.de/traversen/4-punkt-traversen/x34v/), [manufacturer catalogue](https://www.litetruss.de/fileadmin/downloads/Litetruss-Katalog.pdf). These confirm the system names and nominal dimensions and list the required section lengths; they do not identify the generation of the installed hardware or specify the bracing layout. The supplied PDFs are the primary evidence. Catalogue pictures do not establish the as-built pattern.

Missing: measured tower separation and elevations; actual local axes and individual anchor 3D coordinates; actual attachment heights/offsets, paired line details and assignment; brace pitch, end setbacks, phase and any type-specific layout; hole pattern beyond four provisional corners; rope rest lengths, stiffness and individual pretensions; plate-to-chord details; actual bungee working lengths; aluminium mechanical properties, weld heat-affected zone properties. Field survey and manufacturer dimensioned drawings/photos of the installed sections are necessary for an accurate FEM model.
