# Highline_Towers_CAD

This project connects site registration and parametric FreeCAD geometry to nonlinear simulations of a guyed highline installation. It also uses a separate 50 m tree rig to study how a walker, webbing, bungees and backups exchange energy. **The models support research and geometric planning. They do not establish structural capacity, anchor adequacy, clearance or field settings.**

Start with [FEM 3.3f](reports/FEM3.3f.md), the [branch animation](fem/results33f/branches.gif) and [contact close-up](fem/results33f/transfer.gif). For site work use the [installation guide](installations/README.md).

## What is implemented

| Area | Current scope |
|---|---|
| [Geodata](geodata/README.md) | Hötting, Innsbruck, KG 81111 parcel 1824. EPSG:31254 projected metres become local east, north and up in CAD millimetres. [Terrain and orthophoto registration](geodata/PHASE2.md) uses the ground grid and image coordinates. [Surroundings](geodata/PHASE4.md) adds provisional buildings, vegetation and obstacles. |
| [Tower models](models/README.md) and [installations](installations/PHASE3.1.md) | The legacy section generator exports solids and structural centrelines. The site editor resolves saved plans, terrain elevations, yaw, exits and anchor coordinates. Each tower stacks H34V 3 m and 4 m sections and X34V 5 m. The [FEM 2.1 variant](installations/configurations/fem21_permarig.json) includes recessed bases, twelve upper guys, eight intermediate strands and a nominal 50.691 m attachment span. |
| [Structural FEM](fem/) | SI units, spatial two-node beams, finite rotations, small elastic strains, shared joint rotations, gravity and tension-only guy chains. Static load stages include preload, bearing, frictional slip, uplift and excavation walls. [Dynamics](fem/dynamics/) adds prestressed modes and implicit Newmark stepping. [Coupling](fem/coupled/) iterates moving exits with the line, checks interface work and uses a discrete gradient for guys. |
| [Materials](materials/) and [rig](fem/rig.py) | Measured nonlinear webbing and bungee loading curves, cut-length equilibrium, independent outer backups, tied centre, limiters and hardware masses. The dynamic line uses lumped masses, explicit Verlet integration and optional strain relaxation. [Sliding eyes](fem/tapes/) connect main and backup with clearance and friction. [3D studies](fem/vibration/) examine waves, modes and lateral growth. |
| [Walker](fem/remount/) | The fixed-tree study continues from driven compliant foot contact through slip, unilateral leashfall, rebound, optional active grasp and compliant seating. The COM moves vertically and laterally with a longitudinal guide. The ring stays at a centre material label. Remounting has yet to be coupled to moving towers. |

## Evidence and limits

The [five LineScale records](data/50mRigwith4_56bungees/) from 1 January 2027 support a reported unloaded plateau around 1.46 kN, quiet tails near 2.21 kN and oscillations around 3.3 s. The largest exported sample is 3.76 kN. The walker usually uses the first rebound to remount. Without video, grip timing and subsequent posture remain unknown. The [reassessment](reports/FEM3.3f.md#experimental-comparisons) finds similar hanging and seated decay histories. Rubber conditioning, drag, contact losses, sensor timing and active effort remain confounded.

All [65 FEM 3.3f runs](fem/results33f/energy.csv) pass the 2.5 J and .001 N s tree screens. Independent mesh and timestep checks support the broad comparison. Fast local loads, exact timing and sensitivity to changing integration block boundaries remain open. The [coupled audit](reports/FEM3.3a.1.md) retains failed coarse controls. Numerical equilibrium and conservation cannot validate unmeasured soil, joints, guy pretensions, placement or body mechanics.

## Software and reproduction

Run from the root. The FEM environment here uses Python 3.14, [pinned packages](fem/requirements.txt), Pillow, DejaVu Sans and g++ with C++17. Structural dynamics also needs Eigen headers. Older film workflows use FFmpeg. On Linux, create a Python environment and run a representative static solve and tree study with

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r fem/requirements.txt Pillow
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 -m fem --output /tmp/highline-static
python3 -B -m unittest -v fem.test_remount
python3 -m fem.remount.run A0 B0 C0 D0 --jobs 4
python3 -m fem.remount.records
```

[Full reproduction](reports/FEM3.3f.md#reproduction) includes all cases, reduction, animations and verification. Use `python3 -m fem.study21 --case D` for the intermediate-guy equilibrium. Older dynamics and some full-suite tests require local outputs from preceding phases. Check each report's prerequisites and storage estimates before regeneration.

CAD and GIS use separate environments. The Linux scripts expect system Python with GDAL/OGR, NumPy, Matplotlib, Pillow and PyProj, plus Conda `freecad_env` with FreeCAD, Part, Mesh, PySide6 and Pivy. See [site setup](geodata/PHASE2.md) and [installation commands](installations/README.md). With the local raw deliveries available, regenerate in order using

```bash
bash geodata/scripts/generate_site.sh
bash geodata/scripts/generate_surroundings.sh
bash installations/scripts/generate_installation.sh installations/configurations/fem21_permarig.json --strict
```

Keep edits in configurations. Generation replaces derived outputs. Git retains source, compact tables and selected figures. Raw geodata, generated assemblies, large histories and many older films stay local per [.gitignore](.gitignore). Historical links to these files resolve after regeneration.

## Reports in order

| Phase | Subject |
|---|---|
| [Original brief](reports/Prompt1.md) | First material and installation requirements |
| [FEM 1](reports/FEM1.md) | Coupled static equilibrium and FreestyleV1 reference |
| [FEM 2](reports/FEM2.md) | Recessed supports and guy sensitivity |
| [FEM 2.1](reports/FEM2.1.md) | Intermediate guys and inclined excavations |
| [FEM 3.1](reports/FEM3.1.md) | Intact line and standing leashfall |
| [FEM 3.1b](reports/FEM3.1b.md) | Bounce, force concentrations and virtual sampling |
| [FEM 3.2](reports/FEM3.2.md) | Tower modes and prescribed load replay |
| [FEM 3.3a](reports/FEM3.3a.md) | Two-way moving supports |
| [FEM 3.3a.1](reports/FEM3.3a.1.md) | Discrete guy work and integration audit |
| [FEM 3.3b](reports/FEM3.3b.md) | Fixed-tree inverse and five LineScale logs |
| [FEM 3.3c](reports/FEM3.3c.md) | Continuous pumping and fall forecasts |
| [FEM 3.3d](reports/FEM3.3d.md) | Sliding tape connections and backup motion |
| [FEM 3.3e](reports/FEM3.3e.md) | Spatial modes, irregular spacing and excitation |
| [FEM 3.3f](reports/FEM3.3f.md) | Remount mechanics and experimental reassessment |

## Next steps

Prioritize [synchronized force and video](reports/FEM3.3f.md#next-experimental-phase), component cycling and controlled decay measurements. Survey the installation, measure pretensions and characterize foundations. Resolve contact work and local wave convergence before extending taped remount histories to moving towers.
