# FEM 1 — Static equilibrium of the Hötting installation

**The coupled model predicts 3.693 m of standing sag, with 2.523 kN at A and 2.521 kN at B.** The 50 m rigid calculation agrees with FreestyleV1 to all supplied digits. All four installation states passed equilibrium checks. Guy stiffness and the choice of rubber measurement have a much larger effect than the tested mesh refinements.

This is a numerical study of the [resolved planning geometry](../installations/exports/existing_permarig/resolved_geometry.json). Field positions, guy properties, restraint and connection behaviour remain provisional. **These results cannot establish structural capacity, safe clearance, anchor adequacy or field cut lengths.**

![Deformed elevation and plan with installed line overlay](../fem/results/installation.png)

## Reproduction and data

Run from the repository root. The tested environment used Python 3.14.6 with [these installed versions](../fem/requirements.txt). The solver uses NumPy, SciPy and Matplotlib with the Agg renderer. There is no runtime dependency on FreeCAD, a graphical session or Line Solver.

```bash
# In an empty environment first install with python3 -m pip install -r fem/requirements.txt
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/tmp/fem1mpl
python3 -B -m unittest -v fem.test_fem
python3 -B -m fem --study
python3 -B -m fem --run B_4_60 --output /tmp/fem1-first
```

All three commands completed. Omit `--study` for one model. Use `--config path.json --output other_directory` for a copy of [config.json](../fem/config.json). Use separate output directories for variants. Only `--study` writes the study file, which includes its baseline configuration. Input paths inside JSON resolve from the project root.

| Output | Contents |
|---|---|
| [results.json](../fem/results/results.json) | Configuration, input SHA-256 values, selected run with source and test notes, rigid `reference` and `cad` cases and `coupled.LC0` through `coupled.LC3` |
| [LC0](../fem/results/LC0_beams.json) · [LC1](../fem/results/LC1_beams.json) · [LC2](../fem/results/LC2_beams.json) · [LC3](../fem/results/LC3_beams.json) | One record per beam with source element and member IDs, subdivision index, node identities, reference positions, displacements, axial force, spatial end forces, bending vectors, torsion and stress at both ends |
| [guys.csv](../fem/results/guys.csv) | Individual rest lengths, elongations, head and ground element forces and **all 36 ground support vectors** for LC1–3 |
| [study.json](../fem/results/study.json) | Refinement and sensitivity inputs with rigid and coupled standing results |
| [Deformation](../fem/results/installation.png) · [Stress](../fem/results/stress.png) · [Guys](../fem/results/guys.png) | Current geometry, beam stress maps and head tensions |

Coordinates and reaction components follow site X east, Y north, Z up. Reactions act **on the installation**. Reverse the ground vectors for loads applied to the foundations. Base moments refer to each nominal base centre. Positive axial force denotes tension. Line `pulls_N` act on the two plates and include terminal half-element gravity. `axial_N` is the summed axial force in the first and last elements, as in the reference. Sag is positive vertically down from the current straight attachment chord at the horizontal coordinate of the fixed material midpoint. The second sag field takes the maximum over main nodes. Neither measures distance to terrain.

## Independent comparison

Each run first sizes the rigid horizontal 50 m rig, then sizes the rigid CAD rig, then solves the coupled stages. Each has its own unloaded inventory. No reference output enters a residual, initial estimate or material fit.

| Quantity | Supplied | Independent 50 m | Difference |
|---|---:|---:|---:|
| Unloaded A axial force (N) | 2000 | 2000.000000 | 0 |
| Outer main rest length per side (m) | 20.469123 | 20.469123122 | +0.000000122 |
| Standing midpoint sag (m) | 3.636799 | 3.636799236 | +0.000000236 |
| Standing A axial force (N) | 2528.482 | 2528.481862 | −0.000138 |

The remaining differences are consistent with reference rounding. FreestyleV1 was available in the sibling checkout under `line-solver/line-solver-python/src/line_solver/equilibrium/freestyle.py`, with path definitions in `rig/design.py` and `rig/parallel.py` and the regression in `tests/test_bungee.py`. The two solutions share input data, lumping and topology. The present code solves force and length compatibility independently of the Cartesian network solver. Agreement checks the implementation under these assumptions. It provides no independent evidence of as-built behaviour.

| Supports | Outer cut each (m) | LC2 sag (m) | LC2 A / B (N) | LC3 sag (m) | LC3 A / B (N) |
|---|---:|---:|---:|---:|---:|
| Level, rigid 50 m | 20.469123 | 0.123785 | 2000.00 / 2000.00 | 3.636799 | 2528.48 / 2528.48 |
| Rigid CAD | 20.813501 | 0.126235 | 2000.00 / 1999.76 | 3.682631 | 2532.94 / 2530.77 |
| Coupled CAD | 20.791458 | 0.126078 | 2000.00 / 1999.76 | 3.692867 | 2522.93 / 2520.77 |

The actual AB endpoints have 50.690697 m horizontal separation, −0.136908 m elevation change and 50.690882 m straight separation. The base spacing is 51.040332 m horizontally. The higher A end has slightly larger tension under gravity. Using CAD supports increases standing sag by 45.8 mm. Flexibility adds another 10.2 mm. The coupled end separation falls to 50.646654 m at installation and 50.627266 m with the walker. The LC2 sizing solve shortens each main by 22.0 mm relative to the rigid CAD case.

### Material selection and mass distribution

[materials.py](../fem/materials.py) depends only on data files and numerical interpolation. SI conversions are mm × 10⁻³, mm² × 10⁻⁶, mm⁴ × 10⁻¹², kN × 1000, percent ÷ 100 and g/m ÷ 1000. Elastic moduli and stresses use Pa, angles use radians, mass uses kg, moments use N m and gravity is 9.81 m/s². Engineering strain is current length divided by rest length minus one.

* [Measured assemblies](../materials/bungee_measurements_v1.json) remain separate. The library indexes all five runs, retaining the source digest, edits, test conditions, notes and raw points. It recomputes strain from measured lengths before piecewise linear interpolation. The default `B_4_60_m2` represents two parallel 4/30 units together at each end. Use its force once. Both runs use 1.500 m rest length. The first run covers 1.57–3.54 m and 1140–5800 N. The second covers 1.73–3.50 m and 1270–5200 N.
* Zero or negative strain gives zero tension and the `slack` flag. For the unmeasured gap to the first positive point, the rubber law adds a straight origin segment flagged `unmeasured_origin`. This modelling assumption is separate from the JSON's measured-only recommendation. Above the last point the evaluator raises an error. The nominal 4 m limit is outside both measurements. No rubber extrapolation to engagement is justified. All accepted baseline rubber samples fall inside the measured range. The tests were at 10 ± 1 °C with about 1 cm length accuracy and observed relaxation above 3500 N. No correction, hysteresis or unloading model is applied.
* Each assembly weighs 2 × 1.440 kg including its internal limiter. One internal equivalent and one external backup share the rubber nodes at equal fractions, each with a 4 m Dyneemite PRO proxy. Only the external adds mass, 0.088 kg. The two shackles and weblock add 2 × 0.108 + 0.215 = 0.431 kg at each rubber-to-outer junction. Other connections are ideal and massless.
* [webbings.json](../materials/webbings.json) supplies Half-Marathon #65 at 48.5 g/m and Project 44 #163 at 54 g/m. Positive webbing data with an imposed origin use monotone PCHIP in force versus strain. A single positive point gives a secant. Below the first positive point the interpolated webbing is also flagged, including lightly loaded backups and the central main. No upper continuation or rupture model is used.
* [freestyle_sources.json](../fem/freestyle_sources.json) contains the authoritative chart samples and sleeve density extracted from Line Solver's material model database, with model IDs and source file digest. The approximate digitized Dyneemite PRO curve at 22 g/m resolves the low-load response absent in the single #229 specification. Outer mains and backups use this law, each backup cut 2.5% longer with separate interior nodes and common ends. The central 5 m Half-Marathon and 5 m Dyneemite PRO share every node. The reference explicitly sets zero extra there. LSDTube at 49.5 g/m and Project 44 contribute mass only over the full centre. The standing load is 72 kg at that section's middle node.
* Element masses use rest lengths, half to each endpoint. Each tube contributes material volume along its centreline. The coupled unloaded rig adds 9.5205 kg. The 72 kg addition leaves every path rest length unchanged.

The 50 m sensitivity runs separate possible discrepancies. Using #229 throughout in place of the digitized curve gives 20.487302 m cut, 3.629597 m sag and 2533.424 N. Switching only LSDTube to catalogue #189 at 54 g/m adds 22.5 g and gives 3.637656 m and 2528.631 N. The first rubber run gives 20.624780 m, 3.765458 m and 2443.664 N. The second run's greater extension at 2000 N consumes more of the unloaded span. The distinct slopes also affect the standing increment.

## Structural idealisation and algorithm

The existing `fem/` directory was empty. There was no installed CalculiX, OpenSees or Elmer executable on PATH. The backend is a small SciPy sparse nonlinear frame solver with condensed force-based cable finite elements. It reads the [installation graph](../installations/exports/existing_permarig/structural_elements.csv), [nodes](../installations/exports/existing_permarig/structural_nodes.csv) and [tube sections](../models/exports/cross_sections.csv) directly. It verifies the plan hash and beam lengths. The CAD display bungees and historical ten-anchor model do not determine the current rig.

**Frame.** [installation.py](../fem/installation.py) assembles 480 welded two-node beams, with shared rotations through the H34V 3 m and 4 m sections and X34V 5 m section. The 242 independent frame nodes have six degrees of freedom before supports. Each tube uses its exported circular area, second moment, polar moment and outer radius. The [material definitions](../models/config/materials.json) name EN AW-6082 T6 tubes and EN AW-7075 T6 plates but leave stiffness and density blank. Adopt E = 70 GPa, G = 27 GPa and 2700 kg/m³ for tubes following [EN 1999-1-1 §3.2.5](https://www.phd.eng.br/wp-content/uploads/2014/11/en.1999.1.1.2007.pdf#page=39). Assume [2810 kg/m³ for 7075](https://aluminum.yieh.com/Upfiles/EDUp/files/7000%20Series/TDS/AA7075/TDS-YIEH-7075-Plate.pdf#page=2) for mass only. Each tower contains 62.404 kg of tubes plus 6.859 kg for the 350 × 350 × 20 mm plate less four 12 mm holes.

[beam.py](../fem/beam.py) uses a finite-rotation, small elastic deformation Euler–Bernoulli approximation for circular beams. With original length L, current unit chord n, rotated original axial directors dᵢ and bᵢ = dᵢ − n, the bending energy is 2EI/L times (b₁·b₁ + b₁·b₂ + b₂·b₂). Axial energy is EA/(2L) times squared extension. Torsion uses GJ/(2L) times the square of (v₁·u₂ − u₁·v₂)/2 for rotated transverse directors u and v. This objective approximation recovers the classical small-angle end stiffness. Large relative elastic rotations are outside scope. Spatial forces derive from energy, with a central difference tangent at 2 × 10⁻⁶ m or rad. Rotations update multiplicatively.

The four top chord ends follow one rigid plate master per tower. Each resolved guy and AB offset rotates with that master. Forces transfer with their full moment arms. This replaces the legacy grouped guy offsets with six different positions on each plate. The [Phase 3.1 associations](../installations/PHASE3.1.md) are provisional. The rigid load path is an explicit assumption. Plate weight acts at mid-thickness. All four base feet per tower are clamped for a reproducible stiff restraint. Setting either `bases` entry to `pin_each` releases rotations at each foot while preserving the force couple between feet.

**Guys.** [guys.py](../fem/guys.py) uses 12 independent strings with positive tensile rigidity and zero compressive force. The generic trial EA of 400 kN corresponds to 0.25% strain at 1 kN. A 600 N preload gives an initial strain of 0.15% and a 35 g/m mass gives several newtons of weight per guy. These round values allow redistribution to be studied without inferring actual properties from the legacy material labels. Initial rest length is the undeformed individual endpoint distance divided by (1 + preload/EA). Preload is an initial shortening parameter. LC1 tensions redistribute on the moving towers. Ground points are fixed by default. A positive `anchor_N_m` gives an isotropic translation spring. Override any guy via e.g. `"guy_overrides": {"Guy_A1.0": {"EA_N": 300000, "preload_N": 500, "anchor_N_m": 100000}}`.

**Cable equilibrium.** [rig.py](../fem/rig.py) uses the vertical plane through the two current supports, valid here with gravity and no lateral point load. For each straight truss, current direction equals its force vector divided by its magnitude. Its current length is its material length times (1 + inverse strain-law response at that force). Vertical force increases along the chain by each intervening nodal weight. For locked paths, a scalar Newton solve finds the common length giving the required force sum. Main and backup forces split and recombine at junctions. The two force components at A and two for each outer backup are unknowns. Six closure equations match both backup end displacements and the complete span. LC2 adds a common outer cut and the A-end axial target. SciPy's hybrid root solver enforces compatibility. Three-dimensional guys use the same force integration with a local flexibility matrix including spring compliance. The inverse gives their condensed tangent.

**Stages.** LC0 applies tube and plate weight. LC1 adds guys, their weight and initial strains. LC2 adds the entire rig and solves the cut at each frame iterate. LC3 locks the LC2 inventory and adds the walker. Every stage starts from the previous converged frame. Sparse modified Newton iterations include guy and offset tangents and update highline forces from a fresh equilibrium at each geometry. Highline stiffness is omitted from the iteration matrix only. Acceptance uses the complete coupled residual. No equivalent cable forces are superimposed. These are static endpoints with no simulated installation history.

## Coupled results

### Frame

Displacements refer to the top plate master. The JSON also includes the AB point movements. Axial ranges include all subdivisions of the indicated type. The beam stress estimate at each end is

```text
sigma = |N|/A + |M_bending| r/I
tau   = T r/J
vm    = sqrt(sigma² + 3 tau²)
```

This is the extreme fibre under axial load, biaxial bending and torsion. It omits transverse shear and local stress concentrations. All reported peaks occur on bottom H34V chords. LC0 has symmetry-related ties. Exact member and deformed coordinates are in each tower's `peak`. Each `cuts` array sums the forces and moments acting on the upper tower about its deformed four-chord centre at half-panel levels. The X and Y components describe global bending, including axial force couples.

| Case | Tower | Head XYZ (mm) | Peak (MPa) | Node | Chords (N) | Diagonals (N) | Max member bending (N m) |
|---|---|---|---:|---|---:|---:|---:|
| LC0 | A | 0, 0, -0.038 | 0.499 | A/N00012 | -174.3, -16.7 | -3.6, 0.6 | 0.54 |
| LC0 | B | 0, 0, -0.038 | 0.499 | B/N00143 | -174.3, -16.7 | -3.6, 0.6 | 0.54 |
| LC1 | A | -3.877, -15.862, -0.309 | 5.923 | A/N00002 | -2164.7, 677.6 | -108.3, 84.9 | 6.30 |
| LC1 | B | 4.476, 15.945, -0.306 | 5.651 | B/N00151 | -2008.8, 533.3 | -88.3, 63.7 | 6.19 |
| LC2 | A | 5.177, 21.494, -0.396 | 7.578 | A/N00020 | -2812.5, 986.5 | -163.5, 132.4 | 8.46 |
| LC2 | B | -8.281, -20.607, -0.437 | 9.054 | B/N00161 | -2962.6, 1002.3 | -222.7, 180.6 | 11.17 |
| LC3 | A | 7.442, 30.915, -0.481 | 10.119 | A/N00020 | -3707.8, 1620.4 | -208.3, 170.6 | 11.08 |
| LC3 | B | -11.491, -29.783, -0.532 | 11.671 | B/N00161 | -3854.7, 1548.7 | -284.0, 235.2 | 14.52 |

![Tower stress by stage](../fem/results/stress.png)

| Case | Tower | Base reaction XYZ (N) | Base moment XYZ (N m) |
|---|---|---|---|
| LC0 | A | 0, 0, 679.5 | 0, 0, 0 |
| LC0 | B | 0, 0, 679.5 | 0, 0, 0 |
| LC1 | A | 12.9, 57.3, 2898.8 | -610.2, 143.5, -4.3 |
| LC1 | B | -14.1, -45.1, 2875.4 | 560.9, -162.8, 1.8 |
| LC2 | A | -17.9, -74.5, 3560.1 | 817.0, -195.3, -11.1 |
| LC2 | B | 34.4, 100.5, 3914.1 | -907.8, 337.7, -15.3 |
| LC3 | A | -22.6, -98.6, 4072.5 | 1142.8, -268.5, -12.6 |
| LC3 | B | 43.2, 127.7, 4517.2 | -1242.3, 451.3, -19.2 |

### Guys and anchors

LC0 has no guys or ground forces. Each entry below gives plate-end axial tension in N followed by total elastic elongation in mm. The small tension difference between the two ends of each guy comes from distributed mass. [Ground vectors and both end tensions](../fem/results/guys.csv) include every individual support. B4 has the highest standing head tension. A2 unloads substantially but remains in tension.

| Guy | LC1 N / mm | LC2 N / mm | LC3 N / mm |
|---|---:|---:|---:|
| A1.0 | 389.0 / 16.80 | 878.3 / 38.03 | 1001.5 / 43.37 |
| A1.1 | 387.6 / 17.93 | 878.9 / 40.76 | 1002.4 / 46.50 |
| A2 | 833.7 / 31.59 | 274.8 / 10.37 | 138.5 / 5.19 |
| A3 | 800.4 / 33.52 | 322.1 / 13.44 | 203.9 / 8.48 |
| A4.0 | 363.6 / 16.34 | 922.9 / 41.59 | 1063.8 / 47.95 |
| A4.1 | 355.0 / 15.89 | 931.1 / 41.82 | 1076.6 / 48.36 |
| B1 | 784.2 / 30.44 | 315.5 / 12.21 | 199.1 / 7.68 |
| B2 | 367.0 / 15.70 | 878.9 / 37.70 | 1007.4 / 43.22 |
| B3 | 322.1 / 12.35 | 951.7 / 36.63 | 1109.6 / 42.72 |
| B4 | 323.4 / 12.46 | 961.9 / 37.19 | 1122.0 / 43.39 |
| B5 | 386.1 / 16.82 | 904.1 / 39.49 | 1034.3 / 45.19 |
| B6 | 816.5 / 34.50 | 334.1 / 14.07 | 214.9 / 9.03 |

![Guy forces by stage](../fem/results/guys.png)

### Line and bungees

LC0 and LC1 have no highline, so sag and path strains are undefined. The coupled LC2 and LC3 axial forces and sags are in the comparison above. The table gives mean rubber force, deformed arc length and engineering strain for each complete assembly. Internal and external limiters both carry zero force in these cases. Reported path forces are arithmetic means over equal rest fractions. Different directions mean that a scalar sum of separate outer path means is not an end reaction.

| Case | End | Rubber (N) | Length (m) | Strain (%) | Outer main / backup (N) |
|---|---|---:|---:|---:|---:|
| LC2 | A | 1999.74 | 1.959732 | 30.649 | 1993.20 / 6.35 |
| LC2 | B | 1999.56 | 1.959678 | 30.645 | 1993.16 / 6.35 |
| LC3 | A | 2520.93 | 2.199422 | 46.628 | 2511.11 / 6.42 |
| LC3 | B | 2518.84 | 2.197833 | 46.522 | 2509.14 / 6.42 |

The centre stretches to 5.010006 m in LC2 and 5.012946 m in LC3. Half-Marathon / Dyneemite PRO mean forces are 612.82 / 1386.56 N and 836.16 / 1679.30 N respectively. Equal reference lengths couple the two responses immediately. The stiffer backup carries about two thirds of the standing centre tension. Its share depends on low-force interpolation of the main. The independently hanging outer loops carry only modest self-weight tension. Per-element values, strain regimes and deformed nodes are available under `line.sections`.

## Equilibrium and verification

The frame history records the largest absolute free force or moment component at each evaluation, with separate physical units N and N m and a common numerical threshold of 10⁻⁵. The table counts accepted updates before the final evaluation. External balance sums all support reactions and gravity at current positions, taking moments about the site origin. Entries are maximum absolute components.

| State | Total kg | Updates | Last free component | Force error (N) | Moment error (N m) |
|---|---:|---:|---:|---:|---:|
| LC0 | 138.527 | 2 | 1.37e−8 | 2.69e−8 | 1.97e−6 |
| LC1 | 145.601 | 3 | 1.21e−7 | 6.09e−9 | 5.32e−7 |
| LC2 | 155.121 | 4 | 5.31e−8 | 8.66e−9 | 2.95e−6 |
| LC3 | 227.121 | 5 | 1.07e−6 | 5.90e−9 | 5.97e−7 |

The line solve requires closure below 10⁻⁹ m and a scaled LC2 pretension error below 10⁻⁹ kN. Guy closure tolerance is 10⁻¹¹ m. Reconstructing the line nodal forces using the accepted path forces, coordinates and lumped weights gives maximum residuals of 2.17e−10 N and 8.42e−9 N for LC2 and LC3. The CLI rejects excessive imbalance in both rigid runs and all coupled cases. The [12 tests](../fem/test_fem.py) include measured knots and midpoints, inverse curves and flags, parallel engagement, slack cable, rigid motion, axial/torsional beam response, cantilever compliance, spring reaction, reference regression, cut and preload initialization, sag, local guy compatibility, connectivity, locked inventory and global equilibrium.

### Mesh refinement

The first column is the number of intervals on each guy and each line section or separate loop. The second gives subdivisions per source beam. The midpoint and physical joints remain nodes. Every row sizes LC2 anew and holds its own cuts for LC3.

| Intervals | Beam split | Rigid 50 m A (N) | Coupled cut (m) | Coupled sag (m) | A traction (N) | A / B peaks (MPa) |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 2528.214 | 20.791436 | 3.692838 | 2522.667 | 10.1177 / 11.6699 |
| 8 | 1 | 2528.482 | 20.791458 | 3.692867 | 2522.934 | 10.1193 / 11.6710 |
| 16 | 2 | 2528.617 | 20.791467 | 3.692880 | 2523.070 | 10.1173 / 11.6685 |
| 32 | 4 | 2528.685 | 20.791472 | 3.692887 | 2523.139 | 10.1169 / 11.6679 |

Baseline to finest changes are about 0.020 mm sag, 0.204 N traction and 0.0031 MPa peak stress. The support half-element mass changes with refinement, affecting the distinction between axial tension and support pull. This is a combined discretisation check. It does not resolve weld or joint stresses.

### Sensitivity and remaining uncertainties

One input group changes per row. All cases retain the same 2000 N installation target.

| Alternative | LC3 sag (m) | A axial (N) | A / B peaks (MPa) |
|---|---:|---:|---:|
| Baseline | 3.6929 | 2522.9 | 10.12 / 11.67 |
| Guy EA 200 kN | 3.7016 | 2514.4 | 16.50 / 17.57 |
| Guy EA 800 kN | 3.6880 | 2527.7 | 6.69 / 8.66 |
| Nominal preload 300 N | 3.6955 | 2519.7 | 13.78 / 14.21 |
| Nominal preload 1000 N | 3.6942 | 2523.1 | 8.24 / 10.45 |
| Individually pinned feet | 3.6929 | 2522.9 | 9.43 / 10.82 |
| Anchor springs 100 kN/m | 3.6957 | 2519.9 | 12.74 / 13.83 |
| First rubber run | 3.8214 | 2439.8 | 9.67 / 11.24 |

The most consequential missing inputs include actual guy strain curves, installed lengths and pretensions, base uplift and rotational restraint, anchor compliance and shared foundations. Survey each termination and confirm the load paths. The original [geometry assumptions](../models/docs/assumptions.md) include provisional Warren bracing, nominal connector continuity and overlapping tube ends. The plate is rigid. The model omits joint eccentricity, connector mass, weld and heat-affected-zone behaviour, slip, backup tapes, strength checks and terrain contact. The two measured rubber histories and chart-derived webbing do not establish variability in service. No dynamic freestyle loading, fatigue, buckling, stability, failure, local joint or safety assessment has been performed.
