# FEM 2.1 — Intermediate guys and inclined excavations

**The intermediate guys reduce head travel but concentrate bending near the first X34V brace.** With 600 N nominal on both levels, the additional inward travel of the two heads under the walker falls from 19.80 to 16.93 mm (−14.5%). The largest beam stress rises from 8.22 to 19.75 MPa, and the largest change in signed normal stress at a fixed material point rises from 1.01 to 3.72 MPa. The peak moves from the top of B to the lower X34V panel of A. The 70° walls remain clear throughout the nominal-gap study.

**The numerical evidence supports a change in load path.** Neither smaller displacement nor converged equilibrium establishes structural safety. The most important uncertainties here are low-force polyester stretch, actual pretensions, the loop seat and local joint behaviour. All intermediate segments in the updated baseline, even on the 5 kN branch, are below the first positive webbing data point.

[FreeCAD assembly](../installations/cad/fem21_permarig.FCStd) · [Plan](../installations/configurations/fem21_permarig.json) · [Solver settings](../fem/fem21.json) · [Results by stage](../fem/results21/summary.csv) · [Structural response](../fem/results21/response.csv) · [Grid](../fem/results21/grid.csv) · [Numerical audit](../fem/results21/audit.json)

![Reopened FreeCAD assembly, all four A loops and close-ups of the two seat types](../fem/results21/figures/assembly.png)

[Full installation](../installations/exports/fem21_permarig/axonometric.png) · [Plan view](../installations/exports/fem21_permarig/top.png) · [Tower A](../installations/exports/fem21_permarig/loops_A.png) · [Tower B](../installations/exports/fem21_permarig/loops_B.png) · [Reopened validation](../installations/exports/fem21_permarig/validation_results.json). Imagery and elevation © Land Tirol, cadastre © BEV, CC BY 4.0. [Source information](../geodata/README.md#provenance-and-reuse).

## Geometry and evidence

The [FEM 1](FEM1.md) and [FEM 2](FEM2.md) inputs, assemblies and result directories remain separate. The new installation keeps the FEM 2 tower XY positions, 70° yaw, 300 mm truss embedment, 310 × 310 × 5 mm plates with estimated 14 mm corner radii and four connectors, 1.597 kg per base and all twelve ground positions. AB still spans 50.690882 m between nominal attachment points. Site coordinates are east, north, up. Tower-local coordinates rotate with the nominal yaw.

The [line plan](../models/digital_twin/drawings/Lineplan.svg) identifies the upper plate exits. Its corner paths and the signs of both tower-local ground coordinates give the following correspondence. The drawing alone does not establish a second set of guys. Those connections come from the supplied installation description.

| A anchor / SVG path | B anchor / SVG path | X34V chord | Local x, y (mm) | Restraining tubes | Centre above base / terrain (m) |
|---|---|---:|---|---|---:|
| A1.0 / path3 | B1 / path8 | 4 | −120, +120 | End braces | 7.118 / 6.818 |
| A2 / path6 | B2 / path10 | 3 | +120, +120 | Rising diagonals | 7.18409 / 6.88409 |
| A3 / path7 | B5 / path13 | 2 | +120, −120 | End braces | 7.118 / 6.818 |
| A4.1 / path4 | B6 / path9 | 1 | −120, −120 | Rising diagonals | 7.18409 / 6.88409 |

**The meaning of outermost matters at A.** The four exits at the corners of each drawn plate select exactly the requested IDs. On B's positive-X side, B2 and B5 are also the transverse extremes on the ground. On A's negative-X side the local ground y values of A1.0, A1.1, A4.0 and A4.1 are +7.628, +8.053, −8.143 and −7.732 m. Sorting only by ground y would pick A1.1 and A4.0. Even the bearing order differs for the A4 pair. I retained the specified A1.0 and A4.1, consistent with the corner paths. Confirm these two split pairs in the field. No anchor was moved or duplicated.

### Loop elevations and graph

The 7.0 m / 6.7 m nominal heights locate the section change. [The resolver](../installations/scripts/tower_reference.py) follows each selected 51 mm OD X34V chord to its first secondary-member joint at 7100 mm. The horizontal 16 mm tubes extend to 7108 mm. Half-Marathon is 20 mm wide and 2.6 mm thick. A closed horizontal band on the chord has an outer radius of 28.1 mm. For an incident rising brace of centreline slope s and radius r, its upper envelope there is

    z_top = z_joint + 28.1 s + r √(1 + s²)    [mm]

Use the highest incident surface plus half the band width and the individual clearance (zero by default). At chords 1 and 3, s = 480/240 = 2. A band centred at 7118 mm there would intersect the diagonals. The two resolved levels describe a possible taut circular seat. A real bowline can tilt, bunch, bridge welds and change its bearing patch.

The [native generator](../installations/scripts/build_cad.py) draws eight annular solids and outgoing flat strips. Analytical lines start on the chord axes. The reopened checks cover band centre, volume, brace interference, strip seating, ground endpoint, excavation geometry and the placed graph. The original property mesh stays intact. The excavations are transparent solids representing voids. Hide the site layers for a clear view. The separate **Foundation Sections** group holds actual plane cuts.

[270 nodes](../installations/exports/fem21_permarig/structural_nodes.csv) and [506 tower elements](../installations/exports/fem21_permarig/structural_elements.csv) include eight extra nodes and eight net extra beams. Each second X34V chord segment splits into two parts with the same physical member ID and section, totalling 480 mm. The shorter parts are 18 or 84.089 mm. The 18 original rigid references are unchanged. The [20-row cable incidence table](../installations/exports/fem21_permarig/structural_guys.csv) separates the 12 rotating plate offsets from the eight direct translation loads. Legacy warnings about upper markers refer to the lack of coincident graph nodes. The solver retains their FEM 2 offsets.

## Quasi-static formulation

### Guys, highline and load sequence

[Guy chains](../fem/guys.py) use eight lumped-weight segments per guy. Upper guys retain EA 400 kN and 35 g/m. The intermediate law is [Slacktivity Half-Marathon, ID 65](../materials/webbings.json), 48.5 g/m of unstretched webbing, using the existing [monotone cubic interpolator](../fem/materials.py) for force versus engineering strain. The positive data cover 1–28 kN. Strains at 1, 2 and 3 kN are 0.003, 0.005 and 0.008. Compression gives zero force. The imposed origin supplies the unmeasured interval below 1 kN. No upper extrapolation is allowed. The catalogue curve does not measure a knotted assembly.

Each guy has its own rest length L₀ = distance / (1 + ε(Tnom)), unless given an explicit cut. Gravity acts on L₀ times density, half an element mass at each neighbouring node. Loop tails and knot take-up are excluded. The eight additions supply 5.317 kg at baseline. In each frame iteration solve for the three components of a chain force. Segment forces differ by the intervening weights. For force vector F of length T with direction n, the segment displacement per unit rest length is (1 + ε(T)) n. Its force derivative is

    (1 + ε)/T (I − n nᵀ) + (dε/dT) n nᵀ.

The inverse of the integrated flexibility supplies the endpoint stiffness. Use the actual inverse of the interpolant and its tangent. An unloaded slack strand has zero stiffness. A weighted strand can carry small positive force from its own weight. The [frame solver](../fem/installation.py) applies the full resultant, including terminal gravity, directly to each selected chord node, with zero lever arm and no couple. The model fixes the seat against migration while allowing the cable direction to rotate freely. It introduces no links to the neighbouring chords. Ground positions are fixed. Sum the individual ground support vectors by shared ID, including each terminal half weight once. The reported reactions act **on the installation**. Reverse the sign for the force on an anchor.

* **LC0** applies tube and plate gravity on the seated, free-to-rock foundations.
* **LC1** activates all selected guys together, including their weights and imposed shortening. Nominal tension is an input to cutting, not a constraint on the final force.
* **LC2** sizes equal outer main cuts in coupled equilibrium at 2000 N on the A-end line element. Each configuration has its own installed cut.
* **LC3** locks the inventory and adds a 72 kg walker at the material midpoint via 36 kg and 72 kg equilibria. Gravity is 9.81 m/s². Accepted steps advance the friction history.

The [FreestyleV1 inputs](../fem/config.json) and [rig solver](../fem/rig.py) retain B_4_60_m2, both hardware sets, 2.88 kg per rubber assembly, Dyneemite PRO outer paths, 2.5% extra outer backups and the 5 m coupled centre with both sleeves. The embedded rigid 50 m regression still gives a 20.469123 m outer cut, 3.636799 m standing sag and 2528.482 N at A. Highline sag is positive down from the current AB chord. It is not a terrain clearance.

### Wall geometry and contact

![Dimensioned native cut through the foot and detail of the lower edge](../fem/results21/figures/section.png)

[Native cross-section](../installations/exports/fem21_permarig/section.png) · [Excavation envelope](../installations/exports/fem21_permarig/recess.png) · [Contact implementation](../fem/foundation.py)

The excavation bottom is at the **plate underside**, 305 mm below the terrain sample. Its centred, yaw-aligned square has half-width b₀ = 155 + 10 = 165 mm. With z measured upwards from that fixed plane, b(z) = b₀ + z cot α. Thus the clearance beyond the nominal plate outline is 10 + z cot α mm per face. At 70° the opening grows from 330.0 to 552.0 mm. The 48.3 mm OD H34V chords extend to 144.15 mm from the axis. At the truss base, z = 5 mm, they have 22.67 mm of horizontal clearance. At 90° their gap is 20.85 mm. The original FEM 2 effective 10 mm **chord** gap and omission of edge springs remain a separate legacy setting.

For each outward horizontal unit vector q, the unit normal towards the soil is n = sin α q − cos α e_z. With x measured from the centre of the bottom plane to a **current surface sample**, normal penetration is max(0, n·x − b₀ sin α). Reaction on the rig is −kₕ A penetration n. Inclination therefore gives inward and upward components. At 90° the vertical component vanishes. Rigid plate motion and the rotated radial offsets of chord nodes enter the residual, moment and spatial tangent. Linear interpolation along the chord and its transpose distribute the work at each sample.

The side law uses kₕ = 30 MN/m³ and projected vertical tributary area. Each of the two exposed faces at each corner chord uses eight depth midpoints over 300 mm with the actual outside diameter. For each plate face use 24 strips across the projected width, including the corner setback from the fillet, and eight trapezoidal intervals through 5 mm thickness. The lower edge participates at first touch. Plane contact continues over small bedding settlements. This is a penalty approximation with fixed candidate patches and no passive-pressure cap.

The FEM 2 underside calculation is unchanged. A 24 × 24 midpoint grid on the square footprint uses compression-only pressure with 150 MN/m³ normal stiffness, 50 MN/m³ tangential stiffness and Coulomb coefficient 0.40. Slip references update only on acceptance. Open cells transmit neither pressure nor shear. Contact area counts positive cells. Uplift is maximum upward travel of a square corner. The small corner rounds are still neglected for underside bearing. Base moments use current force arms about the original truss base centre. Soil parameters remain unmeasured.

## Controlled comparison

| Run | Guys | Walls and mesh | LC3 peak A / B (MPa) | Head travel A / B (mm) | Added closure (mm) | Peak pressure (kPa) | Max lift (mm) |
|---|---|---|---:|---:|---:|---:|---:|
| A | 12 | Original FEM 2, original graph | 5.048 / 8.218 | 32.31 / 32.57 | 19.797 | 104.14 | 0.121 |
| B | 12 | 70°, split graph | 5.048 / 8.218 | 32.31 / 32.57 | 19.797 | 104.14 | 0.121 |
| C | 20 | 90°, split graph | 19.755 / 18.968 | 27.23 / 27.07 | 16.928 | 65.50 | 0 |
| D | 20 | 70°, split graph | 19.755 / 18.968 | 27.23 / 27.07 | 16.928 | 65.50 | 0 |

Head travel is positive towards the opposite tower along the original AB unit vector. Added closure sums both heads' LC3 minus LC2 projections. The [stage summary](../fem/results21/summary.csv) includes both towers at every step. A and B differ in discretisation as well as excavation. The additional `vertical_off` run uses the split graph, new vertical pit and upper guys only. Its response matches B, as C matches D. All 10 mm cases have zero lateral reaction. Even at 5 kN, the smallest sampled normal clearance in a 70° nominal pit is 8.77 mm. The wall angle has no resolved influence along these paths. That conclusion depends on the opening, seating and soil model.

| D stage | Total mass (kg) | A / B travel (mm) | A / B peak (MPa) | Upper range (N) | Intermediate range (N) | A tension (N) | Sag (m) |
|---|---:|---:|---:|---:|---:|---:|---:|
| LC0 | 141.721 | 0.00 / 0.00 | 0.499 / 0.499 | — | — | — | — |
| LC1 | 154.023 | −14.47 / −15.01 | 12.965 / 12.232 | 331–808 | 494–706 | — | — |
| LC2 | 163.544 | 18.80 / 18.58 | 16.626 / 16.062 | 303–908 | 490–693 | 2000.00 | 0.126102 |
| LC3 | 235.544 | 27.23 / 27.07 | 19.755 / 18.968 | 177–1053 | 441–736 | 2524.21 | 3.691648 |

Tower-end guy forces are shown. Standing tension at the B end of the line is 2522.04 N. From B to D the effective horizontal support compliance, added closure divided by the increase in A-end tension, falls from 37.87 to 32.29 mm/kN. Change in sag divided by the 0.70632 kN added weight falls only from 5.050 to 5.048 m/kN. The line dominates that vertical response.

![Standing deflection of both frames, initial geometry grey](../fem/results21/figures/frames.png)

### Load redistribution

![Displacement, sectional bending, axial compression and signed stress](../fem/results21/figures/profiles.png)

[Section cuts](../fem/results21/sections.csv) sum the full upper-side wrenches of **all** crossing members about the current centre of the four chords at each half panel. Report horizontal moment magnitude √(Mx² + My²) and upward Fz on the upper part as sectional compression. The individual tube forces use tension positive. Section peaks are sampled, particularly near the two closely spaced load elevations. Member bending excludes torsion. Peak beam stress is the FEM 1 extreme-fibre von Mises measure. The signed comparison follows the same initially north-facing material generator of each upward chord, rotated at each end, using the FEM 2 axial and bending recovery. Values on opposite sides of a joint may differ.

| LC3 envelope across towers | B | D |
|---|---:|---:|
| Maximum sectional bending (N m) | 432 | 1186 |
| Maximum sectional compression (N) | 4488 | 5518 |
| Largest individual chord compression (N) | 1954 | 3822 |
| Largest tube end bending (N m) | 7.23 | 28.59 |
| Maximum absolute LC3 minus LC2 signed change (MPa) | 1.006 | 3.716 |
| Largest fixed-location range over LC0, LC1, LC2, LC3 (MPa) | 7.392 | 19.504 |

![Lower-panel cuts and fixed chord stress through both attachment elevations](../fem/results21/figures/transition.png)

At A the intermediate pulls sum to (−109, −413, −1158) N. Above the seats the upper part carries the imbalance of the line pull and upper guys. Below them the intermediate horizontal pulls change the shear and hence the bending gradient. At the 7.151 m cut the moment rises from about 7 N m in B to 1186 N m in D. Downward through the seats, sectional compression grows from 3521 N at 7.382 m to 4687 N at 7.109 m, consistent with the downward guy resultant plus local weight. A peak in section bending and a peak in individual tube bending need not coincide. With D, individual chord forces on tower A span −3822 to +1517 N. The additional restraint creates substantial differential chord forces even while the plate rocks less.

The [signed results](../fem/results21/signed.csv) locate the D peak near A chord 3 at the 7100 mm joint. The signed stress at the upper end of its first X34V segment goes from −16.586 to −19.745 MPa under the walker. At the start of the segment just above its loop the change is larger, −6.641 to −10.357 MPa. At the same two locations B gives −2.501 to −3.087 and −2.254 to −2.795 MPa. These are comparisons at matching material points. Subtracting two moving stress maxima would give a different quantity.

| D, LC3 in site axes | Tower A | Tower B |
|---|---:|---:|
| Head translation (mm) | 6.69, 26.43, −0.89 | −9.79, −25.31, −0.96 |
| Head rotation vector (mrad) | −4.58, 1.20, 1.82 | 3.84, −1.49, 3.17 |
| Foundation reaction (N) | 43.9, 161.1, 5106.5 | −52.2, −144.6, 5536.4 |
| Foundation moment (N m) | 19.8, −1.4, −10.8 | −34.2, 16.4, −21.4 |
| Local centre of pressure x, y (mm) | 3.59, 1.05 | −6.70, 0.68 |
| Tilt (mrad) | 0.166 | 0.323 |
| Peak pressure (kPa) | 57.72 | 65.50 |

The pressure centre moves towards the middle of the plate despite the higher vertical force. The peak pressure falls 37.1%. B has 89.1% and 87.5% positive area, D has 100% on both plates. In the 42 two-level settings the model reports no corner opening or sliding at LC0–LC3. The largest tilt there is 2.16 mrad at LC1 with both levels at 3000 N.

![Pressure distributions and corner uplift on common scales](../fem/results21/figures/pressure.png)

### Individual guys and shared anchors

![Tower-end tensions and combined reaction vectors](../fem/results21/figures/forces.png)

[Individual forces, cuts and displacements](../fem/results21/guys.csv) · [Summed ground vectors](../fem/results21/anchors.csv)

| D at LC3 | Intermediate tension at tower (N) | Seat movement east, north, up (mm) |
|---|---:|---|
| A1.0 | 706 | 1.45, 6.19, −0.36 |
| A2 | 441 | 1.25, 6.49, −1.01 |
| A3 | 485 | 1.32, 6.52, −0.93 |
| A4.1 | 730 | 1.61, 6.53, −0.30 |
| B1 | 455 | −2.59, −7.25, −1.03 |
| B2 | 728 | −3.19, −7.16, −0.39 |
| B5 | 736 | −2.92, −6.61, −0.38 |
| B6 | 470 | −2.46, −7.01, −1.03 |

The largest standing ground resultant changes from B4 at 1136 N in B to A4.1 at 1723 N in D. The latter support vector is (+344, −1375, −979) N. Its magnitude exceeds every individual D guy force. The upper A2 drops from 808 N at LC1 to 303 N at LC2 and 177 N at LC3. Its intermediate partner drops from 706 to 490 to 441 N. Combined support reactions use the actual vector directions and ground half-element weights. They cannot be recovered by simply adding the tower-end tensions.

## Pretension interaction

Each cell has its own LC0–LC3 loading sequence with fixed EA on the upper level. The [grid](../fem/results21/grid.csv) includes six separate upper-only controls. The 600 N upper row gives the one-dimensional study, using the same equilibria as the two-dimensional study.

| Intermediate (N) | Added closure (mm) | Peak (MPa) | Max fixed-point change (MPa) | Section bending (N m) | Chord compression (N) | Max anchor (N) |
|---|---:|---:|---:|---:|---:|---:|
| Off | 19.797 | 8.22 | 1.006 | 432 | 1954 | 1136 |
| 300 | 17.148 | 15.33 | 3.437 | 1071 | 3397 | 1443 |
| 600 | 16.928 | 19.75 | 3.716 | 1186 | 3822 | 1723 |
| 1000 | 16.738 | 25.53 | 3.915 | 1292 | 4296 | 2107 |
| 1500 | 16.488 | 32.76 | 4.227 | 1438 | 4905 | 2576 |
| 2000 | 16.741 | 40.05 | 4.002 | 1428 | 5193 | 3044 |
| 2500 | 17.071 | 47.66 | 3.582 | 1467 | 5489 | 3526 |
| 3000 | 17.033 | 55.58 | 3.598 | 1586 | 5969 | 4006 |

![Heatmaps with upper-only controls](../fem/results21/figures/grid.png)

* **Travel.** All 42 two-level cases reduce walker-induced closure relative to the same upper pretension. The range is 16.383–17.148 mm. The minimum occurs at 1500 / 1500 N. The nonmonotone response is consistent with the changing slope of the polyester curve and load redistribution. At 3000 N upper only, the combined LC3 travel is −69.44 mm while the walker still closes the heads by 19.39 mm.
* **Stress and bending.** Every pair increases peak beam stress, maximum individual member bending and maximum absolute LC3 minus LC2 signed change. Eight pairs reduce maximum **sectional** bending. For instance, 2500 / 3000 N reduces it from 326 to 321 N m, but member bending rises from 12.39 to 137.30 N m. The lowest two-level standing peak is 12.10 MPa at 1500 / 300 N. That case already reaches 18.81 MPa during guy installation. The largest standing peak is 55.58 MPa at 600 / 3000 N.
* **Compression.** Sectional compression increases in every pair. Chord compression increases in 41 of 42 pairs. At 1500 / 300 N the more even chord load distribution reduces the largest compression from 2703 to 2651 N despite the section increase from 7658 to 8202 N. The largest standing single-chord compression is 6687 N at 3000 / 1500 N.
* **Concentration and sequence.** The 3000 / 3000 N pair reaches 63.72 MPa on the short segment below the A chord 1 seat and 7.48 kN at A2 during LC1. At LC3 the highest pressure there is 234 kPa and the largest anchor vector is 6.62 kN. Looking only at the standing state misses the largest peak.

For the 42 cells with both levels present, divide the variance of the row and column means by total cell variance. The remainder is the interaction share. Intermediate pretension accounts for 94.4% of peak stress variation and 94.0% of incremental closure variation. Upper pretension accounts for 83.8% of variation in maximum sectional bending, with 15.0% interaction. These are descriptive statistics for equally weighted sampled settings. They do not define an optimum or a safe pretension.

## Fixed-cut loading to 5 kN

![Peak stress, head movement, rocking and unloading at fixed material lengths](../fem/results21/figures/paths.png)

A, B, D, 600 / 2000 and 2000 / 2000 N continue from LC3. Solve for a downward midpoint force as an additional unknown for each A-end target from 2750 to 5000 N at 250 N intervals. The two upper-only curves coincide at plot resolution, so B represents both. Every path retains its own LC2 inventory. The archive field `walker_kg` beyond LC3 encodes applied force divided by gravity. These are quasi-static load points.

| At 5 kN | Outer main cut per side (m) | Downward load (N) | Sag (m) | Combined inward (mm) | Peak (MPa) | Lift (mm) | Least guy tension at tower (N) |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 20.79101 | 3376.7 | 9.1622 | 178.13 | 14.09 | 0.688 | 16.3 |
| B | 20.79101 | 3376.7 | 9.1622 | 178.13 | 14.09 | 0.688 | 16.3 |
| D | 20.79486 | 3363.6 | 9.1279 | 145.08 | 37.49 | 0 | 19.0 |
| 600 / 2000 | 20.79575 | 3362.5 | 9.1253 | 141.32 | 56.77 | 0 | 19.3 |
| 2000 / 2000 | 20.82879 | 3353.0 | 9.1108 | 60.16 | 47.24 | 0 | 1480.2 |

At 5 kN, B reaches 6.65 mrad tilt, 224 kPa peak pressure and a smallest bearing fraction of 71.9%. D retains full area, 0.92 mrad maximum tilt and 110 kPa peak pressure. The upper A2 is nearly unloaded in the 600 N upper branches. All computed guy segments remain tensile. Such low forces are sensitive to weight and installed length. The 2000 / 2000 case keeps substantial tension but begins LC2 with the heads pulled apart by 30.71 mm in total.

All accepted rubber elements remain inside the selected 1270–5200 N measurements. The webbing origin assumption remains important. Across 14,848 intermediate element-state samples including the checks and load ramps, 6712 lie below 1 kN. D reaches only 986 N maximum intermediate tension along the whole path. The model enforces the measured upper limits and flags the low-force region explicitly. No low-force measurement is inferred from equilibrium.

## Numerical verification and limits

[Audit](../fem/results21/audit.json) · [FEM 2 regression](../fem/results21/regression.json) · [Mechanics tests](../fem/test_intermediate.py) · [Geometry tests](../installations/tests/test_loops.py)

* All **56 runs and 336 states** passed. These comprise 42 pretension pairs, six upper-only inclined controls, A, C, the vertical upper-only control, two refinements and three zero-gap probes. D and B are reused grid entries. Five runs include continuation. The largest free force or moment component was 9.80 × 10⁻⁶ N or N m after at most six Newton updates. The largest global imbalance components were 1.87 × 10⁻⁵ N and 0.00152 N m about the site origin. Largest base residuals were 2.19 × 10⁻⁶ N and 1.85 × 10⁻⁷ N m.
* Reintegrating pressures, shears and side reactions with their current arms reproduces the reported support moments within 2 × 10⁻¹² N m. The maximum guy endpoint error was 9.37 × 10⁻¹² m. Reconstructing polyester force from the exported segment lengths agrees within 5.45 × 10⁻⁹ N. The line's largest nodal force residual was 8.08 × 10⁻⁹ N. All shared vector sums agree. Tests also recover the local force and zero applied moment from both adjacent chord ends and check the condensed cable tangent by finite differences.
* Doubling all beam subdivisions and guy segments changes D peak stress from 19.7548 to 19.7479 MPa and closure from 16.9276 to 16.9288 mm. The peak remains at the first X34V brace. Eight walker increments instead of two change D peak by less than 10⁻⁶ MPa. This checks discretisation within the idealised model. Local joint stresses are unresolved.
* Prescribed translations independently exercise first contact, upward release, the inclined force ratio, angular tangent and force transport. For a vertical pit, 21.85 mm horizontal travel penetrates the chord envelope by 1 mm. The original FEM 2 regression instead engages the chord at 10 mm. With zero bottom clearance in D, the plate edges engage from settlement. At 8, 16 and 32 through-thickness intervals, B's LC3 wall resultant is 0.483, 0.347 and 0.322 N. Its upward components are 0.479, 0.337 and 0.313 N. The tiny active patch is poorly resolved on the coarse grid. Its effect on the tower response is negligible here. No baseline conclusion depends on that patch.
* All 31 FEM and 34 installation tests passed, including original line, vertical-wall and native CAD round trips. Recomputing the 71 FEM 2 runs in a separate directory reproduced 365 stages within 1.61 × 10⁻¹⁰ m in head translation, 0.00736 Pa in peak stress and 3.85 × 10⁻¹² m in sag. The historical archives were left in place.

**Physical limits.** The results are conditional on fixed anchors, welded elastic beam joints, a rigid plate, straight untwisted outgoing geometry for cut estimation, reversible material laws and the chosen loading sequence. Ground stiffness, excavation profiles, installation forces, seating and connector details are unverified. A field check should distinguish the A split anchors, measure both levels' tensions and the loop heights, and characterise the sub-kilonewton response and plate settlement. No capacity, buckling, stability, dynamics, fatigue, weld, knot strength or highline ground-clearance assessment is included.

## Reproduction and data access

Run from the repository root with [the pinned numerical environment](../fem/requirements.txt). The optional native step uses system Python, the existing site inputs and the `freecad_env` Conda environment. The solver can use the supplied exports directly.

```bash
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/tmp/fem21mpl
bash installations/scripts/generate_installation.sh installations/configurations/fem21_permarig.json --strict --screenshots
TEST_FREECAD=1 QT_QPA_PLATFORM=offscreen /usr/bin/python3 -B -m unittest discover -s installations/tests
python3 -B -m unittest -v fem.test_fem fem.test_foundation fem.test_intermediate
python3 -B -m fem.study21 --case D
python3 -B -m fem.study21 --case all --jobs 6
python3 -B -m fem.analysis21
python3 -B -m fem.figures21
python3 -B -m fem.study --case all --jobs 6 --output /tmp/reference21
python3 -B -m fem.regression21 /tmp/reference21
```

[Study definitions](../fem/study21.py) use the existing [atomic case writer](../fem/study.py). Completed cases require matching input and solver hashes, mode and array digest. The restart reused 56 of 56. Use `--force` to replace the selected results. The historical FEM 2 analysis also checks solver hashes, so use a separate checkout if regenerating its standard directory. For a single custom study use `python3 -B -m fem.study21 --config fem/fem21.json --output /tmp/custom21`. The JSON replaces top-level sections of `fem/config.json`. Copy full sections when overriding.

* Edit each plan guy's anchor, loop chord, webbing ID or vertical clearance and regenerate CAD. The solver reads the geometry and default loop material from that export. The CAD angle and bottom gap are in degrees and mm. The analysis uses `foundation.angle_deg` and `gap_m` for independent comparisons. Keep those consistent with the plan when changing the physical baseline. Omitting the angle selects the legacy FEM 2 law.
* Set `intermediate.enabled` and `intermediate.preload_N` independently of the upper `guy` settings. Individual `guy_overrides` accept e.g. `{"Mid_A2":{"preload_N":1000},"Mid_B1":{"webbing_id":65}}`. An explicit positive `rest_m` supersedes nominal shortening. Keep the nominal field as a seed and label in that case. Shared anchors must remain fixed. Material changes in solver overrides alone do not redraw the bands.
* Each [compressed state record](../fem/results21/D.json.gz) includes inputs, element ordering, translations, rotations, cuts, guy and highline chains, residuals, support histories, pressure, shear and side samples. Grid rows run from negative to positive local y, columns from negative to positive x. The [matching NumPy archive](../fem/results21/D.npz) holds member forces, bending vectors, torsion, displacements and signed stress at the same ends for all stages. The [extractor](../fem/analysis21.py) verifies fingerprints and generates the CSVs. The [plotter](../fem/figures21.py) uses these archives and the reopened FreeCAD views.

```python
import numpy as np
from fem.study import load
from fem.study21 import OUT

r = load(OUT / "D.json.gz")
print(r["states"]["LC3"]["anchor_reactions_N"]["A4.1"])
with np.load(OUT / "D.npz") as a:
    i = next(i for i, row in enumerate(r["members"])
             if row["element"] == "A/A_X34V_5000_3_Chord_3_seg_2_above")
    print(a["LC3_bending_Nm"][i, 0])
    print(a["LC3_delta_fibre_normal_Pa"][i, 0] / 1e6)
```
