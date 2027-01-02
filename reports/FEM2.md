# FEM 2 — Recessed foundations and guy sensitivity

**The recessed supports redistribute bending away from the feet.** With 600 N nominal preload per guy, EA 400 kN and a 72 kg walker, the highest calculated beam stress moves from the lower H34V chords to the upper X34V chords. The larger of the two peaks falls from 11.30 MPa with corrected geometry and clamps to 8.22 MPa with soil contact. The two heads close an additional 19.80 mm under the walker. Sag changes by only 0.56 mm between these two support models.

**The two major guy parameters affect different outputs.** Over the requested 36 combinations, preload accounts for 96.0% of the variation in peak standing stress. EA accounts for 99.96% of the variation in incremental head closure. Uplift depends on both parameters and their interaction. These are descriptive statistics for the selected grid, with all levels weighted equally.

All 71 configurations and 365 static states converged, including both 5 kN line calculations. The simulations show local slip and partial uplift. No computed state lost the entire contact footprint. **Equilibrium does not establish stability, soil strength, acceptable bearing pressure or structural safety.** The contact properties and actual guy forces are unmeasured.

[CAD assembly](../installations/cad/fem2_permarig.FCStd) · [Results by stage](../fem/results2/summary.csv) · [Guy grid](../fem/results2/grid.csv) · [Contact results](../fem/results2/contacts.csv) · [Individual guy and anchor results](../fem/results2/guys.csv) · [Stress at fixed locations](../fem/results2/signed.csv) · [Numerical audit](../fem/results2/audit.json)

![Four support models and their effects on the two towers](../fem/results2/figures/supports.png)

## Geometry and input evidence

The [new installation](../installations/configurations/fem2_permarig.json) is a separate plan. The [FEM 1 configuration](../fem/config.json), original plan, CAD and results remain available. No change was made to the property or source terrain. The two 12 m stacks retain their H34V 3 m + 4 m and X34V 5 m sections, 70° yaw, XY, 20 mm top plates and fourteen individual attachment positions relative to the trusses. The truss datum is 300 mm below the terrain sample at each tower. The truss top is 11.700 m above that sample and the top plate reference is 11.720 m above it. This treats the reported 300 mm as embedded truss length. The 5 mm plate beneath it puts the bearing surface 305 mm below the sample.

The straight AB separation remains 50.690882 m with −0.136908 m elevation change. All twelve ground anchor XYZ positions are unchanged. Lowering the head shortens each guy independently. For example, A1.0 changes from 17.3794 to 17.1771 m. The [resolved lines](../installations/exports/fem2_permarig/resolved_geometry.json) retain the unstrained geometric endpoint distances separately from the solver's rest lengths.

| Supplied or inherited | Treatment |
|---|---|
| User description of 310 × 310 × 5 mm Litetruss H34V bottom plate, 49 mm overall height, 1.597 kg | One assembly per tower, aluminium alloy unknown. Use total mass directly, lumped at the base centre, distributed equally to restrained feet for the comparison cases. |
| Four connectors and rounded corners | Centres read from the four structural chord nodes at local (±120, ±120) mm. Estimated corner radius 14 mm. Estimated solid frusta taper from 40 to 30 mm diameter over 44 mm inside 42.3 mm bores. No guessed bolt holes, pins or strength. |
| Gravel description, approximate embedment and small clearance | Horizontal bearing plane at each tower. No mechanical tie to the ground. The opening is represented by contact gaps. Surveyed excavation geometry, individual stones and terrain cutouts are unavailable. |
| [FreestyleV1](FEM1.md) | Same second measured assembly run, hardware, total rubber mass, Dyneemite PRO curves, free outer backups with 2.5% extra, 5 m coupled centre with both sleeves and massless splits. Same gravity, beam and cable mesh as the FEM 1 baseline. |

The JSON drives the FreeCAD generator. The plate is a separate compound of five solids on each tower. The [reopened validation](../installations/exports/fem2_permarig/validation_results.json) checks placement, mass property, total height, underside, connector alignment and the graph. The [262 nodes](../installations/exports/fem2_permarig/structural_nodes.csv) and [498 elements](../installations/exports/fem2_permarig/structural_elements.csv) retain 480 beam elements and 18 existing rigid references. The solver uses the existing base centre as a rigid master in the recessed model. The CAD graph remains usable with other restraints. The historical warnings about guy markers lacking legacy graph nodes remain valid. The FEM applies each resolved offset to the rotating top plate. Straight CAD rigging is schematic. The CAD close-ups hide terrain to show the recessed members.

| Reopened installation                                        | Bottom plate                                                          | Assembled foot                                          |
| ------------------------------------------------------------ | --------------------------------------------------------------------- | ------------------------------------------------------- |
| ![Site](../installations/exports/fem2_permarig/axonometric.png) | ![Bottom plate](../installations/exports/fem2_permarig/bottom_plate.png) | ![Foot](../installations/exports/fem2_permarig/recess.png) |

Imagery and elevation © Land Tirol, cadastre © BEV, CC BY 4.0. [Source information](../geodata/README.md#provenance-and-reuse).

## Foundation formulation

[foundation.py](../fem/foundation.py) provides the contact calculations. [installation.py](../fem/installation.py) couples them to the geometrically nonlinear frame and tension-only guy chains. Internal units are m, kg, s, N, Pa and rad. Distances from CAD are divided by 1000. Areas and section inertias use factors 10⁻⁶ and 10⁻¹². Reported kN, MPa, kPa, mm and mrad use factors 10⁻³, 10⁻⁶, 10⁻³, 10³ and 10³ respectively on SI values. X is east, Y north and Z up. Reactions act on the installation. Foundation moments refer to the original truss base centre. Inward motion projects the plate master displacement onto the original 3D AB unit vector at A and its negative at B. Positive closure shortens the span.

![Foundation idealisation](../fem/results2/figures/foundation.png)

### Contact and motion

The four bottom chord ends follow a freely translating and rotating rigid plate. For a point with initial offset r, translation u and current rotation R, displacement is d = u + Rr − r. Bearing is integrated at the midpoints of a 24 × 24 grid on the square underside, including the actual 5 mm eccentricity. Neglecting the four estimated corner rounds increases model area by approximately 0.18%. Denote the signed upward displacement by z and cell area by Aᵢ.

* **Vertical.** Pressure p = kₙ max(−z, 0). The spring shortens under compression. The recovered separation g = z + p/kₙ is nonnegative, p ≥ 0 and p g = 0. Open cells lose both pressure and friction. If all cells open, the plate supplies no bearing or friction. There is no tensile hold-down or independent rotational spring.
* **Tangential.** Form trial resisting traction q = kₜ (dₜ − s) using the saved two-dimensional slip reference s. Project q onto the disk of radius μp. The soil traction is the negative of that projection. On acceptance update s to dₜ minus projected q divided by kₜ. Open cells track free travel without accumulating slip. On recontact the reference interpolates to first touch inside the increment. Cumulative slip is the sum of magnitudes of sliding increments at each cell. A local sliding patch is distinct from rigid translation of the entire plate.
* **Sides.** For each corner chord, eight midpoint samples over the 300 mm embedded length act against two outward face normals in the yawed tower frame. Each reaction is −n kₕ D Δh max(n·d − clearance, 0), with D = 48.3 mm. Displacements interpolate between consecutive chord nodes. The transpose interpolation returns forces and the consistent stiffness to those nodes. Effective clearance is measured from each outer chord face. The wider thin plate edge has no separate side springs. Wall resistance therefore depends on assumed local clearance around the truss, not the overall width of an ideal square pit.
* **Equilibrium.** Spatial moments use current arms crossed with point forces. The tangent includes rotating offsets, normal switching, pressure-dependent Coulomb projection and wall terms. Semismooth Newton iterations recompute active cells from trial geometry. Only accepted equilibria update friction history. Pressure centre is the pressure-weighted mean of original local XY cell coordinates. Contact area counts positive-pressure cells. Uplift is maximum positive vertical motion of the ideal square corners, distinct from settlement at the master.

### Provisional parameters

| Input | Baseline | Sensitivity cases | Basis |
|---|---:|---:|---|
| Vertical kₙ | 150 MN/m³ | 50, 300 | [FHWA GEC 5, Table 8-12](https://www.fhwa.dot.gov/engineering/geotech/pubs/nhi16072.pdf#page=356) gives 125–375 MN/m³ for dense dry or moist sand on a similar 0.3 m square. Use its low end as a granular proxy. The low case allows poorer seating and the high case a stiffer bed. |
| Tangential kₜ | 50 MN/m³ | 10, 150 | Trial shear stiffness one third of normal, bracketed from compliant bedding to equal stiffness. At 50 kPa and μ = 0.40, sliding begins at 0.40 mm of elastic shear displacement for the baseline. |
| Friction μ | 0.40 | 0.15, 0.65 | Deliberately broad assumed interface range equivalent to friction angles of about 8.5°, 21.8° and 33.0°. No aluminium-on-site-gravel test is available. |
| Side kₕ | 30 MN/m³ | 5, 100 | Lower confinement along a shallow exposed edge. At 1 mm closure the choices give 5, 30 and 100 kPa. Test with zero gap so the springs engage. |
| Effective gap per side | 10 mm | 0, 5, 20 mm | User-specified range, with identical gaps on the four faces. |

These are spring moduli per unit loaded area, not Young's moduli or measured ground capacities. Multiplying by area gives N/m. At full contact kₙ times area equals 14.415 MN/m per plate. The model omits yielding or crushing of gravel, lateral earth pressure caps, permanent settlement, groundwater, foundation elasticity and interaction between distinct springs. Bearing pressures are spatial averages at this resolution.

## Coupled stages and restraint comparison

LC0 applies tube and plate gravity. LC1 activates guys with gravity and initial rest length equal to each new geometric length divided by (1 + nominal preload / EA). The 35 g/m density and rigid anchors follow FEM 1. Nominal preload imposes an initial strain, so actual forces change when both heads move. LC2 solves for the two equal outer cuts simultaneously with frame equilibrium at 2000 N on the first A-end element. LC3 locks every material length and adds 353.16 N, then 706.32 N total at the middle node. Installation and guy activation are single equilibrium events. Frictional history is conditional on this assumed sequence. Each comparison starts independently from LC0.

| Standing case | A / B peak MPa | A / B inward mm | Added closure mm | Sag m | A axial N |
|---|---:|---:|---:|---:|---:|
| Original FEM 1 fixed | 10.119 / 11.671 | 31.73 / 31.85 | 19.384 | 3.692867 | 2522.93 |
| Lowered fixed | 9.788 / 11.300 | 30.56 / 30.47 | 18.710 | 3.692534 | 2523.28 |
| Lowered, four individual pins | 9.134 / 10.484 | 30.56 / 30.48 | 18.714 | 3.692535 | 2523.28 |
| Lowered, recessed | 5.048 / 8.218 | 32.31 / 32.57 | 19.797 | 3.693090 | 2522.72 |

The geometry change reduces peak B stress by 3.2% with clamps retained. The added plate mass acts directly at the restrained feet and adds 15.67 N to each vertical reaction. Changing only the lowered support model from clamps to recessed contact reduces the peak by a further 27.3%. Four individual pins still permit a restoring couple between fixed foot translations, including tensile reactions. Contact limits that couple by unloading the opposite side. These comparisons do not infer a safety margin from a change of governing member.

![Standing deflection and stress on a common scale](../fem/results2/figures/towers.png)

### Recessed baseline

| Stage | Mass kg | A / B inward mm | A / B peak MPa | A / B bearing area % | Newton updates | Last free component |
|---|---:|---:|---:|---:|---:|---:|
| LC0 | 141.721 | 0.00 / 0.00 | 0.499 / 0.499 | 100 / 100 | 2 | 1.24e−8 |
| LC1 | 148.706 | −16.72 / −16.92 | 3.309 / 2.858 | 99.7 / 100 | 3 | 4.49e−8 |
| LC2 | 158.226 | 22.44 / 22.65 | 4.415 / 7.079 | 98.1 / 95.8 | 4 | 1.34e−8 |
| LC3 | 230.226 | 32.31 / 32.57 | 5.048 / 8.218 | 89.1 / 87.5 | 5 | 5.74e−7 |

LC0 has no guys or highline. LC1 has no highline. The coupled cut per outer main is 20.791013 m. LC2 sag is 0.126074 m and A / B tension is 2000.00 / 1999.76 N. LC3 sag is 3.693090 m with 2522.72 / 2520.55 N. The line uses the full force vector on the rotating AB point, including terminal lumped gravity.

| LC3 result in site coordinates | A | B |
|---|---:|---:|
| Head displacement XYZ, mm | 7.353, 31.555, −0.747 | −11.864, −30.420, −0.832 |
| Added head displacement from LC2, mm | 2.216, 9.656, −0.114 | −3.300, −9.362, −0.131 |
| Head rotation vector, mrad | −2.452, 0.597, 1.872 | 1.585, −0.749, 3.055 |
| Chord range, N | −1609 to −457 | −1954 to −63 |
| Diagonal range, N | −107 to 80 | −170 to 131 |
| Maximum member bending, N m | 4.99 | 7.23 |
| Foundation reaction XYZ, N | −5.05, −24.21, 4048.78 | 14.00, 46.79, 4505.57 |
| Foundation moment XYZ, N m | 247.83, −58.60, −11.60 | −269.57, 99.44, −18.88 |
| Plate tilt, mrad | 2.295 | 2.595 |
| Pressure centre local XY, mm | 62.50, 7.33 | −63.82, 0.28 |
| Maximum pressure, kPa | 98.61 | 104.14 |
| Maximum corner uplift, mm | 0.121 | 0.097 |
| Sliding area at LC3, cm² | 33.37 | 43.38 |
| Maximum accumulated local slip, mm | 0.033 | 0.047 |

![Pressure and separation by stage](../fem/results2/figures/pressure.png)

### Signed stress at consistent material locations

Beam peaks use FEM 1 extreme-fibre von Mises recovery including torsion. For a second comparison, track the same tube generator at the same end of each exported element. Its radial reference is the normalized cross product of the original chord axis with the least-aligned Cartesian basis vector. For these upward chords it points north. The material axis d and radial direction u rotate with the end. Signed normal stress is N/A plus s r (M × u)·d / I, with s = −1 at the first end and +1 at the last. Positive means tension. These values differ from maxima over a circumference.

| Location in [signed.csv](../fem/results2/signed.csv) | LC2 normal MPa | LC3 axial + bending MPa | LC3 normal MPa | Change MPa |
|---|---:|---:|---:|---:|
| A foot, chord 3 segment 1 start | −3.149 | −3.768 − 0.115 | −3.882 | −0.733 |
| B foot, chord 4 segment 2 start | −2.538 | −3.879 + 0.807 | −3.072 | −0.534 |
| A top, chord 1 segment 12 end | −3.132 | −4.111 + 0.486 | −3.624 | −0.493 |
| B top, chord 3 segment 12 end | −6.438 | −6.346 − 1.098 | −7.444 | −1.006 |

For example, the B foot comparison location is 100 mm above the truss datum. Its LC3 signed stress is −6.983 MPa with corrected clamps and −3.072 MPa with contact. At the B top the same comparison is −8.016 versus −7.444 MPa. The degree of stress relief is therefore very different along the tower.

## Guy sensitivity

![Standing tensions and redistribution](../fem/results2/figures/guys.png)

All twelve guys remain in tension in the baseline. At a nominal 600 N each, actual plate-end tensions span 306–842 N after guy installation, 257–973 N after line installation and 117–1139 N standing. A2 unloads from 842 to 117 N while B4 rises from 308 to 1139 N. [guys.csv](../fem/results2/guys.csv) gives every guy's nominal preload, EA, both actual end tensions, elongation, rest length and three ground reaction components for all active stages. Force applied to the anchor is the negative of the reported support reaction.

![All 36 combinations of nominal tension and rigidity](../fem/results2/figures/grid.png)

The outlined baseline and all other grid points were independently sized at LC2. For each observable, the [analysis](../fem/analysis.py) divides the variance of the six row means and six column means by total cell variance. The remainder is the interaction share. This decomposition depends on the chosen discrete levels and does not imply a probability distribution of field conditions.

* **Stress.** At EA 400 kN, raising nominal preload from 600 to 3000 N raises the LC3 maximum from 8.22 to 14.99 MPa. Larger guy forces add vertical compression even as the head changes direction. The lowest and highest grid peaks are about 8.05 and 17.29 MPa.
* **Head movement.** Total inward motion can be negative. At 3000 N and EA 100 kN the guy system pulls the heads apart by a combined 278 mm relative to CAD even after the walker steps on. The walker still moves them inward by 72 mm relative to LC2. Comparing only the final displacement would conceal this distinction.
* **Compliance.** At 600 N, increasing EA from 100 to 3200 kN reduces combined incremental closure from 74.1 to 3.05 mm. The corresponding closure divided by the increase in A-end axial tension falls from about 150 to 5.75 mm/kN, with 37.9 mm/kN at baseline. The secant vertical compliance, change in chord-relative sag divided by 0.70632 kN, changes much less, from 5.09 to 5.04 m/kN. The line itself supplies most vertical compliance.
* **Foundation.** EA explains about 61% of tilt variation. For corner uplift, the interaction accounts for 45%, EA for 37% and preload for 18%. At 100 kN, raising preload initially closes the outer edges, but at the largest preload the outward rotation opens the opposite side. The smallest contact area observed was 0.04188 m² at A, about 44% of its footprint, at 600 N and 100 kN. The largest standing grid pressure was about 361 kPa. The linear soil law supplies no bearing-capacity check.

### Mixed guys

Classify a guy as front when its horizontal direction from plate to anchor has a positive dot product with the direction to the opposite tower. The front group comprises A2, A3, B1 and B6. The remaining eight are rear. All have 600 N nominal preload. The JSON `guy_overrides` maps full IDs such as `Guy_A1.0` to individual EA, mass, preload or anchor stiffness values.

| Front / rear EA (kN) | Added closure mm | Peak MPa | Maximum lift mm |
|---|---:|---:|---:|
| 100 / 1600 | 7.03 | 8.80 | 0 |
| 1600 / 100 | 97.25 | 7.90 | 1.631 |
| 200 / 800 | 12.64 | 8.66 | 0 |
| 800 / 200 | 49.36 | 7.95 | 0.573 |

The compliant rear arrangement allows much larger inward travel. In the 1600 / 100 case the four front guys unload to about 12–18 N while the rear guys take most of the horizontal reaction. A lower peak stress can therefore coincide with appreciably greater rocking and closure.

## Highline loading

![Separate structural responses for the three paths](../fem/results2/figures/loads.png)

The plotted force is the A-end axial tension for explicit line states. The prescribed branch uses the actual A resultant. A scalar tension by itself does not specify the applied moment or the vertical load.

1. **Changed installation.** Independent unloaded equilibrium at 1.5 to 5.0 kN in 0.5 kN steps. The solver changes the outer cuts to meet the A-end force target. The original 2 kN state is reused.
2. **Load on fixed cuts.** Install once at 2 kN. Apply the 36 kg equivalent increment and then 72 kg. Continue with 2.75 to 5.00 kN A-end targets in 0.25 kN steps. Each solve adds a scalar unknown downward midpoint load and one force equation. It uses the preceding converged force variables as the seed. The solved downward load increases monotonically to 3376.7 N. The archive's `walker_kg` above LC3 is the force divided by g for the existing lumped-load API. These are quasi-static external forces, with no inference about human masses or dynamic events.
3. **Structural force envelope.** From LC1 with no explicit line, step nominal T from 1.0 to 6.0 kN in 0.5 kN steps. Recompute the current AB chord unit vector e inside each frame iteration. Apply ±T√(1−v²)e − vT ẑ at the two rotating attachment points, v = 0.16, approximately the baseline standing downward fraction. Horizontal components cancel. The prescribed loads have the same net force and moment as a 2vT downward force at the current chord midpoint. The slight support elevation difference makes the two resultants differ slightly from nominal T. No line self-weight, sag, elongation or cut is inferred for this branch.

The selected complete B_4_60_m2 run covers 1270–5200 N. A 1 kN installation and a 6 kN rubber force lie outside those measurements. They are investigated only on the structural branch. All accepted explicit rubber elements stayed within the measured domain. The retained webbing models still use the FEM 1 origin assumption at low force, notably in lightly loaded backups. There is no upper extrapolation.

| Nominal 5 kN comparison | Installed unloaded | Fixed cuts | Prescribed |
|---|---:|---:|---:|
| Outer main rest length per side (m) | 19.17990 | 20.79101 | — |
| Sag (m) | 0.05535 | 9.16215 | — |
| Downward pull A / B (N) | 59.5 / 32.5 | 1749.3 / 1720.8 | 813.4 / 786.6 |
| Combined inward displacement (mm) | 193.05 | 178.13 | 190.57 |
| Peak beam stress (MPa) | 16.10 | 14.09 | 15.44 |
| Maximum corner lift (mm) | 1.095 | 0.688 | 0.933 |

The fixed-cut case has less horizontal pull and more downward force. The soil remains in contact over more area. At nominal 6 kN the prescribed model reaches 18.42 MPa, 244.9 mm combined inward motion and 1.29 mm maximum corner lift. These results belong to the assumed force directions alone. No clearance calculation is included even at large sag.

## Contact sensitivity and numerical verification

| Wall gap per side | LC3 side force A / B (N) | A / B peak MPa | Largest uplift mm |
|---|---:|---:|---:|
| 0 mm | 250 / 286 | 5.579 / 8.248 | 0.102 |
| 5 mm | 0 / 0 | 5.048 / 8.218 | 0.121 |
| 10 mm | 0 / 0 | 5.048 / 8.218 | 0.121 |
| 20 mm | 0 / 0 | 5.048 / 8.218 | 0.121 |

At baseline preload and rigidity the three nonzero gaps stay open. The wall stiffness study therefore uses zero gap. Increasing kₕ from 5 to 100 MN/m³ raises B's lateral reaction from 58 to 621 N. Changing kₙ from 50 to 300 MN/m³ at 10 mm changes peak pressure from 69.5 to 138.1 kPa and maximum uplift from zero to 0.249 mm. A stiffer bed can unload one edge at a smaller tilt. Across μ = 0.15 to 0.65, peak stress changes by only 0.002 MPa, while maximum local slip changes from 0.074 to 0.032 mm.

### Verification independent of the installation

[Contact tests](../fem/test_foundation.py) use a prescribed rigid motion and analytical resultant or a known force and calculated settlement. They cover centred loads of 1, 500 and 24,000 N, eccentric linear compression, reversing rocking, half-area contact, opening and recontact, a diagonal tangential path through stick and slide, Coulomb unloading, the spatial tangent and gap closure. For a frictionless half-width triangular pressure block the resultant is kₙ |sin θ| w³ / 8 and the pressure centre lies w/3 from the centre. Its midpoint integration error decreases by a factor of four on each mesh doubling. The wall test checks both total force and the 150 mm resultant height after 1 mm of closure, then unloads. Separate integration checks exercise the assembled frame and original rigid 50 m regression.

| Bearing cells per side | B pressure kPa | B area m² | B stress MPa | Combined added closure mm |
|---:|---:|---:|---:|---:|
| 6 | 96.90 | 0.08008 | 8.2152 | 19.7986 |
| 12 | 101.71 | 0.08809 | 8.2177 | 19.7977 |
| 24 | 104.14 | 0.08409 | 8.2183 | 19.7969 |
| 48 | 105.39 | 0.08409 | 8.2184 | 19.7967 |
| 96 | 106.02 | 0.08489 | 8.2185 | 19.7967 |

The peak is sampled at cell centres. Mesh refinement moves the outer samples closer to the edge. Bearing area changes in discrete cell increments. At zero gap, 4, 8, 16 and 32 wall samples per chord face give B lateral forces of 286.52, 286.40, 286.36 and 286.35 N. The frame and cable discretisation remains at the [FEM 1 setting](FEM1.md#mesh-refinement).

**Slip is less resolved than global response.** With 24 bearing cells per side, refining the walker ramp from two to eight increments changes the peak stress by less than 0.00001 MPa and sag by less than 0.001 mm but moves B's largest accumulated local slip from 0.047 to 0.070 mm. With two increments and 96 cells it reaches 0.074 mm. Treat local slip maxima and the precise boundary of sliding as provisional. Across all cases the largest accumulated sliding distance of any one cell was 0.204 mm, on B with the lowest tangential stiffness. This measures a local history, not net foundation drift. The model contains no progressive damage, wear or cyclic accumulation law.

### Residuals and limitations

For convergence, the largest free component must be below 10⁻⁵ N or N m. The envelope of the [independently audited results](../fem/results2/audit.json) was 9.90 × 10⁻⁶, with at most 12 frame updates. Maximum absolute global force and moment components were 1.56 × 10⁻⁵ N and 0.00127 N m about the site origin. Largest foot equilibrium residuals were 4.08 × 10⁻⁶ N and 5.61 × 10⁻⁷ N m. The contact law checks nonnegative pressure and recovered gap, complementarity and the friction cone at 10⁻⁵ Pa tolerance. Reintegrating the exported traction fields, lever arms and wall forces reproduced support moments within 2 × 10⁻¹² N m. Guy closure errors were below 10⁻¹¹ m. Line force errors were below 9 × 10⁻⁹ N.

No study run stopped for lost equilibrium or material range. Independent tests include complete separation. The model has no hidden tie-down if contact vanishes. An unsupported mechanism can produce a singular solve. A stopped solve indicates numerical failure or a domain limit and does not classify structural instability. Finite rotations, small elastic distortions and beam stresses follow FEM 1. Neither the assembly validation nor this parameter study resolves measured installation sequence, soil stratification, truss welds, connector flexibility, local yielding, plate elasticity, real guy constitutive curves, terrain contact with the highline, stability, dynamic loading or fatigue. The highest-priority field inputs are the individual installed guy forces and axial curves, plate seating and settlement under known loads, and side clearance profiles.

## Reproducibility and archive format

Run from the repository root in the [FEM 1 environment](../fem/requirements.txt). The CAD step requires the existing system Python, site data and Conda FreeCAD environment. Solver runs can use the included exports. The original commands in [FEM1.md](FEM1.md) remain available.

```bash
bash installations/scripts/generate_installation.sh installations/configurations/fem2_permarig.json --strict --screenshots
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/tmp/fem2mpl
python3 -B -m unittest -v fem.test_fem fem.test_foundation
TEST_FREECAD=1 QT_QPA_PLATFORM=offscreen /usr/bin/python3 -B -m unittest discover -s installations/tests
python3 -B -m fem.study --case g600_400
python3 -B -m fem.study --case midpoint
python3 -B -m fem.study --case all --jobs 6
python3 -B -m fem.analysis
python3 -B -m fem.figures
```

All 21 FEM tests and 31 installation tests passed, including the native FreeCAD round trips. Running the complete study again reused 71 of 71 archives. [study.py](../fem/study.py) defines the variants. Grid IDs use nominal N followed by EA in kN. `--force` recomputes selected runs. Use `--config fem/fem2.json --output /tmp/my-run` for an individual custom run. The [FEM 2 file](../fem/fem2.json) replaces top-level sections of [the original configuration](../fem/config.json). Include complete sections when overriding them. The analysis and plotting commands consume the standard full study directory.

Each run writes a [compressed JSON record](../fem/results2/g600_400.json.gz) with configuration, material and geometry hashes, solver file hashes, member order, reference coordinates, per-stage convergence, tower cuts and rotations, individual guys, anchors, pressure and shear grids, slip distance, wall samples, force vectors and highline inventory. Rows of a contact grid follow increasing local Y and columns increasing local X. The matching [NumPy archive](../fem/results2/g600_400.npz) holds member arrays in the same order, indexed by stage plus field name, including signed stress increments. Outputs use atomic per-file replacement. On restart a completed case must match its inputs, solver fingerprint and array digest. An unsuccessful equilibrium retains its earlier accepted stages and a failure description. Resume operates at the run level.

```python
import numpy as np
from fem.study import OUT, load

run = load(OUT / "g600_400.json.gz")
print(run["states"]["LC3"]["contact"]["B"]["cop_local_m"])
with np.load(OUT / "g600_400.npz") as data:
    i = next(i for i, m in enumerate(run["members"])
             if m["element"] == "B/B_X34V_5000_3_Chord_3_seg_12")
    print(data["LC3_delta_fibre_normal_Pa"][i, 1] / 1e6)
```
