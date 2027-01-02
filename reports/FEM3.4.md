# FEM 3.4 — Coupled highline and tower dynamics

**Pumping is close to quasi-static at the heads. A leashfall also excites fast, local stress reversals.** The largest nominal coupled tube stress was 26.08 MPa on A during the upper-turn fall. The largest half-range in the full-rate arrest windows was 6.88 MPa in an end member on A during standing release. Refining the line changed the critical member and reduced that half-range to 5.66 MPa. The cyclic ranking remains open.

[Standing release](../fem/results34/stand.gif) · [Slow-motion comparison](../fem/results34/stand_slow.gif) · [Ascent release](../fem/results34/ascent.gif) · [Upper turn and remount](../fem/results34/seat.gif) · [Case ledger](../fem/results34/cases.csv) · [Both towers](../fem/results34/response.csv) · [Reproduction](#reproduction)

![Matched release histories and structural feedback](../fem/results34/arrest.png)

## Experiment and evidence

These are numerical experiments on the [FEM 2.1 D installation](FEM2.1.md). Each 12 m frame has 244 spatial beam segments, six upper guys and four middle strands, eight intervals per guy and 942 free coordinates. Retain the 175 mm eccentric exits, welded offsets, section inventory, 100 g splice allowances, gravity, 24 × 24 tensionless bearing patches per recessed base, friction and inclined walls. The [configuration](../fem/fem21.json) supplements the [base inventory](../fem/config.json). Upper trial EA is 400 kN at 35 g/m. Middle guys use the Half-Marathon ID 65 law at 48.5 g/m. Nominal 600 N at both levels determines unloaded cuts. Tensions change considerably during installation.

The [tree observations](FEM3.3b.md) support a roughly 3.3 s oscillation, the 74 kg walker and the approximate leash length. The reported first-rebound remount motivates one branch. The five force logs cannot identify the release pose, contact work, drag or tower reactions. Their 50 m span, B_4_56 assemblies, 1.46 kN plateau and tentative 0.82662 multiplier stay with the tree rig. See [continuous pumping](FEM3.3c.md), [tape mechanics](FEM3.3d.md), [spatial modes](FEM3.3e.md) and [grasp and seating](FEM3.3f.md). No measurement establishes the stresses below. Capacity, ground suitability, clearance, operational settings and fatigue life remain outside scope.

### Installation and interface

The [preparation](../fem/freestyle/model.py) stages gravity and bearing, activates the guys, and solves the original unloaded 2 kN A-end inverse problem before the ring. Lock the resulting 20.794858 m outer main cuts in D. Install the 58 g ring, then add half and full walker weight for occupied starts. Include splice mass and re-equilibrate the expanded chains. Fit the taped mesh and iterate the actual terminal pulls and both deformed exits from the same committed soil state until the force change is below 2 µN. The bare nominal exit span of 50.691 m becomes 50.65349 m empty and 50.63608 m occupied with B about 137 mm lower. A/B pulls are 1999.62/1999.36 N empty and 2539.44/2537.21 N occupied. Independent installation variants solve their own cuts at the same target.

Both B_4_60_m2 assemblies use their original loading chart, internal and external limiter proxies, junction hardware and terminal masses. The outer backups carry 2.5% extra cut. The 5 m sleeved trickzone retains both paths on shared nodes. The [shooting solve](../fem/tapes/model.py) uses the installed span, elevation and local force basis. Four sliding eyes per outer pair follow independent 3–5 m bays from seed 11, 5 mm clearance, 2 kN/m and friction coefficient 0.05. Their physical locations are assumed. Positive-strain relaxation starts equilibrated, with rubber 4400 N and 80 ms, web 120 kN and 1 ms. The [existing vertical air law](../fem/pumping/air.py) uses still air, 30 mm width, full backup exposure and 0.6 m² body area. Integrate exact free-node drag in two half steps per structural interval. Include prescribed-end drag in traction, impulse and dissipation. No lateral aerodynamic force was added.

The [3.3a iteration](FEM3.3a.md#coupling-equations) transports each arm with finite rotation. Every Verlet tick uses the moving exit position, velocity and acceleration. Plate traction includes terminal weight and subtracts terminal inertia once. Apply the spatial arm cross force through the rotation-vector Jacobian. The [solver](../fem/coupled/solver.py) uses impulse Newmark, the [3.3a.1 discrete guy gradient](FEM3.3a.1.md), and 1% Rayleigh targets at 5 and 80 Hz. Iterate to 0.002 N or N m mean wrench, 2 µJ incremental work and 2 µm/s exit speed change with a 0.001 N or N m structural tolerance. The 0.05 J per-step restoring-work guard remains active. Failed trials discard contact, tape, grip and relaxation updates. Soil returns always use the accepted start history.

### Matched controls and clocks

* **A** fixes both exits at the common deformed equilibrium. **B** simultaneously receives that run's unfiltered vector reactions at its own rotating arms. These two records share the prefix `AB`. B draws external work. Its motion cannot change A.
* **C** closes both ports. C minus A measures force feedback. C minus B measures its structural consequence. The independent static checks separate dynamic response from load feedback.
* The centre material label carries the ring. The walker has a workless longitudinal guide, lateral and vertical motion, 9 kN/m compliant foot, 3 kN/m foot shear, 1.08 m reach, 2.6 kN vertical actuator limit before shear coupling, and 1.25 m unilateral leash with EA 50 kN. The 10 ms smooth loss of foot support removes stored energy explicitly. No reset occurs at release.
* The fixed-exit linearized occupied transverse and vertical frequencies were 0.250 and 0.285 Hz. Use a 3.5 s command with 0.55 s ramps and 0.1 s initial delay. Moderate and strong strokes are 0.20 and 0.35 m. Three cycles end extended, followed by one undriven period. The lateral case adds 0.15 m/s to the walker at launch, 0.833 J and 11.1 N s in the initial state.
* Empty and occupied controls last 0.25 s. Standing release lasts 5 s. The strong train branches at 9.80 s into ascent release and continued support. The latter ends the command at 10.50 s and releases at 10.82 s. Ascent and upper-turn records end at 15 and 17 s, covering first rebound and several seconds of ringing. The passive and remount branches resume the same 12 s checkpoint before the first bottom. The 0.45 s wait, reach and speed gates and 1.15 s active motion follow 3.3f. The [case definitions](../fem/freestyle/run.py) preserve the absolute clock.

## What moved and what carried load

Maxima are over each entire record. Pull is the larger terminal resultant in kN. B and C stresses are peak section von Mises in MPa. Closure is the greatest reduction in C exit distance from that experiment's start.

| Case | A pull | C pull | B stress | C tower A | C tower B | Closure mm |
|---|---:|---:|---:|---:|---:|---:|
| 0 empty | 2.000 | 2.000 | 16.62 | 16.62 | 16.06 | 0 |
| 0 standing | 2.539 | 2.539 | 19.84 | 19.84 | 19.05 | 0 |
| 1 standing fall | 3.019 | 3.015 | 24.77 | 23.17 | 22.78 | 16.84 |
| 2 moderate | 2.737 | 2.736 | 21.01 | 21.00 | 20.12 | 6.24 |
| 2 strong | 2.899 | 2.897 | 21.98 | 21.97 | 21.00 | 11.35 |
| 3 ascent | 3.117 | 3.076 | 24.23 | 23.38 | 22.76 | 17.52 |
| 4 upper turn, hanging | 3.447 | 3.432 | 27.19 | 26.08 | 24.54 | 29.66 |
| 5 first remount | 3.447 | 3.432 | 27.19 | 26.08 | 24.54 | 29.66 |
| 6 lateral | 2.900 | 2.897 | 22.07 | 22.04 | 20.95 | 11.37 |

Standing engagement occurs at 0.109 s and the first bottom at 1.723 s. The COM descends 3.957 m. C ascent and upper release velocities are +2.949 and +0.133 m/s. Their first bottoms occur at 11.957 and 12.573 s and maximum descents from initial standing are 4.173 and 5.076 m. The peak leash forces for standing, ascent and upper release are 1.566, 1.528 and 1.700 kN. Feedback reduced the **largest anchor resultant** by 5, 41 and 15 N respectively. It increased ascent leash tension by 20 N. These effects vary by observable and some are comparable to numerical spread.

The grip starts at 13.023 s, seating at 14.082 s. In the 15–17 s window the sampled A crest changes from 3.222 kN at 15.882 s to 3.108 kN at 16.096 s. The secondary A/B stress peaks change from 24.11/22.84 to 23.44/22.27 MPa. The arrest is identical. The magnitude depends on assumed active work and contact losses.

During strong pumping A's [successive fixed-fibre half-ranges](../fem/results34/cycles.csv) grow from 0.77 to 1.42 to 2.12 MPa and reach 2.27 in the coast. Moderate values are 0.43, 0.81, 1.16 and 1.20. Strong mean peak spacing shifts from 3.500 to 3.504 s and COM rise from 1.725 to 1.734 m. Lateral launch gives 97 mm transverse COM travel from centre. A/B transverse head maxima grow from 0.44/0.19 to 0.71/0.58 mm, while twist changes from 0.25/0.47 to 0.36/0.37 mrad. Lateral anchor peaks rise from about 3 N to 12–13 N. No sustained lateral instability is established.

### Material points and amplification

![Peak distributions and full-rate signed stresses](../fem/results34/stress.png)

Both upper-turn maxima occur near 12.48 s on the first X34V segments, chord 3 on A and chord 1 on B. The [member map](../fem/results34/members.csv) gives peak position and time. The figure expands horizontal section geometry fivefold, with vertical metres above base. Over 10 ms samples the maximum secondary stresses are 13.52/12.40 MPa. Principal stress extrema from axial plus bending normal stress and torsional shear are +18.70/−26.02 on A and +15.59/−24.52 MPa on B. A sees −5.51 to +2.76 kN axial, 36.3 N m bending and 1.71 N m torsion. B sees −5.02 to +2.26 kN, 33.1 and 2.81 N m. No local weld, contact or buckling recovery is implied.

The [response table](../fem/results34/response.csv) separates initial, time mean, range and half-range. Evaluate both ends and 16 fixed circumferential generators. [Sampled histories](../fem/results34/fibres.csv) follow the selected generator, never a migrating maximum. The 10 ms search understates fast cycles. [Full-rate replays](../fem/results34/native.csv) apply the archived structural-step force vectors with predicted midpoint arms and repeat the search every step over 2.5 s starting at 0, 9.8 or 10.5 s. The maximum replay head discrepancy at common 2 ms times is below 0.000031 mm. The A/B half-ranges are 6.88/5.96 MPa standing, 5.70/5.76 ascent and 6.24/6.17 upper. On A the standing critical generator is the 4 m H34V end member F1_2 at 90°, initially −4.28 MPa, reaching −11.10 and +2.65 MPa. Sampling it every 10 ms gives only 5.45 MPa half-range. A strict ranking across full histories and meshes is unwarranted.

The [84 nonlinear static comparisons](../fem/results34/static.csv) independently ramp from installed history to simultaneous vector loads at each tower's sampled maximum pull, largest fibre excursion and greatest absolute inward-axis travel. The static arm rotates with the solution. This reference omits previous dynamic slip. A singular trial during load continuation required subdivision. All final residuals are below 0.000016 N or N m. Compare increments from preload and omit ratios below 1 MPa or 1 mm reference magnitude. For strong pumping at maximum pull, A travels 5.68 mm against 5.66 static and its fibre changes −2.49 MPa against −2.48. Upper-turn A travel reaches 15.46 mm against 14.72 static.

[Another 36 checks](../fem/results34/extrema.csv) match the mean vector for the interval ending at each full-rate signed extreme. Upper-turn compressive increments on A/B are 1.12 times static. At 0.406 s standing A changes −6.82 MPa against −0.05 static. The absolute excess is −6.77 MPa. **The slow envelope can follow equilibrium while secondary members ring strongly.** The highest total stress and greatest cyclic response have different physical origins.

### Guys and ground

![Guy redistribution and pressure with cumulative patch slip](../fem/results34/supports.png)

[Installed and transient tensions](../fem/results34/guys.csv) include head and anywhere-along-strand slack times and returns. In the upper fall A2 unloads from 173 to 33 N at the head while A4.1 reaches 1257 N from 1016 N. Middle A2 falls from 439 to 342 N. B4 rises from 1057 to 1305 N and middle B5 from 737 to 818 N. The lowest tension anywhere in this coupled record is 29 N. Nominal coupled runs retain all bearing patches, no guy slack and no additional plastic slip. One-way ascent produces 0.053 mm patch slip on B.

Upper-turn A/B bearing pressures reach 76/84 kPa, horizontal resultant 372/379 N, vertical 6.02/6.55 kN, base rotation changes 0.58/0.61 mrad and horizontal drift 0.063/0.059 mm. The inward head motions are 15.46/14.58 mm. Peak spatial exit moments are 165/159 N m and bungee extensions 1.26/1.25 m. The maxima need not coincide. Total head speed reaches 0.204/0.235 m/s. Acceleration is especially sensitive to time resolution.

### Spectra and ringing

![Applied force spectra, compliance, matched static checks and filters](../fem/results34/frequency.png)

Solve the full occupied prestressed tangent with contact frozen and the highline represented by the equilibrium end forces. [Modes](../fem/results34/modes.csv) and [selected mass-normalized shapes](../fem/results34/shapes.csv) use the 3.2 classification. Bending and foundation rocking mix strongly. A has a guy mode at 2.35 Hz, lateral rocking at 5.68 Hz, longitudinal response at 11.32 Hz, twist at 15.75 and 39.53 Hz and a second strong response at 24.75 Hz. The [compliance](../fem/results34/frf.csv) uses the actual Rayleigh coefficients. [Modal projections](../fem/results34/participation.csv) below 45 Hz include forced deflection. They give a standing peak potential proxy of 1.41 J in A's 11.32 Hz shape and 0.95 J at 24.75 Hz. B shows strong mixed 7.12 and 11.21 Hz response. Torsional projections are smaller, about 0.01 J. These linearized projections cannot partition nonlinear energy exactly.

[Hann spectra](../fem/results34/bands.csv) use simultaneous 4 kHz interval means. Pumping is strongest at 0.286 Hz. The A vector RMS from 6–18 Hz rises from 1.73 N strong pumping to 14.4 N standing and 15.9 N upper release. In 40–100 Hz it rises from 0.83 to 14.9 and 7.4 N. [Ringing](../fem/results34/ringing.csv) uses a two-pass fourth-order 5–80 Hz Butterworth filter on 500 Hz head motion. Standing A RMS falls from 1.73 mm in the first half second to 0.065 mm at 4–4.5 s. Upper A falls from 1.22 mm at 0.5–1 s after slip to 0.067 mm at 5.5–6 s. The line continues driving the towers, so these are forced tails.

[Matched nonlinear replays](../fem/results34/filtered.csv) filter each force component at 6, 40 or 100 Hz with a fourth-order Butterworth applied forward and backward, one second constant padding, then recompute the arm. For standing C on A, raw/100/40/6 Hz gives peak VM 23.17/23.16/23.18/22.52 MPa, end-member half-range 6.88/6.21/5.05/0.93 MPa and acceleration 76/54/38/2.5 m/s². The fixed-line source also loses most local amplitude at 6 Hz. High frequencies materially affect local stress and acceleration. Filtering is a diagnostic only.

## Energy, momentum and numerical verification

![Energy transfers and loss histories](../fem/results34/energy.png)

[Storage](../fem/results34/storage.csv) separates walker, distributed inventory, ring, web, rubber, two relaxation branches, leash, foot, tape eyes, seat, frame, guys, gravity and foundation springs including walls. Work and loss columns in the case ledger are joules. The physical signs are

    R_line = ΔE_line + D_air + D_web + D_rubber + D_slide + D_release
             + D_grip + D_cushion + D_lateral − W_leg − W_pull − W_support
    R_tower = ΔE_tower + D_Rayleigh + D_soil − Q_mean · Δq
    R_total = ΔE_all + ΣD − W_leg − W_pull

Subtract the externally supplied plate work from the last equation for AB only. Independently integrate terminal power in local axes and eccentric plate power in global axes. Monitor the difference between the latter and the structural impulse work. Integrate external momentum from weights, guide, drag, ground, anchor and damping resultants including eliminated guy mass rows. Compare with direct line momentum plus consistent structural mass times velocity. The system check uses no internal port impulse. The existing longitudinal guide supplies external impulse at zero work.

Strong pumping adds 450.10 J versus 146.51 J moderate. Standing loses 1048 J to the assumed air law, 168 J to rubber, 56 J to web relaxation, 38.7 J to release and 10.8 J to tape slip. A receives 232.6 J and returns 215.2 J, for 17.4 J net. B takes 17.2 J net. The upper-turn passive record ends with −5.29/−5.18 J net even though A received 251 J gross. The structures can return preload energy. The forced remount adds 1912 J of hand work and loses 1137 J at the grip. That large, unmeasured input limits physiological interpretation.

### Acceptance and refinement

The 41 rows represent 18 matched AB/C histories and 23 targeted checks. Six additional shared segments supply the branches. Evaluate the coupled ledger after every accepted structural step. Work quadrature and peak line and leash loads use the line clock. The 2.5 J energy and 0.001 N s per-axis momentum screens apply throughout. Checks on each tree microstep in earlier reports are distinct from these structural-boundary balances. No window needed recovery in the reported runs. All 41 passed. Maximum absolute global error was 0.0663 J or less, line error 0.0897 J, tower error 0.0217 J, projection discrepancy 0.00944 J, tape work defect 0.00222 J and momentum error 0.0000496 N s. C port work cancellation stayed within 3.56 × 10⁻¹⁴ J. Fixed supports do zero work, so no reciprocal cancellation test applies to AB.

Unoccupied and occupied C hold errors were below 10⁻¹⁰ J and sampled ring and walker speeds below 1.3 × 10⁻¹⁰ m/s. The [regression checks](../fem/test_freestyle.py) cover inventory, empty and occupied stationarity, trial isolation, a two-step coupling window, serialized restart with air, tape and walker states, reciprocal power and all-polyester compliance. The earlier [reduced oscillator and transport checks](../fem/test_coupled.py) and [guy transition tests](../fem/test_transition.py) remain in the suite.

Compare the first 2.5 s of standing release. Default H = 250 µs, h = 5 µs, 32 intervals per line section, one structural step per iteration window. The compiled Verlet kernel uses the newer walker and relaxation laws. A separate h refinement tests the larger step than the 1 µs reference in 3.3a.1.

| Independent change | Pair peak MPa | Peak anchor N | Closure mm |
|---|---:|---:|---:|
| Base | 23.165 | 3015 | 16.84 |
| H = 125 µs | 23.112 | 3016 | 16.51 |
| h = 2.5 µs | 23.133 | 3017 | 16.57 |
| 48 line intervals | 23.386 | 3004 | 16.88 |
| Double beam and guy mesh | 22.914 | 3006 | 16.22 |
| Two-step window | 23.144 | 3009 | 16.67 |
| Fourfold tighter Newton and coupling bounds | 23.153 | 3020 | 16.69 |

At the 10.5 s checkpoint, independently halve H or h through 13 s. The corresponding peak stresses are 25.964 and 25.955 MPa against 26.084. Pull is 3431 and 3439 N against 3432. This tests the arrest with identical incoming history. It does not bound phase drift over a refined pump train. In standing, halving H changes the highest full-rate amplitude from 6.88 to 6.55 MPa and changing h gives 6.76 MPa. Refining line spacing moves the dominant member and reduces leash peak from 1566 to 1465 N. The broad peaks are more stable than local amplitudes, accelerations or switching times. Reject precise local rankings, a unique resonant gain and any extrapolation to a continuous session.

### Sensitivities and foundation work

All sensitivity rows use the same release command. At each change of installation solve the complete setting again. Cbase uses the first 2.5 s. The [prestressed tangent decomposition](../fem/results34/stiffness.csv) imposes a unit longitudinal exit displacement along the equilibrium compliance direction and differences restoring forces with and without the guy rows. The A guy contribution is 55.3 of 59.3 kN/m. With the middle removed, total stiffness falls to 48.8 kN/m. This local measure does not apply through slackening.

| Change | Peak VM MPa | Closure mm | Interpretation |
|---|---:|---:|---|
| 1000 N both levels | 27.03 | 16.43 | More preload stress, little travel reduction |
| Upper EA 200 / 800 kN | 31.33 / 19.62 | 28.40 / 10.45 | Strong effect on deformation and load sharing |
| ID 65 polyester on both levels | 23.95 | 16.85 | Nonlinear law and mass change together |
| Upper only | 12.40 | 19.16 | Lower peak tube stress with reduced bearing |
| Half underside normal and shear stiffness | 23.05 | 16.78 | Small influence here |
| Friction 0.20 | 23.26 | 16.86 | Small plastic slips appear |
| Double structural damping | 22.85 | 15.67 | Less head travel |
| Half rubber relaxation stiffness | 23.44 | 16.14 | Descent increases to 4.04 m |
| 75% air | 23.24 | 17.73 | Leash rises to 1648 N |
| No air | 36.77 | 45.05 | Extreme control with slack and partial uplift |

**Carbon versus polyester remains conditional.** The installed upper model specifies a generic EA and density. The stiffness bracket is a proxy for a stiff or carbon configuration. No verified axial carbon law and installed mass were available. The ID 65 comparison uses the supplied polyester curve, whose sub-kN behaviour relies on interpolation to the origin. Treating the nominal EA as a measured carbon property would overstate the evidence.

Re-evaluate each committed endpoint with wall terms disabled, then repeat with shear disabled. Difference the two to isolate shear storage and generalized force. Accumulate ΔU_shear + D_Coulomb − mean R_shear · Δq. The [earlier inconsistency](FEM3.3a.1.md) remains possible on slip, unloading and opening. It is below 3 × 10⁻¹¹ J per tower in nominal C. Upper-only gives at most 0.00057 J at 250 µs and 0.00067 J at 125 µs. Minimum bearing is 62.8% and 62.0% respectively and maximum cumulative patch slip 1.58 and 1.73 mm. No case lost all bearing.

Without drag, A2 is slack somewhere for 21.75 ms at 250 µs and 3.13 ms at 125 µs. The maximum shear work discrepancy falls from 0.02154 to 0.01090 J, against approximately 2 J combined sliding loss. The peak drops from 36.77 to 35.43 MPa. B slip changes from 2.53 to 5.56 mm. In the coarse control, the A 5–80 Hz RMS is 10.19 mm in the 50 ms before the sampled return at 1.034 s and 10.63 mm after. The return sequence changes on refinement. This does not isolate a causal impulse from the guys. Retain the physical return map for the nominal predictions, where it stays in stick. Do not rely on the no-air contact sequence or infer that shear work is generally resolved. The reason for leaving the law unchanged is the measured scale of its defect here and the absence of nominal coupled slip.

## Phase 3.5

1. **Resolve cyclic stress first.** Repeat the upper and ascent branches on finer independent line meshes through the entire pump train. Record native fixed fibres, engagement and accelerations. Verify the friction return through unloading and opening in forced rocking tests before studying repeated slip.
2. **Measure the influential inputs.** Obtain guy cuts, tensions and cyclic carbon and polyester force–extension loops including the low-load regime. Measure joint flexibility, foundation rocking, slide and damping. Repeat matched releases with synchronized three-axis exit loads, head motion, ring, COM and contact video.
3. **Target aerodynamic experiments.** The large calculated air loss and strong zero-air response justify measuring web orientation, shielding, wind and fast local velocities. The smaller 25% change gives little evidence for choosing a more complex law from the existing scalar records alone. Separate rubber conditioning, web relaxation and body work in passive tests first.
4. **Then expand the matrix.** Vary release phase and strength alongside guy stiffness and preload. Revisit long sequences only after resolving local wave, contact and actuator uncertainties. Retain matched fixed and one-way controls.

## Reproduction

Use the [root setup](../README.md#software-and-reproduction), tracked installation and section exports, Eigen headers, C++17 and Linux fork workers. Set `EIGEN_INCLUDE_DIR` if needed. Run from the repository root in the committed layout. The first command below the environment setup regenerates the local 2.1 baseline. Some older tests need their own earlier-phase outputs.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 -m fem.study21 --case D
python3 -B -m unittest -v fem.test_freestyle fem.test_coupled fem.test_transition fem.test_remount
python3 -m fem.freestyle.run all -j 4
python3 -m fem.freestyle.results
python3 -m fem.freestyle.modal
python3 -m fem.freestyle.filter
python3 -m fem.freestyle.native
python3 -m fem.freestyle.diagnostics
python3 -m fem.freestyle.figures
python3 -m fem.freestyle.movie
python3 -B -m unittest discover -v
```

For a short run replace `all` with `Cstand ABstand`. Full postprocessing needs all histories. The driver creates train → coast → turn checkpoints in each method before dependent branches. Keep trusted local pickle files with the same code and platform. New runs replace their own files. [Reduction](../fem/freestyle/results.py) uses native section VM, guy extrema, slack times, contact fraction and maximum patch slip. General histories are 2 ms samples, full spatial states 10 ms, impulses at every structural step. Signed stress is in MPa, forces N, moments N m, geometry m, clocks s, rotations rad, energy J unless columns state otherwise. Negative event times denote no event. The period column averages separated COM maxima over the record and mixes postures across falls. Use the pumping-only rows for period comparison.

[Films](../fem/freestyle/movie.py) show orthographic projections of computed 3D coordinates. The grid is a visual datum. Widths, COM and leash strokes are schematic. Real-time films cover five seconds at 20 frames/s. The slow comparison covers 0.90 s at one-fifth speed. Detail views magnify displacement from installed geometry 90 times with grey reference and a common 0–30 MPa scale. The full installation uses physical proportions. Quantitative peaks come from the tables.

A warmed 0.30 s coupled pilot took 5.1 s for stepping before full monitoring. In the concurrent campaign the five-second C standing run took 148 s including monitoring, about 60 s in line trials and 61 s in structural iterations. Across all 47 segments the summed stepping time was 6120 s with variable contention. Shared histories count once in that total and once per descendant in the case runtime column. Peak reported simulation worker RSS was 245 MiB. Local runs occupied about 367 MiB and tracked tables and graphics about 10 MiB. The [ignore rules](../.gitignore) keep raw histories and checkpoints local. The full regression suite passed 120 tests in the original working layout.
