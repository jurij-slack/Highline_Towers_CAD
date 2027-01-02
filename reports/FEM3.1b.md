# FEM 3.1b — Freestyle bounce leashfalls and force concentrations

**The fast standing rebound is consistent with the impedance of this light line. The extreme late stresses remain unresolved.** A repeat of [FEM 3.1](FEM3.1.md) gives 31.815 m/s vertically at engagement. The largest centre-backup pulse reaches 27.42 kN, yet the affected interval spends only 79 µs continuously above 8 kN. At the maximum it holds 29 J over 156 mm. The leash then carries 0.88 kN. All five reference webbing maxima follow local loss of tension. A moving, deformable system can sustain very different forces along one load path.

**At the highest bounce setting the two inline peaks are 5.45 and 5.74 kN.** That run reaches 3.14 m ballistic rise and 2.70 m actual rise. Refining mesh and step changes takeoff and reduces actual rise to 2.27 m. The reported field observation of roughly 6–7 kN on a LineScale 3 is context only. Geometry, initial motion, analogue response and recordings are missing. No parameter was fitted to that observation. These calculations cannot determine a design load, equipment strength or clearance.

[All 31 configurations](../fem/results31b/summary.csv) · [Sampling distributions](../fem/results31b/linescale.csv) · [Pulse measurements](../fem/results31b/pulses.csv) · [Wave estimates](../fem/results31b/waves.csv) · [History differences](../fem/results31b/verification.csv)

Local generated files include [the figure book](../fem/results31b/figures/study.pdf), [5 m/s entry](#reproduction-and-data) (`runs/b150/bounce.mp4`), [its takeoff and catch at 1/16 speed](#reproduction-and-data) (`runs/b150/takeoff-catch.mp4`), [7.18 m/s entry](#reproduction-and-data) (`runs/b300/bounce.mp4`) and [its slow view](#reproduction-and-data) (`runs/b300/takeoff-catch.mp4`). Regeneration instructions are below. Only compact CSV tables accompany the source in Git.

## Reference and scope

The [model](../fem/bounce/model.py) uses the D LC2 rigid heads, 50.653477 m span, fixed 20.794858 m outer cuts per side, 2.5% extra outer backups, 5 m sleeved centre, B_4_60_m2 assemblies and both limiter proxies from [FEM 3.1](FEM3.1.md). The ring stays at the material midpoint. Section intervals have equal rest fractions and half their mass on each end node. The line and ring have a combined mass of 9.579 kg. The heads have zero displacement and work. No rupture, permanent set, air drag, lateral motion or ring travel is modelled.

The 72 kg walker is 1.70 m tall. A vertical guide through the initial midpoint carries horizontal reaction without work. The harness stays 50 mm below the COM. The same 1.20 m massless leash with EA 50 kN stores ½(EA/L)[distance − L]₊² at **all** stages. Here [x]₊ denotes max(0,x). The distance is Euclidean, so either orientation can load the leash. The projected line can pass through the body. After takeoff the feet miss the line. There is no second landing, snag, finite ring clearance or rotation of the walker. An upward engagement can pull the walker down before the apex. A subsequent catch from above arrests the descent.

The [new kernel](../fem/bounce/step.cpp) reuses the archived vector, leash and material definitions. Velocity Verlet advances the intact line and walker. The [original transient checks and independent comparison](FEM3.1.md#relationship-to-line-solver) still apply to the shared, conservative early motion. No sibling files are changed or needed at runtime. The original implementation, digests and archives remain intact. Conservative runs use the same tensile primitives including the terminal tangent continuation. Dyneemite's final chart point is 8 kN at 0.8048% strain, followed by 2.146 MN per unit strain. Rubber data end at 5.2 kN. The highest bounce exceeds both charts. Limiters stay slack throughout these runs.

## Why the ring reaches 31.8 m/s

Use a rest coordinate S, mass per rest length μ, stretch λ and axial force T. Linearising ∂S(T q′/λ) about a straight taut segment gives transverse stiffness T/λ and axial stiffness C = dT/dλ. Each small-amplitude wave has rest-coordinate speed c = √(stiffness/μ) and force/particle-velocity impedance Z = μc. Multiply c by λ for speed along current length relative to material. For locked parallel paths sum masses, tensions and tangents with the appropriate rest-length conversion. [Computed estimates](../fem/bounce/waves.py) use standing forces and tangents at each section's A-side interval and mean stretch. No wave speed is assigned to slack material.

| Section | μ (kg/m) | c transverse / axial (m/s) | Z transverse / axial (N s/m) | one-way transverse / axial (ms) |
|---|---:|---:|---:|---:|
| Centre, both paths | 0.174 | 120 / 2204 | 20.94 / 383 | 41.5 / 2.27 |
| Outer A main | 0.022 | 338 / 6088 | 7.43 / 134 | 61.5 / 3.42 |
| Outer A backup | 0.022 | 17.9 / 5818 | 0.39 / 128 | 1193 / 3.66 |
| Rubber A including limiter mass | 1.979 | 29.5 / 31.6 | 58.37 / 62.6 | 50.9 / 47.4 |

* Removing 706.32 N at a symmetric kink launches two waves. Neglect slope corrections and initial point inertia for a plateau estimate, v ≈ 706.32/(2 × 20.94) = 16.9 m/s. At the instant of release the 85.19 g discrete node starts from zero with acceleration 8291 m/s². Its local inertial time m/(2Z) is about 2 ms. The simulated speeds at 5, 20 and 40 ms are 15.61, 16.01 and 16.98 m/s.
* A wave entering a lighter transverse load has a positive velocity reflection coefficient (Z₁ − Z₂)/(Z₁ + Z₂). Centre to main gives +0.48 ignoring the weak backup and junction inertia. The first return to the ring takes about 41.5 ms. Superposing equal returns from both sides gives the scale 16.9(1 + 2 × 0.48) ≈ 33 m/s. The computed speed is 29.20 m/s at 80 ms. The next traversals overlap near engagement. This linear step estimate neglects evolving tension, angle and the finite acceleration time. It explains the order and timing of the increase.
* At the outer-to-rubber junction the corresponding transverse coefficient is about −0.77. Axially the centre-to-main estimate is +0.48 and main-to-rubber +0.36. The separate backup adds a variable parallel impedance when taut. The 431 g hardware adds frequency-dependent inertia, with impedance magnitude ωm, already 271 N s/m at 100 Hz. Fixed ends reflect velocity with sign reversal. Neither a static force partition nor a single reflection factor describes this network.
* The [release maps](../fem/results31b/figures/release.png) show the centre edge crossing 1 m/s vertically at 19.3 ms and the far B main interval at 83.6 ms, consistent with half-centre plus outer travel. At 97 ms the rubber has released 888 J, the line has 897 J kinetic and the walker has gained only 33 J kinetic. The coupled line supplies the rebound. Assigning 31.8 m/s to the whole 9.58 kg line would require about 4.85 kJ.

## Anatomy of the spikes

[Replay](../fem/bounce/waves.py) restarts from exact 20 ms checkpoints. Each six-millisecond window retains every step for both mains, both outer backups and both centre paths. Reproduced maxima are checked against the six-second scan. The maps show force, signed strain, velocity and elastic energy per rest metre, the constitutive primitive ∫T dε. Strain colours saturate at ±2% or less to resolve the tensile front. Negative strain represents excess inventory in a tension-only interval. The opening maps use vertical velocity and the local maps project mean endpoint velocity onto the current tangent.

The following measures use a connected excursion above 8 kN at the peak interval and the contiguous above-threshold patch at peak time. Integrate the local tension and its excess over 8 kN separately with one weight per step. The energy is the absolute stored energy of the patch. Neither that energy nor the time integral at a moving material station is a transmitted tower load. Locations are rest metres from each section's A-side end, even on side B. Each patch in this table spans **one interval**.

| Path and map | t (s) | S (m) | Peak (kN) | strain (%) | width (m) | duration (µs) | total / excess (N s) | patch (J) | last slack before peak (µs) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [Outer A main](../fem/results31b/figures/outer_A_main.png) | 5.890030 | 1.625 | 16.55 | 1.203 | .650 | 102 | 1.384 / .568 | 48.6 | 104 |
| [Outer B main](../fem/results31b/figures/outer_B_main.png) | 5.385969 | 2.924 | 17.01 | 1.225 | .650 | 114 | 1.574 / .662 | 50.9 | 122 |
| [Centre backup](../fem/results31b/figures/centre_backup.png) | 5.045808 | 2.891 | 27.42 | 1.710 | .156 | 79 | 1.606 / .974 | 29.1 | 65 |
| [Outer A backup](../fem/results31b/figures/loop_A_backup.png) | 4.201086 | 8.992 | 12.83 | 1.030 | .666 | 85 | .952 / .272 | 32.8 | 106 |
| [Outer B backup](../fem/results31b/figures/loop_B_backup.png) | 5.926003 | 2.331 | 12.21 | 1.001 | .666 | 85 | .914 / .234 | 30.4 | 115 |

At the B main maximum, zero-based interval 4 straightens at about 129 s⁻¹ on crossing 8 kN. Neighbouring maxima appear on either side at +107 and +110 µs. The next two towards the centre peak at +196 and +283 µs relative to interval 4. These delays give a local speed scale near 6 km/s. In the centre, intervals 19, 18 and 17 peak at −73, 0 and +68 µs within ±0.5 ms of the maximum, suggesting travel towards A near 2.2 km/s. At 18 the loading rate at threshold is 366 s⁻¹. The backup stores 29 of its 55 J in that interval. Both locked paths see identical strain, so the softer Half-Marathon carries just 5.22 kN there. The outer A backup briefly holds 32.8 of 34.1 J in a single interval. Multiple intersecting fronts prevent unique identification of a remote source from adjacent maxima.

The physical mechanism available in this model is a rapidly closing slack gap, tensile wave emission and interference. A local velocity difference of tens of m/s acting through a few hundred N s/m can generate kilonewton changes. Three features amplify or distort it.

1. For a uniform linear lumped chain of pitch h, ω = (2c/h) sin(kh/2) before temporal discretisation. Differentiating gives group speed c cos(kh/2), down to zero at the grid cutoff. Verlet adds sin(ΩΔt/2) = ωΔt/2. For the standing centre axial estimate at n = 32, h/c ≈ 71 µs. Resolving a 79 µs spike with 79 time steps still leaves a spatially unresolved front. Halving pitch changes interval inertia, dispersion and the distance over which strain energy can concentrate. On a linear tail a fixed local energy permits excess tension scaling roughly as h⁻¹ᐟ². The maximum alone cannot establish that scaling.
2. There is no bending length, contact footprint, rate limit or dissipation in the conservative run. At n = 16, 2 µs, redistributing half the ring mass equally to adjacent nodes and re-equilibrating changes engagement speed from 30.61 to 27.68 m/s and centre maximum from 25.46 to 27.10 kN. An independent [tie probe](../fem/bounce/probes.py) leaves only the centre ends and ring common, assigns sleeve mass in proportion to bare path mass and re-solves static equilibrium. This gives 37.10 m/s and 28.70 kN. Rigid ties affect waves but removing interior ties does not eliminate the spikes. Neither probe substitutes for a measured contact or sleeve model.
3. Reducing the post-chart slope of both outer materials and centre backup to one quarter gives 14.71 kN in the centre and 11.16 kN on the mains versus 25.46 and 15.76 kN. Initial engagement is unchanged. Absolute extrapolated peaks depend strongly on an unmeasured slope. The loss experiments below show how strongly late waves depend on unrestricted energy return.

Leash engagement means an upward crossing of zero extension, linearly interpolated in time with no debounce. The standing run gives 104 engagements and 103 releases. Median completed taut and intervening slack times are 14.6 and 2.06 ms, with a shortest gap of 74 µs. Some pulses unload the spring only briefly as the ring oscillates around the harness-distance threshold. The count is sensitive to phase, spatial resolution and damping. It cannot be interpreted as 104 distinct falls.

## Foot unloading and bounce drive

### Release from standing

For prescribed duration D apply F = mg(1 − (t/D)³) vertically up on the walker and down on the ring for 0 ≤ t < D. Subsequently F = 0. For D = 0 use the original instantaneous release. A massless force-controlled leg retracts while loaded, with work rate F(vCOM − vring). This choice favours late unloading to keep a positive vertical leg length even at 100 ms. It represents active absorption. The history is prescribed in force only. Walker and ring displacements remain free. The walker’s velocity at separation is −gD/4. [Tower and leash histories](../fem/results31b/figures/unload.png) compare identical meshes at n = 16 and 2 µs. Times start at onset. A and B here and below are absolute inline peaks unless marked otherwise.

| D (ms) | Minimum loaded gap (m) | Work (J) | First catch (ms) | Ring (m/s) | Outer main / centre backup (kN) | A / B (kN) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | .950 initial | 0 | 96.86 | 30.61 | 15.76 / 25.46 | 4.84 / 4.63 |
| 10 | .929 | −5.9 | 104.31 | 31.52 | 15.86 / 27.85 | 4.43 / 4.26 |
| 25 | .873 | −22.2 | 115.27 | 32.06 | 17.08 / 27.48 | 4.04 / 4.13 |
| 50 | .770 | −52.0 | 133.70 | 31.49 | 15.44 / 25.91 | 4.25 / 4.43 |
| 100 | .551 | −117.0 | 171.08 | 31.38 | 15.03 / 23.50 | 3.97 / 3.84 |

The first catch shifts by roughly three quarters of D. The walker then moves downward at 0.94–0.95 m/s in all five cases. The line still releases stored energy and the large ring speed persists. Late peaks do not decrease monotonically. The longest release requires 40 cm of shortening, a demanding unverified motion.

### A last bounce before the miss

The input is one descending approach to a stationary, unloaded pretensioned line. Prior cycles are represented by incoming kinetic energy ½mu². There is no prescribed upward velocity, displacement jump or reset of the line. This isolates a single compression and propulsion cycle. Previous cycles in the field could leave different line velocities and material history.

Let y = zCOM − zring. A vertical, massless spring leg in series with an active change of reach has force F = k[L(t) − y]₊ and energy F²/(2k). The foot tracks the material midpoint in elevation, with horizontal offset ignored for leg mechanics. Force vanishes outside reach. Recontact is allowed on approach. The first open contact on ascent permanently disables the foot. Separation is detected at the first qualifying integration state, within one step for a resolved crossing. The walker starts at y = L₀ = 0.95 m. Drive L = L₀ + a(3u² − 2u³), with u clipped to [0,1] from (t − 1.00 s)/0.45 s. Stroke a is 0.08 m unless specified. The actuator's mechanical power is F dL/dt. Loading stores energy in the spring and in the highline. This power accounts for the change in reach in addition to the work of the force pair. It is not metabolic energy. Turning off the stroke at 5 m/s entry gives zero drive work, 5.20 m/s at takeoff and 1.30 m actual rise versus 5.49 m/s and 1.43 m driven.

These are targeted numerical examples, with selected incoming speeds and nominal k = 9 kN/m. The 2 m case uses **5 kN/m**. At the original stiffness, changing entry from 5.58 to 5.59 m/s switched the first separation from 2.455 to 2.328 s and the ballistic rise from 1.743 to 2.450 m. The softer leg gives 2.042 m with 0.521 m minimum gap. This extra change confounds a direct height-only comparison. The highest case has brief unloading and reseating on approach. The inputs, including the two neighbouring trials and passive control, are in [cases.json](../fem/bounce/cases.json). No physiological feasibility is inferred.

### Achieved trajectories and loads

The standing reference here uses n = 32 and 1 µs. The bounce sweep uses n = 16 and 2 µs. Each record spans six seconds from onset or entry, including compression and the first arrest. Maxima cover the entire record. Ballistic height v²/(2g) uses the upward takeoff speed. Actual height uses the first subsequent COM apex. Velocities are signed upwards. The five largest targets first load the leash while ascending.

| Target (m) | Entry down (m/s) | Off (s) | COM / ring v at off (m/s) | Ballistic / actual (m) | First catch (s) | COM v at catch (m/s) | Leash (kN) | A / B (kN) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Standing | 0 | 0 | 0 / 0 | 0 / 0 | .097 | −.95 | 2.37 | 4.39 / 4.31 |
| .25 | 1.85 | 3.020 | 2.31 / 2.04 | .271 / .271 | 3.326 | −.69 | 2.71 | 4.26 / 4.21 |
| .50 | 2.50 | 2.879 | 3.15 / 2.91 | .506 / .504 | 3.152 | +.48 | 2.88 | 4.43 / 4.33 |
| 1.00 | 4.00 | 2.653 | 4.48 / 2.96 | 1.021 / .980 | 2.806 | +2.98 | 3.10 | 4.53 / 4.45 |
| 1.50 | 5.00 | 2.506 | 5.49 / 4.92 | 1.539 / 1.426 | 2.688 | +3.71 | 3.31 | 4.85 / 4.75 |
| 2.00 | 5.60 | 2.440 | 6.33 / 5.19 | 2.042 / 1.868 | 2.636 | +4.40 | 3.34 | 4.83 / 5.03 |
| 3.00 | 7.18 | 2.211 | 7.85 / 5.96 | 3.137 / 2.698 | 2.437 | +5.63 | 4.08 | 5.45 / 5.74 |

[Trajectory and anchor envelopes](../fem/results31b/figures/heights.png) · [Force versus rise](../fem/results31b/figures/sensitivity.png) · [Work on the walker and velocity at catch](../fem/results31b/figures/transfer.png)

### Takeoff energy

All energies below are joules. Rubber is part of total line elastic energy. Walker and line gravitational potentials use A elevation as zero. The leg and leash are unloaded at takeoff. Work is net input since entry. It has already changed the state and must not be added again.

| Target | Drive | Line elastic | Of which rubber | Walker K | Line K | Walker G | Line G |
|---|---:|---:|---:|---:|---:|---:|---:|
| Standing | 0 | 2434 | 2189 | 0 | 0 | −1978 | −96 |
| .25 | 117 | 1203 | 1043 | 191 | 5 | 572 | −20 |
| .50 | 126 | 1207 | 1044 | 357 | 13 | 507 | −22 |
| 1.00 | 146 | 1210 | 1051 | 721 | 13 | 513 | −23 |
| 1.50 | 159 | 1214 | 1057 | 1087 | 21 | 468 | −19 |
| 2.00 | 165 | 1224 | 1083 | 1443 | 22 | 339 | −23 |
| 3.00 | 184 | 1245 | 1075 | 2216 | 85 | 231 | −26 |

At 5 m/s entry the walker starts with 900 J kinetic. At the compression bottom near 1.278 s the leg stores 256 J and the line 7387 J. Gravity has supplied much of that energy. By takeoff the foot has done +123 J net work on the walker after about −6190 J by the compression bottom. At first engagement 497 J remain as walker kinetic energy. During the subsequent fall the walker descends below the ring. At 4.861 s the first arrest finds 9643 J in the line, 77 J in the leash and 56 J line kinetic. COM elevation relative to A is −9.63 m. See [energy histories and balance](../fem/results31b/figures/energy.png). Walker mechanical energy change minus integrated foot work gives work by the leash, including both orientations.

## Provisional dissipation

Each selected interval gets a parallel tension-only relaxing branch. Let z follow ż = ([ε]₊ − z)/τ with z initially [ε₀]₊. For x = [ε − z]₊, add Kx tension, ½Kx² energy per rest metre and Kx²/τ dissipation per rest metre per second. Differentiating the energy gives added force times strain rate minus this loss. The branch stores nothing when slack or when strain has fallen below the internal reference. This simple asymmetric rule adds rate stiffness on loading and relaxation. It cannot reproduce arbitrary unloading loops. The initial static force is unchanged. The two illustrative pairs (K, τ) are (700 N, 80 ms) for rubber and (120 kN, 1 ms) for all webbing including limiter proxies. These are exploratory scales with no measured calibration. They affect loading stiffness as well as loss.

| Start | Branches | Rubber / web loss (J) | Engagements | Centre backup (kN) | Leash (kN) | A / B (kN) |
|---|---|---:|---:|---:|---:|---:|
| Standing | none | 0 / 0 | 149 | 25.46 | 2.80 | 4.84 / 4.63 |
| Standing | rubber | 592 / 0 | 115 | 21.19 | 2.40 | 3.80 / 3.88 |
| Standing | web | 0 / 924 | 29 | 4.39 | 2.78 | 4.15 / 3.60 |
| Standing | both | 317 / 652 | 33 | 4.55 | 2.74 | 3.72 / 3.71 |
| 5 m/s | none | 0 / 0 | 32 | 7.56 | 3.31 | 4.85 / 4.75 |
| 5 m/s | rubber | 227 / 0 | 26 | 7.03 | 3.10 | 4.65 / 4.62 |
| 5 m/s | web | 0 / 55 | 28 | 3.60 | 3.23 | 4.67 / 4.54 |
| 5 m/s | both | 221 / 38 | 11 | 3.25 | 3.00 | 4.49 / 4.42 |

All rows use n = 16 and 2 µs. The branches interact through the trajectory, so losses do not add across separate experiments. The standing case injects strong high-frequency motion into an initially loaded system. Webbing relaxation suppresses local concentrations especially strongly in that case. The much smaller effect on peak leash force warns against inferring anchor or body loads from local stresses alone.

## Virtual LineScale

[Measurement implementation](../fem/bounce/measure.py) sums collinear rubber and limiter tensions at the first interval on A and the last on B. The ideal massless cell is in series with the entire assembly. It includes pretension and excludes the terminal lump's weight. Tower reaction includes that weight and is a vector. No cell compliance, clipping, resolution, drift or noise is imposed.

Use 40 Hz for the planned LineScale 2 comparison and 1280 Hz for LineScale 3. These are requested sampling scenarios. Instrument transfer functions are unknown. For each rate sweep 64 equally spaced offsets in [0, one period). Compare interpolated point samples, exact means of the piecewise-linear signal over the preceding period and point samples after a one-pole 100 Hz low-pass. The latter uses a held-input exponential update with pole exp(−2π f Δt) and initial output equal to preload. It illustrates bandwidth sensitivity and is insufficient anti-alias protection at 40 Hz. Each timestamp is the end of a complete period, starting one period plus offset after entry. Omit partial end bins. Maxima are over these finite records. The sweep describes phase dependence without a statistical noise model.

| Case and side | Rate | Point min / median / max (kN) | Mean min / median / max | Low-pass min / median / max |
|---|---:|---:|---:|---:|
| Standing A | 40 | 3.482 / 3.813 / 4.379 | 3.277 / 3.320 / 3.401 | 3.445 / 3.652 / 3.911 |
| Standing A | 1280 | 4.334 / 4.367 / 4.391 | 4.309 / 4.337 / 4.360 | 3.899 / 3.905 / 3.914 |
| 3 m target B | 40 | 4.854 / 5.127 / 5.742 | 4.843 / 4.917 / 4.974 | 4.841 / 5.045 / 5.516 |
| 3 m target B | 1280 | 5.719 / 5.738 / 5.745 | 5.711 / 5.730 / 5.736 | 5.501 / 5.513 / 5.517 |

[Phase plot and spectra](../fem/results31b/figures/instruments.png) · [Distributions with 5th and 95th percentiles](../fem/results31b/linescale.csv) · [40 Hz example](#reproduction-and-data) (`runs/b300/40Hz.csv`) · [1280 Hz example](#reproduction-and-data) (`runs/b300/1280Hz.csv`). The 40 Hz point sampler can miss almost 0.9 kN even on the same simulated high-bounce history. Comparing the maximum of a 40 Hz trace to the numerical maximum without modelling bandwidth and phase would be ambiguous.

## Verification and limits of refinement

The [study driver](../fem/bounce/study.py) integrates power trapezoidally at every step. A trapezoidal update relaxes the material reference using both end strains, carrying internal states across blocks. The residual is

    K + G + Uline + Ubranches + Uleg + Uleash − Einitial − Wmuscle + Drubber + Dweb

K and G include line, ring and walker. The foot forces exchange energy internally. The separate foot-on-COM work column is diagnostic. The momentum ledger subtracts initial downward momentum and the integrated external forces from current momentum. External forces include gravity on all nodes, the guide and the negatives of both tower pulls. Among all cases maximum absolute residuals are 0.558 J or less and below 4.8 × 10⁻⁸ N s in every component. Branch powers and cumulative losses remain non-negative. The [automated tests](../fem/test_bounce.py) cover conservative agreement, pulse energy reconstruction, finite release speed, active contact, upward catch, both losses across restarts, static probes, changed span, gauges, limiter contribution, instrument ramp and constant input. All 46 tests across five modules passed. The [archive audit](../fem/bounce/verification.py) separately checks both cell histories, integrals, sampling grids and loss monotonicity.

The table reports six-second **absolute** cell impulses including preload, peak sliding 1 m rest-length mean centre-backup force, and the peak pointwise centre-backup force. Integrate a piecewise constant force over exactly the gauge length with fractional intervals at either end. Its extremum has at least one edge at a knot. Maximise over stations and all time steps. The outer main gauge is under-resolved at n = 16 where a single interval exceeds 1 m. All entries use the same cuts.

| Start | n / µs | First catch (s) | Ring v (m/s) | Peak leash (kN) | A / B (kN) | A / B (kN s) | Centre point / 1 m (kN) | max error (J) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Standing | 16 / 1 | .09686 | 30.67 | 2.83 | 4.29 / 4.39 | 15.843 / 15.821 | 25.82 / 13.15 | .044 |
| Standing | 32 / 1 | .09696 | 31.82 | 2.37 | 4.39 / 4.31 | 15.782 / 15.806 | 27.42 / 11.04 | .232 |
| Standing | 32 / .5 | .09696 | 31.70 | 2.84 | 4.22 / 4.55 | 15.779 / 15.800 | 29.52 / 9.92 | .027 |
| Standing | 64 / 1 | .09699 | 31.89 | 2.41 | 4.44 / 4.28 | 15.786 / 15.792 | 32.84 / 7.53 | .557 |
| 5 m/s | 16 / 2 | 2.6881 | −.85 | 3.31 | 4.85 / 4.75 | 16.295 / 16.255 | 7.56 / 5.40 | .0015 |
| 5 m/s | 16 / 1 | 2.6916 | −.36 | 3.24 | 4.70 / 4.68 | 16.297 / 16.256 | 8.24 / 5.72 | .0007 |
| 5 m/s | 32 / 2 | 2.6882 | −1.04 | 3.21 | 4.74 / 4.77 | 16.291 / 16.254 | 6.91 / 4.53 | .0064 |
| 5 m/s | 32 / 1 | 2.6855 | −1.54 | 3.18 | 4.80 / 4.77 | 16.294 / 16.255 | 7.74 / 4.44 | .0013 |
| 7.18 m/s | 16 / 2 | 2.4366 | −5.46 | 4.08 | 5.45 / 5.74 | 16.724 / 16.695 | 12.86 / 8.69 | .019 |
| 7.18 m/s | 32 / 1 | 2.3393 | +.85 | 3.72 | 5.42 / 5.50 | 16.713 / 16.661 | 15.35 / 6.22 | .0078 |

**Pulse refinement.** At 1 µs, n = 16, 32, 64 gives centre-backup widths 313, 156, 78 mm, durations 146, 79, 42 µs, impulses 2.85, 1.61, 0.99 N s and stored energies 52.0, 29.1, 20.5 J. The rising maximum accompanies decreasing energy and impulse. The largest outer main forces are 16.01, 17.01 and 16.99 kN, with 1 m averages peaking at 16.01, 12.41 and 9.40 kN. The centre maxima occur at 2.543, 5.046 and 5.102 s in different locations. These are distinct extreme events. The finer mesh also changes standing engagement count from 143 through 104 to 64. Finer time steps improve energy balance without settling the late peaks. Even spatial means remain sensitive.

**Trajectory and frequency.** [Common-clock comparisons](../fem/results31b/verification.csv) use 1 ms state samples and non-overlapping 20 ms axial means from the full step series. From standing 32 / 1 to 64 / 1, RMS differences are 7.8 mm for COM elevation, 6.10 m/s for ring velocity and 167 N for A's 20 ms means. At 5 m/s entry, comparing 16 / 2 with 32 / 1 yields 8.5 mm, 1.73 m/s and 49 N respectively. At 7.18 m/s these rise to 54 mm, 3.23 m/s and 111 N. In the latter pair takeoff shifts by 66 ms and v falls from 7.85 to 7.33 m/s. Agreement on integrated traction can hide timing errors, especially because pretension dominates the integral.

For each anchor, average consecutive 0.1 ms bins, subtract the mean, apply a Hann window and report twice the absolute real FFT divided by window sum. Resolve only 1/6 Hz over the record. The largest nonzero A bin stays at 0.33 Hz for standing and 0.17 Hz for the two upper bounce comparisons. The latter is the first bin of a transient, with little evidence for a distinct mode. The largest A component above 10 Hz through 2 kHz shifts from 12.17 to 10.67 to 13.00 Hz in the standing spatial series. It remains at 14.17 Hz in the 5 m/s series and 14.33 Hz for the highest pair. A bin average attenuates fast motion without guaranteeing anti-alias rejection. These diagnostics cannot identify narrow resonances or validate high-frequency phase.

## Reproduction and data

Run from the repository root with the [existing requirements](../fem/requirements.txt), g++ with C++17, Pillow, FFmpeg and libx264. The same ignored [D equilibrium](../fem/results21/D.json.gz) as FEM 3.1 is required. If absent, regenerate it per [FEM 2.1](FEM2.1.md). The historical archive tests also require the original FEM 3.1 histories. Allow about 5 GB of local storage for this phase. The following commands overwrite the selected new study outputs.

```bash
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem31bmpl
python3 -B -m fem.bounce.study --jobs 3
python3 -B -m fem.bounce.measure --full-csv standing b300
python3 -B -m fem.bounce.waves
python3 -B -m fem.bounce.verification
python3 -B -m fem.bounce.figures
python3 -B -m fem.bounce.movie --ffmpeg "$HOME/miniconda3/envs/freecad_env/bin/ffmpeg"
python3 -B -m unittest -v fem.test_fem fem.test_foundation fem.test_intermediate fem.test_fall fem.test_bounce
```

Omit the FFmpeg option when available on PATH. The solver accepts case names after the options for selective reruns. The [default settings](../fem/bounce/default.json) extend [FEM 3.1 inputs](../fem/fall/default.json). Case overrides follow the base overrides. For a different installation copy [the study specification](../fem/bounce/cases.json) and supply `--config` and a separate `--output` to study and measure. In the base or individual case set `installation.ends_m` to two ENU positions and `installation.cut_m` to the common outer main rest cut in metres. An explicit JSON null solves a fresh bare-line cut at `installation.rig.pretension_N`. An omitted cut retains D's inventory. Other `installation.rig` overrides follow [Rig](../fem/rig.py), including material identifiers, backup extra fraction, sleeves, centre length, hardware and rubber run. The topology stays FreestyleV1. The test suite checks a 65 m span with a new cut. Use even n and stable steps dividing both 0.1 and 1 ms. The supplied analysis, replay, verification and movies assume the named study cases, six seconds, 1 ms frames and the D geometry. The summary requires a complete fall through arrest. Late pulses may vary with floating-point evaluation order.

Under `fem/results31b/runs/<case>/` the local files are as follows.

* `summary.json` contains settings, takeoff energy and kinematics, interpolated crossings, full-step extrema with times, work and impulses. The compact [summary](../fem/results31b/summary.csv) uses SI except step in µs. Its A and B columns are cell tensions. The drop is from release or takeoff to the first bottom after engagement. The 20 ms peaks use 1 ms means with a 1 ms sliding increment. The foot COM work measures transfer, separate from drive work.
* `history.npz` holds 1 ms states in site ENU, material paths, interval forces, masses and energy ledger. Scalar z uses A datum. Keys such as `A_U_N` are tower pulls including terminal weight. Keys `cell_A_N` and `cell_B_N` are inline. The final three nodes are A, B and COM. The 1 m gauge diagnostic is populated only for the two mains outside the centre and the centre backup.
* `cells.npy` is a memory-mappable float64 array with columns A and B in N, starting at t = 0 with spacing step_us × 10⁻⁶ s. The optional `full.csv` streams the same series with timestamps. The 40Hz and 1280Hz CSVs contain seconds and point, mean and filtered N for both ends at zero phase. `spectrum.npz` stores both spectra. The root `offsets.npz` retains all phase maxima. These neutral CSVs do not assume an unavailable vendor file layout.
* Conservative standing checkpoints and path-named NPZs retain full-rate pulse windows and simultaneous fields. Element indices start at zero. The [pulse table](../fem/results31b/pulses.csv) leaves last slack blank if absent in the preceding 3 ms. In particular, the coarse B main maximum lacks a recent slack crossing. The release archive uses 25 µs frames. Films preserve equal horizontal and vertical scale in each view with schematic towers, articulated leg symbols and exaggerated thickness. Slack leash shape is illustrative. Frames sample the histories, so read extrema from the numerical record.

## Recommendations for tower coupling

Use the matched equilibrium, signs, interface mass accounting, energy and momentum ledgers, broad COM motion and low-frequency traction envelopes for engineering development of the coupled solver. The standing first engagement and the 5 m/s case are useful timing and impulse regression cases. Exercise the coupling with several discretisations and loss assumptions. Drive each head with simultaneous vector components and match interface work and impulses at substeps. The present scalar load-cell records alone cannot supply direction or moments. The 1 ms vector snapshots need a bandwidth check before replay. Rigid-head reflection changes once the support moves.

Keep instantaneous local tension, extrapolated strain, contact counts, exact high-bounce takeoff, high-frequency phase and isolated tower peaks open. Measure actual cuts, head positions and motion, pretension, both end histories with timing and filter metadata, ring and COM trajectories, contact timing and leash extension. Synchronised video should distinguish upward loading from arrest. Characterise rubber return loops, webbing rate response and the upper tensile range independently. Repeat the longer installation with matched inventory and entry conditions, then compare distributions after the same sampling operation. The existing 6–7 kN observation alone cannot distinguish geometry, drive, material losses and instrument response.
