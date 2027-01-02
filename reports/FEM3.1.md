# FEM 3.1 — A leash fall on the intact FreestyleV1 line

**Rebound takes up almost the entire leash travel.** At first engagement the ring has risen 2.054 m and the walker has fallen only 46 mm. The initial 2.13 kN pulse slows the walker. Descent continues through repeated releases and catches until the first reversal at 1.734 s. A second low point at 5.122 s gives the largest drop, 3.901 m.

**The selected six-second run gives peak resultant pulls of 4.391 kN at A and 4.313 kN at B.** The most downward forces, 2.164 and 1.811 kN, both exceed their counterparts in the static 5 kN investigation. Peak force convergence remains unresolved. The central backup first exceeds its chart at 0.358 s. Treat later peaks as conditional numerical results. These calculations cannot establish a design load or a margin to failure.

[Complete animation](../fem/results31/fall.mp4) · [First contact at 1/20 speed](../fem/results31/catch.mp4) · [Through arrest at 1/4 speed](../fem/results31/arrest.mp4) · [Seven figures in PDF](../fem/results31/figures/fall.pdf) · [Tower loads, 10 µs](../fem/results31/loads.npz) · [Tower CSV, 1 ms](../fem/results31/tower_loads.csv)

![Ring and walker motion during the first engagement](../fem/results31/figures/engagement.png)

## Installed configuration and release

The source is [configuration D](../fem/results21/D.json.gz) from [FEM 2.1](FEM2.1.md), including its archived rig settings, common outer cut and **LC2 attachment points**. I froze the actual unloaded, pretensioned heads so that the installed lengths and nominal tension remain compatible. The nominal undeformed span is 50.690882 m. The locked span is 50.653477 m. Site coordinates are east, north and up in metres.

| Head | East | North | Up |
|---|---:|---:|---:|
| A | 60.853390 | 56.849049 | 12.084808 |
| B | 75.980499 | 105.190817 | 11.947928 |

[Static preparation](../fem/fall/model.py) calls the existing [geometrically exact chain solver](../fem/rig.py) twice with identical cuts. The unloaded line carries the additional 58 g ring. The standing solve adds the foot load of 72 kg at the same material label. The initial 2 kN setting applies to D's unloaded A-end axial force before fitting this ring. No force controller adjusts the cuts during refinement or motion.

| State | A / B terminal axial force (N) | Midpoint sag from current chord (m) |
|---|---:|---:|
| D LC2, compliant, 8 elements per section | 2000.00 / 1999.76 | 0.12610 |
| Rigid unloaded with ring, 32 | 2000.09 / 1999.84 | 0.12970 |
| D LC3, compliant, 8 | 2524.21 / 2522.04 | 3.69165 |
| Rigid standing with ring, 32 | 2533.40 / 2531.23 | 3.68247 |

D's 16.93 mm additional combined inward travel from LC2 to LC3 is suppressed. The comparison also includes the ring and finer mesh. Standing sag decreases 9.18 mm and A's tension increases 9.19 N. Unloaded and standing nodal residuals are below 7 × 10⁻¹⁰ N. The line and ring have a combined mass of 9.578822 kg. Including the walker gives 81.578822 kg.

* Both outer Dyneemite PRO mains have 20.794857872 m of inventory. Each separate outer backup has 21.314729319 m, 2.5% extra. Only the ends of each outer pair coincide. The backup has its own weighted sag, inertia and local slack.
* The 5 m Half-Marathon main and 5 m Dyneemite PRO backup in the trickzone share every node. The two sleeves, LSDTube and Project 44, add distributed mass. The full centre mass is 0.870 kg.
* Each end uses the B_4_60_m2 measured parallel assembly law once. Its 2.880 kg includes the internal limiter. The external limiter adds 0.088 kg. Both 4 m Dyneemite proxies share the rubber nodes at equal fractions. Each rubber-to-outer junction carries 0.216 kg of shackles and a 0.215 kg weblock. See [FEM 1 material provenance](FEM1.md), [chart data](../fem/freestyle_sources.json) and [rubber tests](../materials/bungee_measurements_v1.json).
* The HALO titanium ring is a common point on both centre paths, locked to the midpoint with no sliding or friction work. Its 72 mm bore is geometric metadata. There is no clearance impact. The Raed PRO leash is one massless, elastic ring-to-harness element with ideal loops. The 12.7 mm diameter does not determine the provisional EA of 50 kN. All body and leash values are in [default.json](../fem/fall/default.json).

The 1.70 m upright walker's COM starts 0.95 m above the webbing at site elevation 9.283924 m. The harness is 0.90 m above the webbing. All velocities vanish. Before release the foot transfers 706.32 N to the ring node. At time zero this force pair disappears, with the walker already represented by a separate mass. Coordinates, velocities, cuts, gravity and the 2434.08 J of initial elastic energy are continuous. There is no subsequent foot or body contact. The free line may pass through the projected walker. No prescribed impact, energy reset or equilibrium solve occurs during motion.

## Equations and implementation

The [native stepper](../fem/fall/step.cpp) uses three Cartesian components in a fixed orthonormal frame along horizontal AB, transverse and up. Gravity and the initial state preserve the vertical plane. The transverse coordinate starts exactly zero to suppress roundoff excitation. A rigid rotation maps loads to site ENU. Each section has n equal rest fractions. A section contributes half its interval mass to each neighbour, irrespective of stretch. Shared paths contribute their forces independently. Mass at either prescribed end remains in the gravity, kinetic and support accounts.

For an interval from i to j, write d = qⱼ − qᵢ, ℓ = ‖d‖, ε = ℓ/L₀ − 1. The force on i is T(ε)d/ℓ, with its opposite on j. The potential is L₀ times the integral of T from zero to ε. Both vanish for ε ≤ 0. The free nodes satisfy mᵢ q̈ᵢ = Σfᵢ − mᵢ g eᵤ, with g = 9.81 m/s². Collapsed cable intervals abort integration.

The harness position is h = q_COM − 0.05 eᵤ. With ring position r, extension x = max(0, ‖h − r‖ − 1.20), stiffness k = EA / 1.20 = 41666.67 N/m, the leash tension is kx and potential is kx²/2. For positive extension the ring receives kx(h − r)/‖h − r‖. The opposite force acts on the walker. An ideal horizontal guide cancels its horizontal component and does no work. The walker has only a vertical free coordinate. At zero separation the spring is slack. Every extension and release follows this same continuous law. The [event log](../fem/results31/summary.json) interpolates distance and vertical velocity crossings between steps.

[Material curves](../fem/materials.py) supply the actual piecewise cubic Hermite coefficients for webbing and linear intervals for rubber. The code integrates each polynomial analytically, matching the primitive at knots. The loading curve also governs unloading. No damping, strain-rate effect, hysteresis, rupture, permanent extension, aerodynamic drag or knot loss is included. Each law uses its imposed origin through the first positive point. The rubber test covers 1.73–3.50 m equivalent assembly length and 1270–5200 N. The Dyneemite response below 500 N and the Half-Marathon response below 1 kN also depend on the origin assumption.

Beyond the last datum the transient uses a straight continuation at the terminal tangent with a matching quadratic energy increment. The historical static solver retains its strict upper cutoff. The Dyneemite slope above 8000 N at 0.8048% strain is 2.146 MN per unit strain. The continuation is an explicit assumption with no strength check. It cannot predict survival. The rubber continuation would be needed to reach a 4 m limiter. The selected run stays below the upper rubber datum. A manufactured test stretches the limiters to verify this branch.

Time integration uses symmetric velocity Verlet. Kick velocities by half a step, drift coordinates by a full step, reassemble forces and complete the kick. At synchronized states, K = Σm‖v‖²/2 and G = Σmgz use the original A elevation as datum. The [study driver](../fem/fall/study.py) checks E = K + G + ΣU and momentum at every step. External impulse uses trapezoidal weight, **negative** of both exported tower pulls and the horizontal guide reaction. The integration step is 1 µs in the selected run. The state sampling interval is 1 ms. The two are independent.

### Relationship to Line Solver

I used Python Line Solver 0.1.0 at revision `712d04323d9f8d20ba589c3fc8a29ebe7466dc66` as a read-only verification dependency. Its `equilibrium/freestyle.py`, `network/model.py` and `dynamics/intact.py` define the reference assembled paths, diagonal mass and energy gradient. Its intact solver keeps the person attached. The failure solver cuts a path and uses an inextensible constraint with an impact loss ledger. Its contact model can transport material through the ring. Here both lines stay intact, contact labels stay fixed and the spring stores recoverable energy. The FEM chain solver already implements D's inventory. Reusing its equilibrium and polynomials avoids a second material database. The native loop makes multi-million-step histories practical without a runtime sibling dependency.

[Independent comparison](../fem/fall/compare.py) solves the original 50 m, eight-interval, bare FreestyleV1 case. The Line Solver result is 3.636799 m sag, 2528.482 N at A and 2416.159 J elastic. After mapping the networks, nodal masses agree, position differences are below 3 × 10⁻¹³ m and the elastic difference is 6.2 × 10⁻¹¹ J. Remove only the person's lumped load from a local reference network for the slack interval. Integrating its intact RHS with DOP853 from common coordinates gives a 62.679 mm rise in 5 ms. The maximum absolute coordinate difference at 1 ms observations is 2.8 × 10⁻¹⁰ m. [Reference output](../fem/results31/reference.json). This verifies common mechanics through early rebound. It supplies no experimental validation of the later leash catch.

## Six-second response

![Walker and line motion](../fem/results31/figures/motion.png)

| Event or extremum | Time after release (s) | Result |
|---|---:|---|
| First engagement | 0.096958 | Walker −0.951 m/s, ring +31.815 m/s vertically |
| Highest ring | 0.099687 | 2.102 m above release |
| First leash pulse maximum | 0.099839 | 2.131 kN |
| First release, next engagement | 0.147621, 0.150979 | Walker still moving down |
| Fastest descent | 0.820171 | −3.801 m/s |
| Maximum pull at A | 1.595452 | 4.391 kN |
| Peak leash and upward net acceleration | 1.649443 | 2.368 kN, 56.83 mm stretch, 23.08 m/s² |
| First downward excursion | 1.733567 | 3.896 m below release |
| Fastest ascent | 2.508937 | +3.667 m/s |
| Rebound apex | 3.434294 | 44.6 mm below release |
| Lowest ring | 5.104402 | 1.789 m below release |
| Greatest COM excursion | 5.121733 | 3.901 m down to site z = 5.383 m |
| Maximum pull at B | 5.336803 | 4.313 kN |

The simulation covers two arrests and renewed ascent. There are 104 engagements and 103 releases in this discretization. The count includes brief unloading episodes and is sensitive to high-frequency waves. Six seconds captures the principal sequence without assuming decay. These extrema apply only to that window. Site elevations do not establish terrain clearance.

### Distributed forces and material exposure

![Local forces](../fem/results31/figures/paths.png)

| Local maximum over all intervals | kN | Time (s) | Time with any interval above upper datum (s) |
|---|---:|---:|---:|
| Outer main A | 16.552 | 5.890030 | 0.648 |
| Outer main B | 17.007 | 5.385969 | 0.638 |
| Outer backup A | 12.825 | 4.201086 | 0.0048 |
| Outer backup B | 12.210 | 5.926003 | 0.0036 |
| Centre main | 5.223 | 5.045808 | 0 |
| Centre backup | 27.420 | 5.045808 | 3.030 |
| Rubber A | 4.617 | 5.349005 | 0 |
| Rubber B | 4.518 | 5.431839 | 0 |

Short, steep axial waves accompany the repeated straightening of low-mass, slack intervals. The separate outer backups begin under small self-weight tension, then repeatedly lose and regain tension. The centre paths have identical extension and very different stiffness. Local peak tension can greatly exceed the terminal traction because the intervening masses accelerate. The largest centre-backup value uses the tangent extension to about 1.71% strain. The strong mesh dependence and long exposure beyond 8 kN make this a warning about the model. The table uses every integration step. The path figure shows snapshots, so it misses some narrow spikes.

![Bungee extensions and limiter flags](../fem/results31/figures/rubber.png)

The two rubber assemblies initially store 2.189 kJ together. By 97 ms they have released about 0.888 kJ and the moving line carries 0.897 kJ of kinetic energy. The walker has released just 33 J gravitationally. On the first arrest the two rubbers together store about 4.28 kJ. Peak overall extensions above 1.50 m are 1.129 m at A (5.113146 s) and 1.132 m at B (4.987062 s). Both limiter pairs stay slack even locally. Rubber enters the unmeasured low-force interval for 0.720 and 0.799 s respectively in at least one element. The measured loading curve cannot determine how much energy real rubber would return.

### Comparison with the static investigation

![Tower components and magnitudes](../fem/results31/figures/towers.png)

Forces below act **on the towers** and include terminal half weights. D's T5000 state used a 3.364 kN downward midpoint load, 9.128 m sag and 145.08 mm total inward travel. Its 5 kN target was the A-end axial tension. The comparable resultant is 5.001 kN. Components in each dynamic row are independent extrema, so they cannot be combined into a simultaneous vector.

| Head and case | Peak norm (kN) | Most downward U (kN) | Most upward U (kN) |
|---|---:|---:|---:|
| A static T5000 | 5.001 | −1.743 | — |
| A rigid fall | 4.391 | −2.164 at 4.973629 s | +0.968 at 0.618846 s |
| B static T5000 | 4.991 | −1.714 | — |
| B rigid fall | 4.313 | −1.811 at 2.101423 s | +1.057 at 0.616305 s |

At the closest 10 µs samples to the resultant peaks the ENU vectors are (1.295, 4.138, −0.693) and (−1.282, −4.097, −0.418) kN respectively. Peak 20 ms mean magnitudes are 3.414 kN at 1.427 s and 3.425 kN at 4.998 s. The selected maxima are 12% and 14% below the static resultants, while the downward peaks are 24% and 6% larger. The sign reversals, different arrival times and spectral content matter to guy unloading, rocking and bending. No tower stresses have been inferred from static scaling.

## Verification and convergence

[Automated checks](../fem/test_fall.py) hold the standing foot force for 100 ms and test unchanged energy at release. The released ring's initial net upward force equals the removed foot load. Until first engagement, the walker follows z = z₀ − gt²/2 and v = −gt. A separate test attaches the same spring to a fixed support. The standing harness must travel 0.90 + 1.20 = 2.10 m before extension. This gives 0.654320 s, 6.41888 m/s and 1483.272 J. Solving kx²/2 = mg(2.10 + x) gives a peak of 11.847 kN with a stationary ring. The numerical test checks timing, energy and peak against these closed forms. This limiting case illustrates why specifying a 2.10 m ballistic fall for the moving system would give a different problem.

![Energy and momentum checks](../fem/results31/figures/balance.png)

Over six million steps the selected energy error ranges from −0.232 to +0.029 J, at most 0.0096% of initial elastic energy. The largest momentum residual in any component is 1.12 × 10⁻⁹ N s. Separate tests check the unilateral spring at each transition, both limiters under imposed extension, force as the derivative of stored energy including above the chart, prescribed support work, equilibrium inheritance and the archived load samples. All 38 FEM tests passed.

![Peak force sensitivity](../fem/results31/figures/convergence.png)

[Full refinement table](../fem/results31/convergence.csv). All cases use the same cuts and six-second duration. The first pulse column uses the first 130 ms. Raw maxima include every integration state. For the 20 ms diagnostic take consecutive 1 ms means of the stepwise magnitudes and slide a 20-bin box by 1 ms. The reported time is the window centre. This is a sensitivity measure only, with no assumed structural bandwidth.

| n per section | Step (µs) | Drop (m) | First pulse (kN) | Peak leash (kN) | A / B peaks (kN) | A / B 20 ms peaks (kN) | Max abs. ΔE (J) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 3.883 | 2.680 | 3.860 | 5.032 / 4.292 | 3.930 / 3.772 | 0.0064 |
| 16 | 1 | 3.881 | 2.281 | 2.827 | 4.290 / 4.387 | 3.485 / 3.521 | 0.0441 |
| 32 | 4 | 3.893 | 2.100 | 2.412 | 4.338 / 4.348 | 3.429 / 3.412 | 8.965 |
| 32 | 2 | 3.893 | 2.109 | 2.379 | 4.315 / 4.489 | 3.415 / 3.329 | 0.976 |
| **32** | **1** | **3.901** | **2.131** | **2.368** | **4.391 / 4.313** | **3.414 / 3.425** | **0.232** |
| 32 | 0.5 | 3.897 | 2.123 | 2.839 | 4.218 / 4.549 | 3.428 / 3.515 | 0.0267 |
| 32 | 0.25 | 3.887 | 2.111 | 2.557 | 4.568 / 4.518 | 3.402 / 3.436 | 0.0046 |
| 64 | 1 | 3.898 | 2.089 | 2.413 | 4.440 / 4.280 | 3.346 / 3.363 | 0.557 |
| 64 | 0.5 | 3.902 | 2.097 | 2.462 | 4.315 / 4.639 | 3.420 / 3.386 | 0.121 |

* Engagement falls between 96.865 and 97.003 ms. Doubling n from 32 to 64 at 1 µs changes the first pulse by 2% and the greatest drop by 3 mm. At n = 32 reducing the step from 1 to 0.25 µs reduces the energy error about fiftyfold.
* The late peaks do **not** show monotone convergence. Halving 1 µs at n = 32 shifts the largest leash force by 20% and moves the A peak from 1.595 to 5.012 s. At 1 µs the centre backup peak rises from 24.14 to 32.84 kN across the mesh series. Even the coarse A resultant briefly exceeds 5 kN. Low energy drift alone cannot validate peak predictions.
* The selected mesh is an intermediate resolution with both coarser and finer comparisons. For n ≥ 32, the maximum across the two heads varies from about 4.35 to 4.64 kN, and the 20 ms maxima across individual heads range from 3.33 to 3.52 kN. These are sample spreads, with no statistical interpretation. Instantaneous release, dispersive waves, repeated changes of active paths and unmeasured high-strain stiffness all limit interpretation. Numerical refinement cannot recover missing contact times or dissipation.

## Reproduction and data access

From the repository root use [the FEM requirements](../fem/requirements.txt), a C++17 g++ compiler, Pillow and FFmpeg with libx264. The study used Linux, Python 3.14.6, g++ 13.3, Pillow 13.0 and FFmpeg 9.1. The shared object builds in a temporary directory on first use. Matplotlib and the movies can run separately from the solver. The sibling checkout is needed only for the optional cross-check. The `-B` flag prevents Python cache writes there.

```bash
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem31mpl
python3 -B -m fem.fall.study
python3 -B -m fem.fall.study --convergence --jobs 4
python3 -B -m fem.fall.compare
python3 -B -m fem.fall.figures
python3 -B -m fem.fall.movie --ffmpeg "$HOME/miniconda3/envs/freecad_env/bin/ffmpeg"
python3 -B -m unittest -v fem.test_fem fem.test_foundation fem.test_intermediate fem.test_fall
```

Omit the FFmpeg option if the executable is on PATH. The solver overwrites its output files. For variations use `--config /tmp/myfall.json --output /tmp/myfall` with a complete copy of the default settings. Use the same output option for figures and movies. The refinement command overrides mesh and step. Use even n, a step dividing 1 ms, and a sample interval dividing 50 ms and the run duration. For the standard plots and movies keep the default 1 ms samples and six-second duration. The archived results use double precision. Late individual waves can change with floating-point evaluation order, so compare trends and balances across platforms.

* [summary.json](../fem/results31/summary.json) holds settings, input and solver digests, equilibria, all-step extrema as [value, time in s], events and per-path exposure durations. The static solver's `walker_kg` field includes the ring as part of the midpoint load only in the two static records. For each path, slack, below-first-positive and above-range durations count steps with any such interval. They may overlap.
* [history.npz](../fem/results31/history.npz) contains 6001 site position and velocity frames. Node indices −3, −2 and −1 are A, B and COM. The unloaded array omits COM. Scalar `com_z_m` and `ring_z_m` use the A datum. `ring_m` and `harness_m` are site coordinates. The walker has zero horizontal velocity and acceleration. `path_nodes` indexes each ordered path, `element_rest_m` gives rest length per element by path, and `tension_N` has axes time, path, element. The two rubber lengths include the resting 1.50 m. The four limiter masks are per element. Path keys ending in `_J` are elastic energy. Line and walker K and G, leash energy, total, error, guide load and impulse residual are separate. The 6000 mean and peak bins are indexed by `bin_start_s`.
* [loads.npz](../fem/results31/loads.npz) contains 600001 times and `tower_N[time, A or B, east/north/up]` in N. [tower_loads.csv](../fem/results31/tower_loads.csv) has simultaneous 1 ms ENU snapshots and norms. These files include the preload. Neither export applies an anti-alias filter. Use the finer archive for structural input, check bandwidth and filter before decimation. Preserve vector phase. For a structural model already equilibrated with standing traction, use increments from the initial row. Do not double-count gravity or preload.

```python
import numpy as np
with np.load("fem/results31/loads.npz") as loads:
    time = loads["time_s"]
    loads_AB = loads["tower_N"]
    increments = loads_AB - loads_AB[0]
with np.load("fem/results31/history.npz") as h:
    rubber_A = h["tension_N"][:, list(h["paths"]).index("end_A_rubber")]
    walker_site = h["position_m"][:, -1]
```

The [movies](../fem/fall/movie.py) use equal horizontal and vertical scales, actual head locations, schematic towers and an enlarged moving view. Line weights and some markers are exaggerated for visibility. Two straight legs illustrate slack leash length without modelling its shape. The 50 fps movies resample stored frames. Read peaks from the numerical record.

## FEM 3.2 coupling

`Model.integrate(q, v, steps, heads=...)` accepts prescribed head histories now. Shape is (steps + 1, 3, 2, 3), ordered by time, position/velocity/acceleration, A/B and local component. Transform ENU positions with `(X - model.origin) @ model.basis.T` and vectors with `V @ model.basis.T`. Use the original frame throughout. The returned ENU load is the sum of endpoint tensions and terminal weight minus terminal lumped mass times head acceleration. The returned `support_W` is the negative sum of tower force dotted with head velocity. Integrate it for the moving-boundary work correction. The prescribed-motion test moves both heads, including transverse acceleration.

For two-way coupling, start in a common compliant standing equilibrium with the ring and D inventory. Transfer each plate reference position and rotation to its offset attachment, including rotational terms in velocity and acceleration. Supply trial kinematics at line substeps, return forces and offset moments to the plate, and match velocities, impulses and work at the interface. Iterate on copies of the previous accepted line and structural state, including soil friction history. Commit both only after the interface residuals and combined energy ledger close. Assign terminal inertia once. A monolithic alternative can assemble that mass on the structural side and omit the terminal inertial subtraction.

The rigid heads reflect waves and exchange no work. Real head motion can change the timing, spectrum and force direction in either direction. A replay of this archive tests one-way structural response only. Before interpreting the short spikes physically, constrain the leash EA, webbing response above the chart, unloading and rate dependence, ring clearance and foot release duration with measurements. Check the effect of body motion and contact, then repeat convergence tests for both interface impulses and structural response.
