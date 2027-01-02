# FEM 3.3d — Sliding tapes on the 50 m tree rig

**Irregular spacing reduced late main motion in one free-pulse experiment. It did not consistently suppress coherent motion or reduce anchor loads.** On the finer lateral mesh, three irregular layouts gave 0.159–0.170 m/s main RMS against 0.188 regular. Their total modeled losses were 7–9 mJ higher from a 500 mJ start. At sustained 7.73 Hz all three instead moved more. The ranking depends on excitation, observable and mesh.

**Adding tapes changed where fast motion and loss occurred.** On the matched 40-element B475 ascent runs the low-friction layouts reached about 35 m/s locally, up from 28 m/s untaped. The 41 ms arrest crests all stayed within 3 N of the untaped 3.194 kN. The experimental sample was 3.76 kN. Changing release phase mattered much more than spacing.

[Installation and equilibrium](../fem/tapes/model.py) · [Contact law](../fem/tapes/contact.h) · [Run definitions](../fem/tapes/run.py) · [Balances](../fem/results33d/energy.csv) · [Reproduction](#reproduction)

**Animations** show simulated nodes and tape labels. [Irregular ascent](../fem/results33d/ascent_i11.gif) and [regular upper turn](../fem/results33d/upper_regular.gif) run from one second before slip to 3.18 s after, at half speed. The overview uses equal scales. The enlarged view subtracts the moving main chord on A and the gauges show change of main rest label since occupied equilibrium. Distance totals include the entire pumping train. The grey guide joins COM and ring irrespective of leash load. [Regular and irregular lateral pulses](../fem/results33d/pulse.gif) show the first 1.2 s in plan at one tenth speed with magnified transverse deflection. The short velocity traces follow the backbone. All three use 25 frames/s.

## What was held constant

Use the [3.3b tree reconstruction](FEM3.3b.md) and [3.3c continuous leg, leash and drag model](FEM3.3c.md). The reference is the conditional B475 train with the same 0.82662 multiplier on the two B_4_56 force charts. Fix the original eight-interval inverse cut **once** at 20.7741299334 m per main and 21.2934831817 m per backup. Preserve both assemblies, limiters, hardware, ring, the tied 5 m sleeved trickzone and 74 kg walker. All comparisons use the same material mass. Tapes have no added mass. Supports are level and fixed at 50 m. The tower calculation and material database are unchanged.

Use four eyes per outer pair, giving five bays bounded by existing junctions. Define spacing on main rest material. Regular pitch is 4.15483 m. For each of seeds 11, 22 and 33 draw four uniform gaps on [3,5] m, accepting when the closing gap is also in range. Repeat with the same generator for B. Initially assign 1.025 times each pitch to the corresponding backup bay. This keeps local nominal excess uniform. Actual tape locations, their allocation of excess, friction and installation history are unmeasured. These are matched hypothetical installations. The logs supply no controlled regular versus irregular trial.

## Mechanics

Use rest metres increasing from A to B on each outer pair. A massless tape
joins one fixed backup label b to a mobile main label s. With linear truss
shape functions write B = X_b(b), M = Σ Nᵢ(s) qᵢ, r = B − M, d = |r|,
λ = |Mₛ| and t = Mₛ/λ. Thus

    ṙ = v_b − Σ Nᵢ vᵢ − λ t ṡ
    U = ½ k [d − c]₊²,    F = k [d − c]₊ r/d   (zero in clearance)
    f_b = −F,    fᵢ = Nᵢ F
    P_b + P_main + U̇ = −(F·t) λ ṡ.

The nodal pair conserves force and moment. The last term uses **material**
velocity on the main in the force work. Counting the velocity of the moving
interpolation point there would erase sliding work. A locked label stores
elastic energy even for axial offset. A free loaded eye requires F·t = 0.

Assume a loose eye without clamping preload or wrap amplification. Use
N = |F − (F·t)t| as the bearing force. Stick if |F·t| ≤ μN. On slip take
F·t = sign(ṡ) μN, hence Ḋ = μN λ|ṡ| ≥ 0. A viscous drag would creep at
rest and a smooth tanh law would need a speed scale. Use rate-independent
Coulomb return with finite connector compliance instead. For each straight
element let p be the projection of r onto t and h its perpendicular length.
Slide by sign(p) times the excess of |p| over
max(μh, √[c²−h²]₊), stopping first at a knot. Re-evaluate the outgoing
direction there, stopping if it offers no admissible descent. A vertex can
support a range of reactions. Retain the last label in clearance. No search
across remote folds. This local return only decreases U at frozen geometry.
Both position and nodal force weights agree across a knot.

Use updated labels for the second Verlet kick. Integrate μN over travelled
current distance (endpoint quadrature in time), separately accumulate
signed nodal force work against actual displacements and check
W_main + W_backup + ΔU + D. Projection at frozen end geometry alone would
count the small elastic predictor error as loss even at μ = 0. Check the
remaining integration error under timestep refinement.

Choose k = 2 kN/m and c = 5 mm as compliant eye assumptions. A 1 N pull adds 0.5 mm beyond clearance. Compare μ = 0, .05 and .25 with no static/kinetic split, plus fixed s with the same spring and clearance. These values span a free eye, relatively easy sliding and substantial sticking. There is no measured Dyneemite Pro interface law here. No smoothing velocity, fitted damping, rolling inertia, tape stretch history, failure or inter-eye impact is included. The outer path ends act as stops. Each eye carries its own state and properties. A future detachment rule will have to account for its remaining stored energy.

### Static solution

[Installed and settled labels, bay lengths and depths](../fem/results33d/static.csv) · [Analytical checks](../fem/results33d/catenary.csv)

Specify two sequences of `Tape(main, backup, mu, fixed, clearance, k)` in metres and SI through `install`. Main labels never snap to a node. Divide the backup at its exact specified labels, assigning full elements within each bay. Only the **number** of intervals is rounded. Recompute individual rest lengths, half masses, areas, strains, branch energies and work from those lengths. The 40-element comparisons have 6–10 elements per taped bay. Use finer grids for wave checks.

Shoot for the initial backbone force, each bay's starting force and free labels. Add gravity along each polygon with half weights at the ends. The difference between the next starting and previous ending tension vectors is F. Thus B = M + (c/|F| + 1/k) F for loaded eyes. Apply the interpolated forces to the backbone, invert the existing force curves, integrate lengths and close every bay and the support span together. For frictional starts assume monotone slip from installed labels to equilibrium. Enforce F·t in the static cone with equality of the appropriate sign for displaced labels. Other loading paths can stick at other equilibria. Initialize the relaxation branches at the settled positive strains. No placement work enters the subsequent dynamics.

![Individual hanging bays and analytical catenary check](../fem/results33d/static.png)

For inextensible length L, horizontal span X and rise Z, solve 2a sinh(X/2a) = √(L²−Z²), a = horizontal tension divided by weight per metre. The low point is at X/2 − a atanh(Z/L). Compare the cosh profile at equal **arc labels** with an independently closed polygon using vertical force linear in rest length. At level, 0.36% main strain, maximum position errors for 4, 8, 16 and 32 elements are 12.18, 2.94, 0.73 and 0.18 mm. The actual elastic seed 11 A bays also agree with the inextensible limit within 6 mm at their own endpoints.

* At fixed regular label separation, increasing prescribed main strain from 0 to .36 to .80% reduces level analytical depth from 406 to 376 to 335 mm. At .36% strain, tilting the chord to 10° and 20° gives about 381 and 399 mm vertical depth below the chord. These are isolated geometric probes with the same bay inventory.
* Occupied equilibrium on side A gives 300–475 mm depth for free regular eyes, 323–449 mm at .05 and 382–385 mm at .25 or locked. Geometry and gravity break bay equivalence even with equal pitch. The largest initial main migration is 64 mm free and 45 mm at .05. Untaped depth is 1.904 m per side.
* Advance all four A main labels by 30 mm, keeping backup labels fixed. The first bay depth stays at 300 mm free, falls from 323 to 312 mm at .05 and from 382 to 314 mm locked. Instead advancing only backup labels by 30 mm gives 304, 327 and 441 mm. In both tests the last bay pays for the first. No material is added.

## Controlled transverse motion

[Modes and participation](../fem/results33d/modes.csv) · [Modal refinement](../fem/results33d/modal_grid.csv) · [Wave statistics](../fem/results33d/waves.csv) · [Half-second envelopes](../fem/results33d/envelopes.csv) · [Spatial samples](../fem/results33d/spatial.csv)

The [3.1b kernel](FEM3.1b.md) integrates three Cartesian components at line nodes. Gravity equilibrium and unperturbed pumping stay in the vertical span plane. The separate tests excite the horizontal cross-span direction y. The walker remains vertically guided and the foot transmits only a vertical force. The unilateral leash can exert lateral pull. There is no lateral balance controller, torsion, finite ribbon width, bending, web collision, wind or lateral drag. Disable the vertical drag split for these tests too. These results concern transverse string waves with a standing point load.

For each taut interval the small lateral stiffness is T/length times the two-node difference matrix. A loaded eye adds |F|/d times the outer product of its relative shape vector. Main projection and lengths have no first-order change under a purely lateral perturbation of the planar equilibrium. Solve the mass-normalized symmetric eigenproblem with both supports removed. Report the squared projection of the normalized forcing patch and sampled A-main shapes. The lowest modes shift from .400 and .401 Hz untaped to .810 and .820 Hz regular and .789 and .811 Hz for seed 11 at n = 40. They couple weakly to the main. In the 1.7–2.1 Hz band the most participating regular mode moves from 1.871 to 1.890 Hz between n = 40 and 240. The corresponding seed 11 mode moves from 1.883 to 1.886 Hz.

Give A main an initial Gaussian velocity patch centred at 6.2 rest metres with 1 m standard deviation and exactly 0.5 J total kinetic energy. Alternatively start from rest and distribute a sinusoidal force of total amplitude 0.8 N with the same weights. Apply impulses every 2 ms and count the exact kinetic change and momentum increment. Hold leg reach constant throughout each 8 s test. The drive frequencies probe the occupied low mode and strong coarse-grid participation around 7.73 Hz taped and 8.06 Hz untaped. Equal forces can do very different work.

![Lateral pulse envelopes and constant-amplitude excitation](../fem/results33d/waves.png)

The three dissipative panels use n = 120 and 5 µs. The elastic panel uses n = 40 and 10 µs. Measure main and backup y velocities on corresponding fractions of outer rest inventory, interpolating the backup. For main velocity matrix V over seconds 4–8, define common fraction as mean-square spatial average divided by overall mean square. Also measure the largest eigenvalue of VᵀV divided by its trace. This second fraction counts a coherent standing shape even when its opposite lobes cancel. Estimate apparent amplitude decay by fitting log RMS across all sixteen half-second bins. Loss includes both material branches and sliding.

| Free pulse, n = 120 | Main / backup RMS m/s | Relative RMS m/s | Common / leading fraction | Decay s⁻¹ | Loss J | Late A lateral RMS N |
|---|---:|---:|---:|---:|---:|---:|
| Regular | .188 / .244 | .306 | .047 / .294 | .109 | .352 | 4.13 |
| Seed 11 | .159 / .215 | .266 | .041 / .440 | .123 | .360 | 3.21 |
| Seed 22 | .165 / .200 | .258 | .067 / .246 | .126 | .360 | 4.22 |
| Seed 33 | .170 / .193 | .256 | .045 / .326 | .111 | .362 | 3.77 |

Individual losses in the regular pulse were .249 J web, .046 J rubber and .057 J friction. Irregular friction alone was .066, .058 and .066 J. The loss differences exceed the individual numerical residuals here but are small compared with the mesh effect. At n = 40 and 10 µs regular loss was .398 J and untaped loss .057 J. Corresponding main RMS values were .244 and .553 m/s. A change in spacing is a much smaller intervention than attaching the backup.

**Redistribution.** With both branches disabled and μ = 0, regular apparent decay is .050 s⁻¹ despite zero physical loss. The eyes transfer a net .264 J to the backup and retain about .003 J more energy. Irregular apparent rates are .046–.053 s⁻¹. Different phases, reflections and transfer can shrink a main envelope in a conservative solve. An envelope slope alone cannot identify friction.

![Main wavefronts and energy per metre on A](../fem/results33d/spatial.png)

The heat maps use equal horizontal widths per section, red for positive y velocity and blue for negative. At about 3 m on A main, separate incoming and returning packets approximately with (vᵧ ± 316 ∂y/∂s)/2, using √(2210/.022) m/s. At n = 120 the incident peak arrives near 10 ms and the return from the end assembly near 28 ms, with 0.89 peak magnitude ratio in all four cases. This local amplitude ratio does not measure reflected energy. Later waves overlap. The spatial CSV reports sampled velocity, finite-difference acceleration RMS and half-mass kinetic contributions per node. The figures use per-metre density. Acceleration is bandwidth limited.

**Sustained drive.** At 1.88 Hz, n = 120, regular main RMS is .219 m/s versus .219, .199 and .226. All have .840–.842 common and over .998 leading fraction. Backup phase relative to main is −37°, −50°, −51° and −33°, using the argument of the summed conjugate-main times backup Fourier amplitudes with a Hann window. At 7.73 Hz regular gives .100 m/s versus .129, .119 and .112. Input work is .235 J versus .415, .340 and .270 J. Physical losses are .106 J versus .139, .141 and .107 J. Larger absolute loss can accompany a larger response. At 8.06 Hz on the coarse grid untaped RMS is 1.588 m/s against .180 regular and .182–.184 irregular.

**Resolution limits.** At 7.73 Hz and 5 µs, regular / seed 11 RMS changes from .653 / .641 at n = 40 to .240 / .245 at 60 and .100 / .129 at 120. Halving the step alone from 10 µs at 40 changes .647 / .634 to .653 / .641. The backup has low tension and short wavelengths. The strongest regular mode within 7.4–8.6 Hz shifts from 7.726 through 7.937 to 8.166 Hz on those three meshes. At n = 160 and 240 the strongest is 8.315 and 8.163 Hz. Individual peaks exchange participation. Even pulse spectra change from a dominant 7.75 Hz bin to 16.25 Hz at finer resolution. Treat the high-frequency rankings as unresolved. The 4 s spectra have 0.25 Hz bins.

## Continuous B475 pumping and release

[Matched histories](../fem/results33d/histories.csv) · [Work, forecast and peaks](../fem/results33d/pumping.csv) · [Air losses](../fem/results33d/air.csv) · [Each tape](../fem/results33d/contacts.csv) · [Each bay](../fem/results33d/loops.csv) · [Spectral bands](../fem/results33d/spectra.csv)

Keep the [selected 3.3c drive](../fem/results33c/selected.csv), 3.3 s period, 0.35 m stroke, 0.55 s ramps starting at 0.1 s, 9 kN/m leg and 2600 N cap. Keep rubber 4400 N at 80 ms, web 120 kN at 1 ms and the existing 2 ms still-air split. Use the same 10 ms withdrawal at 19.468 s on ascent or 20.400 s near the upper turn and continue for 14 s. Both start in occupied equilibrium and include uninterrupted pumping. The clocks describe the reference takeoffs. There is no retiming, velocity assignment, force adjustment or new fit for the tapes.

Register sample 395 to bin index 18667 of the simulated 1 ms A-cell means with the centred 41 ms filter. Retain the B clock of 192/4589 s per sample. Score the first 396 samples and the following eight seconds separately. Use the 3.3c crest windows of 0.9–3.0 s after slip and 2.6–4.0 s after arrest. The following comparisons use n = 40 and 10 µs. Irregular ranges cover all three seeds at μ = .05.

| Setup | Ascent arrest / rebound N | Upper arrest / rebound N | Ascent tape loss J | Peak tape pull N, ascent |
|---|---:|---:|---:|---:|
| Recorded | 3760 / 3260 | same event | — | — |
| Untaped | 3194 / 2996 | 3560 / 3254 | 0 | — |
| Regular, free | 3192 / 2997 | 3555 / 3256 | 0 | 78 |
| Regular, .05 | 3195 / 2998 | 3554 / 3256 | 8.53 | 79 |
| Irregular, .05 | 3192–3194 / 2998 | 3553–3557 / 3256 | 8.32–8.53 | 79–87 |
| Regular, .25 | 3193 / 3000 | 3555 / 3258 | 28.29 | 98 |
| Regular, locked | 3198 / 3002 | 3557 / 3261 | 0 | 129 |

![Measured and forecast forces, spatial speed, spectrum and tape work](../fem/results33d/loads.png)

The pre-fall RMS stays close to 86 N for all unshielded cases. The regular low-friction forecast RMS is 483 N on ascent and 122 N on upper release. The corresponding untaped values are 476 and 122 N. The tapes leave the ascent underprediction unresolved. The 3.3b calibration, clock registration and retrospective choice of event limit independence. There is no additional validation from reusing one observed pulse for both phases.

**Pumping.** Define retention efficiency as change in total mechanical energy from rest through slip onset divided by signed active work through that instant. This excludes the subsequent withdrawal and measures mechanical retention only. On ascent, untaped net work is 1553 J from 2439 J positive and 886 J absorbed. Mechanical gain is 780 J, or 50.2%. Regular gives 1550 J net, 777 J gain and 50.1%. All three irregular cases round to 50.1%. By upper release regular net input is 1473 J and gain 672 J, or 45.6%. The energy file includes any additional work during withdrawal.

**Force transfer.** In regular ascent the tapes do −445.83 J on the main and +437.30 J on the backup including the pump and tail. Sliding removes 8.53 J. Total absolute sliding is 54.76 m over eight eyes. For example A3 travels 8.32 m but finishes just 31 mm from its settled label. Free and .25 regular eyes total 62.81 and 33.10 m respectively. Fixed labels keep the compliant radial coupling and develop larger forces. The contact table uses full-rate peaks and distances. Its label extrema use 10 ms snapshots in pumping and 2 ms in lateral runs. Knot counts are arrivals at interior element boundaries, including a possible stop there.

On ascent, the five seed 11 A bays show maximum vertical departures of .77, .59, .41, .48 and .67 m from linear interpolation between their moving ends at equal rest fractions. Their peak sampled speeds range from 15.7 to 28.1 m/s. These diagnostics include the end nodes and use 10 ms frames. They distinguish local motion from translation of the entire line. On the untaped A backup the maximum departure is 1.99 m.

**Fast webbing and shielding.** Retain 1.2 kg/m³ density, effective width .03 m per loose path, centre and ends counted once, and walker area .6 m². Use incoming vertical speeds at each drag half-step and the exact nodal kinetic decrement. A common node contributes to each component according to its area. Figures using 10 ms frames can miss extrema.

| Ascent run | Peak m/s | Air J | Above 10 m/s J | Fraction | Rubber / web J |
|---|---:|---:|---:|---:|---:|
| 3.3c untaped, n = 8 | 28.85 | 1609 | 868 | 54% | 1200 / 32 |
| Untaped | 28.41 | 1630 | 889 | 55% | 1191 / 17 |
| Regular | 34.72 | 1597 | 932 | 58% | 1189 / 41 |
| Seed 11 | 34.67 | 1599 | 930 | 58% | 1189 / 39 |
| Regular, 25% backup exposure | 41.79 | 1513 | 904 | 60% | 1245 / 36 |

The regular peak is in the tied centre. Outer backup drag grows from 523 to 613 J while outer main drag falls from 648 to 521 J. The total changes less than either component. Upper release leaves only 10 J above threshold in 1048 J of regular air loss. Phase determines whether these short, fast motions dominate.

Reducing the outer backup effective area to 25% raises regular arrest by 37 N and rebound by 36 N and doubles friction work to 19.75 J. The corresponding untaped arrest increase is 35 N. Seed 11 reaches 37.79 m/s under shielding. Reduced exposure permits larger speeds and changes their distribution even during pumping. The exposure fraction is a sensitivity assumption shared with 3.3c. These simulations do not resolve wakes or prove that taping shields a particular area.

**Anchor transients.** The 80–200 Hz A-cell RMS on ascent is 13.44 N untaped, 10.83 regular and 9.42–11.43 irregular. At 20–80 Hz the corresponding values are 18.43, 13.10 and 13.82–17.66 N. For n = 80 at 5 µs the 80–200 Hz band is 12.65 untaped, 6.53 regular and 7.62 for seed 11. The unfiltered minimum changes especially strongly with resolution, falling to 7 N untaped against 1006 N regular at n = 80. The [comparison table](../fem/results33d/pumping.csv) also gives the B-end broad peaks. None of these short features can be verified against a roughly 24 Hz scalar export. The CSV integrates a Hann periodogram over the first 3 s after slip. The figure smooths by averaging overlapping 500 ms Hann spectra. Millisecond averaging attenuates fast signals and cannot exclude aliasing. Neither spectral peaks nor microstep extrema are converged design loads.

## Verification

[Native sliding check](../fem/tapes/check.cpp) · [Tests](../fem/test_tapes.py) · [Reduction](../fem/tapes/compare.py) · [Every run](../fem/results33d/energy.csv)

Retain the [3.3a](FEM3.3a.md) and [3.3a.1](FEM3.3a.1.md) accounting convention and [3.3c](FEM3.3c.md) fixed-support limits. At integration rate use

    R = Δ(K + G + U_line + U_branches + U_leg + U_leash + ΣU_tape)
        + D_rubber + D_web + D_air + D_release + D_slide
        − W_leg command − W_external drive.

Include both end weights, support and guide reactions, initial momentum and exact drag and imposed impulses. Contact forces are internal. Their signed nodal work is checked independently of global closure and never added to it. Reconstruct the residual every 2 ms from separate cumulative channels, compare against the integrated ledger, check monotone losses and sum the individual eye and drag contributions. All 82 runs pass 2.5 J and .001 N s per component. Worst global imbalance is .08446 J or less, worst momentum discrepancy below 8.4 × 10⁻¹⁰ N s and maximum tape work defect below .000123 J. Limiters remain slack. On the 0.5 J fine pulses the global errors reach .00252 J, small relative to pulse energy but relevant to millijoule differences.

The prescribed rail test uses stretch 1.2, constant 100 N bearing and 4 m motion in each direction across three knots. It checks distributed reactions, label speed, loss of 80 J at μ = .2 and zero at μ = 0. A bent rail tests stopping at a corner and unloading into clearance. Separate dynamic tests check a moving frictionless eye, a dissipative eye, fixed labels, restart and static hold. The original n = 8 trajectory reproduces the 3.3c ascent speed and peak. The bare kernel comparison checks every output field over a short hold.

| Seed 11 ascent | Step µs | Max abs R J | Max tape defect µJ | Peak / rebound N | Speed m/s | Sliding loss J |
|---|---:|---:|---:|---:|---:|---:|
| 40 | 10 | .05549 | 111 | 3194 / 2998 | 34.67 | 8.53 |
| 40 | 5 | .01744 | 25 | 3198 / 2999 | 34.73 | 8.74 |
| 40 | 2.5 | .00487 | 7 | 3197 / 2998 | 34.67 | 8.66 |
| 32 | 5 | .01374 | 21 | 3196 / 2998 | 34.15 | 9.18 |
| 60 | 5 | .01201 | 31 | 3190 / 2998 | 34.01 | 8.15 |
| 80 | 5 | .04286 | 37 | 3193 / 2998 | 33.40 | 7.91 |

The last three rows compare with 40 at 5 µs. Use the same cuts, labels, split and drive, re-equilibrating each grid. At 80 intervals the seed 11 bays have at least 14 elements. Regular / untaped give 33.35 / 28.79 m/s and 951 / 889 J above threshold. The speed increase survives refinement. Seed-level arrest differences are smaller than the numerical variation. The fine lateral runs use at least 20 elements per bay, sufficient to resolve individual loops and the low mode but still sensitive near higher resonances.

## Reproduction

Use the repository root, [existing dependencies](../fem/requirements.txt), Pillow, DejaVu Sans and g++ with C++17. Allow about 3 GiB for ignored histories. The full historical test suite also needs the earlier installation and simulation archives.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem33dmpl
python3 -m fem.tapes.static
python3 -m fem.tapes.run --jobs 6
python3 -m fem.tapes.compare
python3 -m fem.tapes.figures
python3 -m fem.tapes.movie
python3 -B -m unittest -v fem.test_tapes
python3 -B -m unittest discover -v
```

For a subset use e.g. `python3 -m fem.tapes.run ascent_regular ascent_i11 fine0_regular`. Reduction expects the whole set. In [run definitions](../fem/tapes/run.py), bare means untaped, free means frictionless, rough means .25 and locked means fixed. Prefixes grid, dense, refine and fine mark resolution studies. See the energy CSV for each mesh and timestep. The histories store SI 1 ms cell means and lateral A pull, 2 ms energy channels, node paths and rest lengths, and snapshots of positions, velocities, main labels, cumulative distances and losses. In spatial.csv paths 3 and 7 are A and B outer mains, 4 and 8 their backups. In contacts.csv eyes 1–4 are A and 5–8 are B in increasing span coordinates.

## Independent assessment

I would keep irregular spacing as a testable installation choice. It modestly reduced late main motion in the matched pulse trials. The leading spatial fraction sometimes increased, the sustained response reversed the ranking at one drive frequency, and the elastic control exhibited apparent decay. There is no general evidence here for suppression of coherent oscillations. There is a small increase in physical loss in the fine free pulses, with no consistent friction advantage during freestyle. Attaching the backup changes local speeds, loss partition and fast anchor content. Changing the spacing alone produces no reliable reduction in broad arrest or rebound.

Measure installed labels on both webs, loaded slip and clearance first. Repeat identical lateral impulses and swept forcing at matched tension and slack with synchronized views of both paths and native high-rate reaction measurements at both ends. Record walker and ring motion, air speed and relative web orientation during pumping. These checks would separate changes in release phase, contact work and exposure before transferring any load estimates to towers.
