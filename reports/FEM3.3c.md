# FEM 3.3c — Continuous pumping on the 50 m tree rig

**Pumping explains much of the growing oscillation. It leaves the release phase unresolved.** Across five candidate falls, the original chart with a possible −200 N instrument shift follows the pre-fall history to 64 N mean waveform RMS. With that same assumption the first rebound is on average 154 N high after ascent release and 428 N high after upper-turn release. The least biased arrest prediction comes from a different assumption in each phase. Agreement on the peak alone gives little evidence for a particular takeoff state.

**Local motion matters for drag.** In the B475 ascent example, speeds above 10 m/s occupy 0.254% of effective area × time and account for 54% of modeled air loss. Releasing at the top reduces that contribution from 868 J to 8 J. The area and vertical drag law are assumptions. This is a fixed-support reconstruction with no change to the tower model or material database.

[Measured and calculated samples](../fem/results33c/histories.csv) · [Forecast scores](../fem/results33c/comparison.csv) · [Work by cycle](../fem/results33c/cycles.csv) · [Reproduction](#reproduction)

**Complete animations** at 25 frames/s show the computed meshes, ring, COM, active work and instrument trace from rest through decay. A filled point marks the ring, a hollow point the walker. The green segment carries foot load and red shows a loaded leash. The plots use equal spatial scales. The force cursor follows a 41 ms average.

[B475 ascent](../fem/results33c/B475_scaled_ascent.gif) · [C861 upper turn](../fem/results33c/C861_scaled_upper.gif) · [Two takeoffs and landings before a fall](../fem/results33c/recontact.gif)

![Five fitted windows and subsequent held-out samples](../fem/results33c/forecast.png)

## What is known about the installation

The [experiment metadata](../data/50mRigwith4_56bungees/LineScale_benchmark.json) now identifies the 1.46 kN plateau as unloaded. The rig had already been sessioned. Air temperature was below 10 °C, with no exact value. Orange and black sleeves distinguish two separate B_4_56 assemblies. Only one was characterized. Neither the correspondence to a particular end nor either installed length is known. Combined nominal area of main and backup is approximately 2 m². Possible zero error or drift is 0.1–0.2 kN. No measured correction or temperature law is available.

Keep the [3.3b configuration and timebase](FEM3.3b.md), including the level 50 m supports, equal outer cuts, 2.5% backup excess, separate outer backup nodes, tied 5 m centre, end masses, both limiter proxies and the 58 g ring. A 74 kg walker moves vertically at midspan. The harness is 50 mm below the COM and the 1.25 m leash has EA 50 kN. The line can cross the projected body. Ring travel along the web, posture, lateral misses, wind and tree displacement are unresolved. The late C and E medians are 2.21 and 2.20 kN. A stationary person at the centre remains a modeling assumption.

### Static uncertainty

[Solver](../fem/pumping/static.py) · [990 scenarios](../fem/results33c/static.csv)

Let reading = force + bias. Infer the common main cut at 1460 N minus A-log bias before adding the ring, then lock it, add the ring and solve empty and occupied. Ring weight changes the empty reading by less than 1 N here. Treat each force multiplier and effective relaxed length independently in the force–strain inversion. Changing length also changes tangent stiffness per metre. Hold assembly masses fixed. Use both orderings for selected unequal pairs. A and B here denote supports, independent of recording IDs.

Test constant bias and changes of ±100 or ±200 N, keeping the initial and final biases within ±200 N. One drift model interpolates linearly between the middle of the A plateau and the middle of the last 500 E samples, using header clocks plus plot time. C lies 58% of the way along this interval. A second model completes the change before the occupied readings. This step is a limiting case of early drift. Require both displayed C and E levels within 30 N of their medians for the descriptive compatibility flag. This grid and tolerance have no probabilistic interpretation.

| Force factors A/B | Relaxed lengths m | Initial bias → final N | Law | Predicted C/E N | Loaded lengths A/B m |
|---|---|---|---|---|---|
| 1 / 1 | 1.56 / 1.56 | 0 → 0 | constant | 2432 / 2432 | 1.906 / 1.906 |
| 1 / 1 | 1.62 / 1.62 | −200 → −200 | constant | 2248 / 2248 | 1.986 / 1.986 |
| 1 / 1 | 1.62 / 1.62 | 0 → −200 | step | 2219 / 2219 | 1.973 / 1.973 |
| .90 / .90 | 1.62 / 1.62 | 0 → −100 | linear | 2226 / 2184 | 2.026 / 2.026 |
| 1 / .75 | 1.50 / 1.50 | −100 → −100 | constant | 2202 / 2202 | 1.779 / 2.107 |
| 1 / .70 | 1.62 / 1.62 | 0 → 0 | constant | 2213 / 2213 | 1.881 / 2.318 |
| .82662 / .82662 | 1.62 / 1.50 | 0 → 0 | constant | 2210 / 2210 | 2.089 / 1.934 |

With both original charts no constant offset on this grid passes. The best maximum error is 48 N. Linear drift still leaves at least 65 N. An early shift plus longer relaxed lengths can pass. At 1.56 m, an early −200 N shift gives 2232 N, just outside the E screen. The unshifted .82662 pair at 1.56 m reproduces 2210 N conditionally. End force mainly constrains the sum of the series extensions. Different splits and cuts give nearly the same sag and cell reading. The log cannot say which sleeve is stiffer or distinguish conditioning from an instrument shift. These examples motivate sensitivity cases without assigning either sleeve a new material law.

## One evolving mechanical system

[Start state](../fem/pumping/model.py) · [Leg and line kernel](../fem/bounce/step.cpp) · [Integration and measurements](../fem/pumping/run.py)

Use the [3.1b](FEM3.1b.md) intact mesh, velocity Verlet, vertical force pair and continuously available unilateral Euclidean leash. Start each train in occupied equilibrium with zero velocities. Each branch begins relaxed at its current positive strain. Prior cycling is unknown, so this initial internal state is conditional. Subsequently positions, velocities, relaxing strains and their previous targets advance together through every block. The backup, ring and walker remain in the same solve. Neither a static reshape nor a velocity assignment occurs at release.

The massless leg starts with reach L = 1.08 m. For gap y = zCOM − zring take compression x = max(0,L − y), k = 9000 N/m, F₀ = min(kx,2600 N) and U₀ = F₀(x − F₀/(2k)). Set the initial gap to L − mg/k = 0.99934 m. Apply the upward foot force to the walker and its opposite to the ring. Below the plateau this is the inherited spring. Above it the energy grows linearly. Ordinary opening and recontact pass through zero compression with zero stored energy and no impulsive loss.

Start shortening at 0.1 s. Use a smooth cubic S(u) = 3u² − 2u³ on a clamped unit interval for a 0.55 s stroke. Hold, extend by the same amount half a period after shortening began and repeat. Test periods of 3.2, 3.3 and 3.4 s with strokes of 0.25, 0.35, 0.45 and 0.55 m. The imposed reach spans 0.53–1.08 m and speed peaks at 1.5 m/s. With active power F dL/dt, each positive and negative work magnitude is bounded by 2600 times stroke, at most 1430 J per cycle. These are engineering trial bounds, with no inference about athletic capacity or metabolic cost.

**Missed footing.** Start withdrawing support at time tₛ. Over 10 ms let the supported fraction b = 1 − S((t − tₛ)/0.010) fall to zero, with F = bF₀ and Uleg = bU₀. Treat −U₀ db/dt as absorbed energy in the disengaging leg. This idealizes progressive loss of contact under load and explicitly accounts for any remaining spring energy. It is an assumed loss mechanism. It vanishes when already clear. Afterward the feet miss permanently and the reach command is mechanically inactive. While both foot and leash are unloaded, only gravity and optional air act on the COM. Leash loading can start before the COM apex. In B475 ascent the ring overtakes the ascending walker, the leash engages 121 ms after slip begins and the broad anchor crest arrives 2.172 s after slip. The COM gains another 1.34 m from slip onset, including the effect of the leash.

### Work and timing

[Motion at 20 ms](../fem/results33c/motion.csv) · [Contact changes at integration rate](../fem/results33c/transitions.csv) · [Complete interval ledger](../fem/results33c/cycles.csv)

B475 ascent on the conditional curve starts at −829.10 J with gravity referred to support A. The first six rows run from command period boundaries to the next boundary or slip. Pumping work through slip is +1552 J. Mechanical energy increases by 779 J. The first arrest interval ends at the broad crest and subsequent intervals follow actual crest times. Signs on negative work denote absorption. Loss includes relaxation, air and slip.

| Interval ending s | Positive / negative J | Loss J | End mechanical J | COM range m | A envelope kN |
|---|---|---:|---:|---:|---|
| 3.300 | 299 / −240 | 6.6 | −777 | 1.11 | 2.08–2.40 |
| 6.600 | 353 / −189 | 37.1 | −650 | 2.01 | 1.97–2.57 |
| 9.900 | 401 / −150 | 90.0 | −489 | 2.77 | 1.84–2.74 |
| 13.200 | 439 / −121 | 155.1 | −326 | 3.58 | 1.76–2.89 |
| 16.500 | 466 / −100 | 221.7 | −182 | 4.21 | 1.67–3.01 |
| 19.468 | 482 / −87 | 262.6 | −50 | 4.68 | 1.61–3.10 |

The last pumping interval reaches 4.55 m/s upward at the walker and 4.43 at the ring. Each assembly extends 0.164–0.889 m over that interval. Peak foot load reaches 1.50 kN. From slip through the first broad peak 1466 J is lost, including 36 J at disengagement. Subsequent crest-to-crest losses are 305, 191 and 127 J. A 4–20 ms withdrawal sweep gives 31–52 J of slip loss and peaks within 7 N of the 10 ms case.

**Actuation phase.** After three identical strokes, advance or delay the next command and all subsequent commands by 0.4 s during the extended hold. Keep 3.3 s spacing thereafter and a 0.35 m stroke. In cycle four, extension midpoint relative to the COM bottom is −400 / −108 / +203 ms for advanced / unchanged / delayed timing. Relative to the ring bottom it is −409 / −178 / +72 ms. Net input is 207 / 318 / 288 J. By cycle six the delayed drive supplies 428 J versus 395 J unchanged. Motion adjusts to the input. With unchanged onset but 3.2 / 3.3 / 3.4 s periods the tenth cycle supplies 128 / 390 / 545 J. The shorter drive leads the COM bottom by 608 ms and its envelope is shrinking.

**Repeated contact.** The selected fits stay supported until withdrawal. In a separate 0.55 m, 3.3 s trial the foot opens at 20.332 and 23.628 s and lands at 20.740 and 24.126 s before slip at 26.400 s. Halving the step changes each event by under 0.7 ms. Initial leash engagement is at 26.630 s and total signed drive work is 5379 J. Some of the strongest ten-cycle trials also load the leash while pumping. The experimental record alone cannot establish that the feet left the line.

## Forecasting the five candidate falls

[Selection code](../fem/pumping/fit.py) · [Search](../fem/results33c/search.csv) · [Chosen trains](../fem/results33c/selected.csv) · [Successive highs and lows](../fem/results33c/growth.csv) · [Pulse and waveform errors](../fem/results33c/forecasts.csv)

Keep the original chart and the conditional .82662 force scaling separate. Both use a 1.56 m effective length, the 1460 N setting, rubber K = 4400 N at 80 ms, web K = 120 kN at 1 ms and the 3.3b still-air baseline. The rubber coefficient came from the earlier C decay study. This limits independence on C. No arrest or rebound enters the new drive selection. As a sensitivity, repeat selection for the original chart with −200 N applied only to displayed force after recording A. That extreme shift approximates the static levels. It was chosen to probe instrument uncertainty and is unverified.

Use the 3.3b cell sum at A. Average over each millisecond and apply the same centred 41 ms box. The exports retain their individual sample clocks. Fit through indices B395, B2712, B3745, C773 and E775 respectively. This includes 6, 6, 7, 4 and 7 high points and all intervening minima. B starts on an incomplete crest. Leave the following trough, catch and rebound out. Labels and the decision about which cycle ends in a fall come from retrospective inspection. This exercise cannot predict whether a fall occurs.

For each of 24 ten-cycle simulations, locate maxima within 780 ms of each extension midpoint. Try skipping zero through three initial crests where the available train permits. The first observed oscillation can already contain substantial energy. Register time once at the last fitted crest. Preserve the clock rate. Minimize the root mean square of three errors in N, weighted equally.

1. Waveform RMS at measured times through the last fitted crest.
2. RMS of all corresponding high and low errors.
3. RMS of errors in successive changes in highs and successive changes in lows.

For example B475 grows from 2.49 to 3.23 kN with interposed lows falling from 2.00 to 1.55 kN. The conditional fit grows from 2.40 to 3.10 with lows from 1.97 to 1.61. It smooths over the initial repeated 2.49 kN crest. Mean pre-fall waveform RMS is 229 N with the original chart, 64 N with the shift and 86 N with scaling.

Take two release clocks from the simulated train in the next 2 s, maximum upward COM speed and maximum COM height. Round to the nearest 2 ms. Rerun from occupied equilibrium to 14 s beyond slip. All stored 1 ms fields through slip agree exactly with the corresponding unbroken train. In the conditional B475 run the two choices give ring heights −4.33 and −1.41 m and foot loads 733 and 174 N at slip onset. The earlier sensitivity 350 ms before the speed maximum gives only 2.79 kN at arrest. No phase is selected using the arrest data.

| Event | Conditional period s / stroke m | Ascent speed m/s | Recorded peak / rebound kN | Ascent peak / rebound | Upper peak / rebound |
|---|---|---:|---|---|---|
| B475 | 3.3 / .35 | 4.55 | 3.76 / 3.26 | 3.20 / 2.99 | 3.56 / 3.25 |
| B2787 | 3.3 / .45 | 5.84 | 3.69 / 3.13 | 3.39 / 3.13 | 3.76 / 3.41 |
| B3822 | 3.3 / .35 | 4.91 | 3.71 / 3.10 | 3.25 / 3.03 | 3.61 / 3.30 |
| C861 | 3.2 / .35 | 3.74 | 3.12 / 2.68 | 3.08 / 2.91 | 3.41 / 3.14 |
| E847 | 3.2 / .45 | 4.66 | 3.61 / 2.86 | 3.21 / 3.01 | 3.54 / 3.24 |

Search for the broad arrest crest 0.9–3.0 s after slip, then for rebounds 2.6–4.0 s after each crest. Use the previous connected half-excess width over 2210 N. The forecast RMS covers the next eight seconds from the last fitted crest without adjustment. For comparison with [3.3b](../fem/results33b/differences.csv) also score after registering the arrest crest, from −1.5 to +4.2 s. The latter discards timing error. The earlier initial-state examples have no forecast clock. Values below are means across events in N. MAE denotes mean absolute error.

| Model | Arrest MAE | Rebound MAE | Forecast RMS | Peak-aligned RMS |
|---|---:|---:|---:|---:|
| Chart, ascent | 133 | 364 | 511 | 296 |
| Chart, upper | 374 | 639 | 370 | 354 |
| Chart −200 N, ascent | 239 | 196 | 486 | 207 |
| Chart −200 N, upper | 169 | 428 | 319 | 274 |
| Conditional, ascent | 352 | 144 | 319 | 184 |
| Conditional, upper | 146 | 264 | 301 | 169 |
| 3.3b damped entry at 3 m/s | 544 | 771 | — | 327 |
| 3.3b 50 kg shape at 5 m/s | 153 | 398 | — | 216 |
| 3.3b air, 30 kg shape at 5 m/s | 159 | 366 | — | 200 |

Upper-turn release in the conditional model has only −1 N average signed arrest error. The 146 N absolute error exposes cancellation. C861 peaks 287 N high and B475 peaks 201 N low. On B475 the half-excess width is .885 s versus .779 observed and the next crest follows by 3.375 s versus 3.556. C861's shoulder remains poorly reproduced. Three events come from B, so the five scores are correlated.

## Where the air loss occurs

[Drag integration](../fem/pumping/air.py) · [Component totals](../fem/results33c/air.csv) · [Spatial samples](../fem/results33c/spatial.csv)

Retain vertical still-air drag with density 1.2 kg/m³, effective walker area 0.6 m², and 0.03 m effective width on each loose path, the tied centre counted once and each combined end once. Half the interval area goes to each neighboring node. Apply the exact update v′ = v/(1 + c|v|Δt/m), c = ρCᴅA/2, in half-steps around each 2 ms block. Charge the exact kinetic decrement at a shared node in proportion to each component's contribution to c. This avoids applying sequential independent drags at common nodes. Speed thresholds and RMS use incoming vertical speed at each half-step.

![Spatial variation of speed and air losses after release](../fem/results33c/air.png)

B475 conditional ascent, whole 33.468 s run. The fall column covers the first 3 s from slip to capture the broad pulse. This window is fixed for spatial comparisons and differs from the crest-based work intervals.

| Component | Effective area m² | Total J | Fall J | From speeds >10 m/s J | Peak speed m/s |
|---|---:|---:|---:|---:|---:|
| Walker | .600 | 265 | 62 | 0 | 5.57 |
| Outer main | 1.246 | 635 | 545 | 407 | 27.83 |
| Outer backup | 1.278 | 511 | 414 | 329 | 27.83 |
| Sleeved trickzone | .150 | 197 | 153 | 132 | 28.85 |
| Two bungee ends together | .094 | 1.2 | 1.2 | 0 | 6.90 |

The dense central motion and adjacent outer spans dominate the brief high-speed contribution. The walker accounts for only 16% of total air loss here but 42% on upper release. Still-air power scales with the cube of speed. A single representative body speed misses the local response. Refining the mesh retains the concentration. The >10 m/s attribution rises from 868 to 889 J between n = 8 and 32 at 5 µs. Halving the split interval at n = 8 and 10 µs changes total air loss from 1609 to 1611 J.

Nominal webbing area and effective CᴅA need separate interpretation. The baseline counts 2.674 m² effective exposed web including the centre. Setting effective width to 2/(4.05 × cut + 5) = .02244 m, also applied to the ends, gives 2 m² on the webs with unit drag coefficient and the tied centre counted once. Air loss falls to 1536 J and the peak rises to 3.220 kN. Keeping baseline width but exposing 25% of outer backup area gives 1513 J and 3.234 kN. Neither scenario identifies the orientation, wake shielding, flutter or local wind field.

### Same command, different losses

Hold the B475 conditional ascent drive and 19.468 s slip clock fixed. Changed losses affect pumping itself. Even the elastic control includes the specified disengagement loss. Only the branch and drag terms are switched.

| Case | Slip speed m/s | Active J | Rubber / web / air J | Peak / rebound kN |
|---|---:|---:|---|---|
| Elastic | 6.65 | 1782 | 0 / 0 / 0 | 4.36 / 4.05 |
| Relaxation only | 5.17 | 1651 | 1911 / 682 / 0 | 3.45 / 3.27 |
| Air only | 5.70 | 1682 | 0 / 0 / 2492 | 3.42 / 3.25 |
| Both | 4.55 | 1552 | 1200 / 32 / 1609 | 3.20 / 2.99 |

The mechanisms change one another's excitation. Removing drag greatly increases web relaxation work. A locally fitted decay coefficient cannot simply absorb both effects during a fall.

## Numerical verification

[Full-rate extrema and balances](../fem/results33c/energy.csv) · [Independent output audit](../fem/pumping/compare.py) · [Regression tests](../fem/test_pumping.py)

At every microstep retain the [3.3a](FEM3.3a.md) and [3.3a.1](FEM3.3a.1.md) fixed-support checks used in 3.3b. With E including line and walker kinetic and gravitational terms, all path elastic and relaxation energy, leash and leg storage, compute

    R = E − Einitial − ∫F dL + Drubber + Dweb + Dair + Dslip.

Integrate powers by trapezoids. Include initial momentum, gravity on every mass, guide reactions, support reactions including terminal weights and exact drag impulses. No structural work occurs. A natural foot transition has zero work discontinuity. The reducer checks nondecreasing losses, component allocation, force termination and independently reconstructs R at output times. The stationary and moving passive limits, capped primitive, active work versus reach increments and block restart through slip are also tested.

All 71 named histories pass 2.5 J and 0.001 N s per component. Some scenarios share identical mechanical trajectories. Worst absolute error is 1.384 J on the elastic control and worst momentum discrepancy is below 1.8 × 10⁻⁸ N s. Limiters stay slack. The elastic case reaches 30.2 kN locally in webbing, far outside the loading data on the inherited terminal tangent continuation. It illustrates numerical behavior only.

Re-equilibrate the same 20.77413 m cut on each mesh. Keep drag split at 2 ms, the whole drive, release clock and end time fixed. The first three rows isolate timestep. Compare n = 8, 16, 32 at 5 µs separately.

| n | Step µs | Max abs R J | Air J | Raw A minimum kN | 41 ms arrest / rebound kN |
|---|---:|---:|---:|---:|---|
| 8 | 10 | .001158 | 1609 | 1.017 | 3.201 / 2.995 |
| 8 | 5 | .000250 | 1611 | 1.017 | 3.193 / 2.996 |
| 8 | 2.5 | .000062 | 1611 | 1.017 | 3.192 / 2.997 |
| 16 | 5 | .001039 | 1619 | .855 | 3.202 / 2.996 |
| 32 | 5 | .003035 | 1630 | .269 | 3.193 / 2.997 |

The broad peak varies by about 10 N, much less than the release-phase effect. Raw unloading, local stresses and even the precise timing of the filtered maximum are less robust. These calculations do not establish peak local loads or clearance for design.

## Reproduction

Run from the repository root with [Python dependencies](../fem/requirements.txt), Pillow supplied with Matplotlib and g++ with C++17. Allow about 0.5 GiB for ignored histories. The earlier committed differences table supplies the 3.3b comparisons. The full historical test suite also needs the earlier installation and simulation archives.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem33cmpl
python3 -m fem.pumping.static
python3 -m fem.pumping.run train --jobs 6
python3 -m fem.pumping.run falls --jobs 6
python3 -m fem.pumping.compare
python3 -m fem.pumping.figures
python3 -m fem.pumping.movie
python3 -B -m unittest -v fem.test_pumping
python3 -B -m unittest discover -v
```

[Run definitions](../fem/pumping/run.py) allow named subsets, e.g. `python3 -m fem.pumping.run falls B475_scaled_ascent` after training. Reduction expects the full set. Files in `fem/results33c/runs` contain JSON metadata, transitions and per-node diagnostics, 1 ms cell means and end-of-bin states in SI. Representative movie frames use 40 ms spacing from time zero. In the cycle table pumping intervals follow the command, the last can truncate at slip, and the final decay interval can truncate at run end. A/B lengths there are extensions above 1.56 m. Negative lag means extension midpoint precedes the bottom. Cell envelopes use the 41 ms box. The energy table carries raw extrema and defaults to n = 8, step 10 µs, baseline air and both branches where options are blank. The 10 new tests and 81 existing tests passed locally.

## Independent assessment and next measurements

Continuous pumping improves the physical basis of the release state. It supplies the velocity field, stored energy and relaxation history without assigning them from an arrest peak. Its predictive gain over the better early-release examples is modest for arrest magnitude. The conditional upper-turn model improves mean peak-aligned RMS from 200 to 169 N relative to the 3.3b air example, yet its unadjusted forecast RMS is 301 N. The shifted chart follows the pumping data most closely and still overpredicts every upper-turn rebound. These data support a family of candidate histories. They do not establish a unique release mechanism or transferable loss law.

Measure synchronized COM, feet and ring motion first. The two release clocks change B475 by 358 N on the conditional curve, and a still earlier miss changes it further. Record native instrument timestamps, zero checks bracketing the session, both identified assembly lengths, sag and cyclic loops at session temperature. Those observations can separate the static alternatives that currently change both the inferred drive and predicted force. Next track local motion and orientation of the centre and backup together with wind, then repeat passive decays across amplitudes. Keep these uncertainties explicit before transferring any assumptions to a moving support.
