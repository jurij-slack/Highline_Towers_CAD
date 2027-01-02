# FEM 3.3b — What the 50 m tree rig validates

**The settled force, period and decay are reproducible features. The two proposed static tensions are inconsistent with the original B_4_56 loading chart in this installation.** A 1.46 kN setting gives 2.432 kN with 74 kg at midspan. Fitting only the loaded 2.21 kN with the same chart leaves 0.190 kN unloaded. Until the installed lengths and loading history are measured, I would carry both the original chart and a conditioned-rubber sensitivity case forward.

**The existing elastic dynamics hardly decay.** On the two clearest tails I find 3.312 and 3.298 s and amplitude losses of 12.29% and 9.58% per cycle. A relaxation fit to the first tail loses too much on the second. Still-air drag can account for part of the loss. Neither the material loss nor the wind is separately identifiable here.

**The 3.76 kN maximum is a recorded sample.** An early release gives a broad 3.72 kN peak but misses the preceding unloading, rebound timing and rebound force. The same records admit many combinations of release state and losses. These are exploratory force histories, unsuitable for specifying capacity, clearance, fatigue life or a design load.

[Original logs and plots](../data/50mRigwith4_56bungees/) · [Importer](../fem/validation/records.py) · [Event catalogue](../fem/results33b/events.csv) · [Rig](../fem/validation/rig.py) · [Simulations](../fem/validation/run.py) · [Reproduction](#reproduction)

## What the instrument recorded

I matched all five CSVs to the same-stem PNGs by header clock, envelope and extrema. Each has 15 header lines, ABS kN, zero shift, Speed=10 and one force per remaining line, including an unterminated final sample. Values are on a 10 N grid. There are no per-sample timestamps. I transcribed the final tick of each graph and checked the quarter ticks, including 47.9 s in B, 55.8 s in C and 48.8 s in E. Use tᵢ = i D/(N−1) within each log. The implied rates differ by much more than rounding a second. Speed=10 cannot be read as 10 exported samples/s given these plots. Header clock spacings also sometimes fall short of the preceding plot duration. Keep each recording separate.

| ID and clock | N | D s | Implied Hz | Range kN | Candidate catch indices |
|---|---:|---:|---:|---:|---|
| A 12:02:32 | 6368 | 256 | 24.871 | 1.39–3.54 | 5487, 5651 |
| B 12:05:53 | 4590 | 192 | 23.901 | 1.23–3.76 | 475, 1203, 2787, 3822 |
| C 12:09:41 | 5414 | 223 | 24.274 | 1.55–3.12 | 861 |
| D 12:14:01 | 5964 | 255 | 23.384 | 1.23–3.45 | 725, 1746, 4248 |
| E 12:17:23 | 4591 | 195 | 23.538 | 1.19–3.61 | 847 |

[Per-file statistics](../fem/results33b/records.csv). The [overview](../fem/results33b/recordings.png) uses zero-based samples after the header. Orange bands mark probable pumping from visually increasing envelopes. Green spans start at a possible catch and include the transient discarded before fitting. Only part of a log need be in either class.

![All five records, candidate catches and decay windows](../fem/results33b/recordings.png)

* **A** starts with a median 1.53 kN over samples 0–249. Samples 1000–1449 have median 1.46 and 5th–95th percentiles 1.445–1.47 kN before a sustained rise around 1800. Walking, partial support or retensioning could contribute. Dynamic minima below this plateau do not measure installed pretension. Two late high peaks are separated by just two cycles.
* **B** has repeated builds, the largest sample at 19.87 s and a short decay before renewed activity. B1203 is a weaker candidate because growth resumes almost immediately. Longer usable tails follow 2787 and 3822.
* **C** has a secondary shoulder before 861, then the longest clean ring-down. The abrupt collapse just after 3366 and later disturbances make a single exponential over the second group questionable. The last 500 samples give median 2.21 kN and 5th–95th percentiles 2.20–2.23.
* **D** has three strong candidate transitions interleaved with renewed pumping and a more gradual central crest. The final group around 5241 also changes abruptly but has little evidence for the same catch shape.
* **E** has a clean first tail followed by renewed pumping. Its absolute minimum precedes a different abrupt transition around 2376. The last 500 samples give median 2.20 kN and 5th–95th percentiles 2.18–2.23. The two quiet tails support a loaded level near 2.21 kN. Neither posture nor midpoint occupancy is observed.

For a reproducible candidate screen use local maxima at least 53 samples apart with prominence ≥65 N. Require F ≥ 3.10 kN, F greater than the previous peak, a preceding trough ≤1.61 kN and a drop of ≥0.40 kN to the next peak. These descriptive thresholds select high, isolated crests. They can miss smaller or repeated catches and admit active strokes. All event labels remain provisional. The supplied benchmark JSON and decay illustration are cross-checks only. The importer and fits use neither. The independent screen adds B1203 to the ten highlighted crests.

## Decay observations

For successive peaks pᵢ and pᵢ₊₁ take Aᵢ = (F[pᵢ] − min F[pᵢ:pᵢ₊₁])/2. Use complete rebound cycles after the selected crest. Drop the first rebound amplitude to reduce mixing with arrest. Fit log Aᵢ = b − δi by least squares. Fractional amplitude loss is 1 − exp(−δ). Period is the mean interval between all selected rebound peaks, including the first. [Cycle samples](../fem/results33b/envelope.csv) and [fits and window sensitivities](../fem/results33b/decay.csv) retain the boundaries. The selected windows stop before clear growth, motion changes or the record end.

| Log and crest | First fitted to bounding peak | Amplitudes | Period s | δ | Loss % |
|---|---|---:|---:|---:|---:|
| A5651 | 5814–6219 | 5 | 3.263 | .1004 | 9.55 |
| B2787 | 2954–3278 | 4 | 3.397 | .1377 | 12.86 |
| B3822 | 3989–4471 | 6 | 3.365 | .1430 | 13.32 |
| C861 | 1021–2145 | 14 | 3.312 | .1312 | 12.29 |
| D725 | 889–1201 | 4 | 3.387 | .1238 | 11.64 |
| D1746 | 1906–2455 | 7 | 3.373 | .1101 | 10.43 |
| D4248 | 4409–4874 | 6 | 3.329 | .1099 | 10.41 |
| E847 | 1006–1780 | 10 | 3.298 | .1007 | 9.58 |

C and E have within-window period standard deviations of 0.105 and 0.052 s. If the samples were uniformly 25 Hz instead, those periods would be 3.216 and 3.105 s. This illustrates clock sensitivity. Missing samples, jitter, device filtering and absolute calibration are unknown. Counting cycles avoids the clock scale in δ. The supplied illustration's approximately 3.31 and 3.29 s are consistent within the choice of included intervals.

Including rebound one moves C and E to .1376 and .1090. Omitting the last amplitude instead gives .1312 and .1011. C's last fitted half-range is only 50 N, five display increments. Early and late fits give .128/.138 in C and .117/.102 in E. The larger E tail decays more slowly, yet B's still larger initial amplitudes decay faster. This sample gives no robust monotone amplitude law. Residual input, posture, the ring and redistribution into other modes can all change the measured envelope. Windows in the same file are correlated.

## Reconstructing the installation

[Static sweep](../fem/results33b/static.csv) · [Inverse calculations](../fem/validation/static.py) · [Chain equilibrium](../fem/rig.py) · [Bungee measurements](../materials/bungee_measurements_v1.json)

Use fixed, level points 50 m apart, a vertical guide at the material midpoint, equal sides and gravity 9.81 m/s². Take the measured prestretched **B_4_56** run on each side, already two parallel 4/28 units, with 1.56 m rest length. Use the existing piecewise linear interpolation and imposed origin. Retain the [FEM 3.1](FEM3.1.md) two 4 m limiter proxies, 2.88 kg per assembly as a mass proxy, separate external limiter mass, 431 g junctions and 58 g ring. The Dyneemite Pro outer mains and independent backups have equal side cuts with 2.5% extra backup inventory. The common-node centre retains the 5 m Half-Marathon main, 5 m Dyneemite Pro backup and both sleeves, 0.870 kg in total. Hardware length, tree compliance, anchor height difference and off-centre position are unmeasured and omitted.

Solve the inverse unloaded problem before fitting the ring. Lock the cut, add the ring, then add 74 kg. For the inverse loaded alternative solve directly for the cut giving 2210 N. The 200 N input in that fixed-cut solve is only a starting estimate. Below, lengths are metres per side except sag, and the empty state includes the ring. Bungee length and extension are along the assembly.

| Case | Main / backup cuts | Empty / loaded kN | Bungee length | Extension | Midpoint sag |
|---|---|---|---|---|---|
| Chart, set empty | 20.806 / 21.327 | 1.460 / 2.432 | 1.647 / 1.906 | .087 / .346 | .171 / 3.891 |
| Chart, fit loaded | 20.974 / 21.498 | .190 / 2.210 | 1.572 / 1.810 | .012 / .250 | 1.342 / 4.294 |
| Scaled chart, fit both | 20.774 / 21.293 | 1.460 / 2.210 | 1.679 / 2.011 | .119 / .451 | .171 / 4.296 |

The last row multiplies only the rubber chart forces by **0.82662**, re-solving the empty cut for each trial multiplier. This is a conditional sensitivity model for a different effective loading curve. The database is unchanged. The two loaded fits predict almost identical sag but differ by 201 mm of loaded bungee length per end. Installed end lengths and a verified empty reading would discriminate sharply. Two force levels can determine two unknowns in this restricted family. They cannot separate prior cycling, creep, effective rest length, inventory, displacement of the trees and instrument offset.

On the original curve 73–75 kg gives 2.421–2.443 kN loaded. Setting 1.39–1.53 kN empty gives 2.422–2.442 kN. Changing each cut by ±10 mm changes empty force by about ∓98 N and loaded by ∓14 N. Varying end mass from 2 to 3.5 kg spans only 3 N loaded. Changing backup excess to 1.5–4% spans under 1 N. None explains the discrepancy individually. With the scaled curve the walker range gives 2.199–2.221 kN and 4.259–4.333 m sag. These are one-at-a-time scenarios, without statistical coverage.

## Motion and physical losses

Use the [FEM 3.1b](FEM3.1b.md) intact line, unilateral leash and Verlet kernel with the fixed tree inventory. The optional fixed-rig constructor bypasses the tower archive. At the instrument use **cell_A_N**, the sum of physical tensions in the first rubber, internal and external intervals sharing a tangent. Neither limiter engages here. The terminal half-mass weight contributes to support reaction and momentum, outside the inline force. A and B are symmetric in the installation. Choosing A for the instrument does not require knowing which tree carried it.

For comparison integrate the computed force into 1 ms means, then use a centred 41 ms box, roughly one exported sample, as an explicit bandwidth assumption. Keep the unfiltered microstep extrema too. There is no identified instrument transfer function. Experimental samples receive no further filtering. The [pulse table](../fem/results33b/pulses.csv) also gives 1 and 101 ms peaks and the spread across integer millisecond phases of a 41 ms sampler.

### Free decay

Start below the midpoint on an extended 1.25 m leash with EA 50 kN and harness 50 mm below the COM. Use the existing controlled equilibrium solve at the fixed cut to raise the cell tension by 100, 300, 500 or 650 N over loaded equilibrium. Extend the leash to carry the corresponding equivalent point load less ring weight. Release from rest with the actual mass and relaxed branches. Only the walker starts out of force balance. This idealizes the lower turning point of a hanging rebound. A standing person with leg compliance could give a different period. No arrest history, residual waves or hidden sensor delay are fitted.

First run the conservative laws. With 300 N excess the original installation gives 3.235 s, the loaded-only fit 3.141 s and the scaled curve 3.362 s. All three have |δ| below .0002. A small negative apparent decrement can arise from changing wave phase in a conservative system. The scaled curve is used for the damping study because it reproduces both proposed static levels. Compare the first two alternatives at the same added relaxation in [models.csv](../fem/results33b/models.csv). The original chart then gives 3.204 s and δ ≈ .098 over eight cycles.

Use the existing parallel relaxation branch on each selected interval. Its reference strain z follows ż = ([ε]₊ − z)/τ. With x = [ε − z]₊, the added tension, energy and dissipated power are Kx, L₀Kx²/2 and L₀Kx²/τ. This branch also stiffens loading. K is in N per unit strain. The [parameter sweep](../fem/results33b/models.csv) uses the first seven complete amplitudes for a common comparison.

| Model on scaled curve | K rubber N | τ ms | δ over seven amplitudes |
|---|---:|---:|---:|
| Elastic | 0 | — | −.00017 |
| Webbing only, K 120 kN at 1 ms | 0 | — | −.00016 |
| Prior rubber only / both | 700 | 80 | .01866 / .01869 |
| Rubber | 2000 / 4000 / 8000 | 80 | .0535 / .1068 / .2132 |
| Rubber, constant Kτ | 9600 / 4800 / 2400 | 40 / 80 / 160 | .1312 / .1281 / .1186 |
| Body drag only | 0 | — | .0118 |
| Body and line drag / double area | 0 | — | .0240 / .0447 |
| Body and line drag plus rubber | 4800 | 80 | .1457 |

**Air and wind.** The inherited solver has no aerodynamic term. The [separate still-air experiment](../fem/validation/drag.py) assumes ρ = 1.2 kg/m³, effective CᴅA = 0.6 m² on the walker and Cᴅ times width = 0.03 m on each exposed rest metre. Count each outer web independently, one centre and one assembly per end. Lump area at adjacent nodes by halves. Apply vertical force −c|v|v with c = ρCᴅA/2. For each half of a 2 ms split step use v′ = v/(1 + c|v|Δt/m) around the unmodified dynamics. Count the exact momentum change and kinetic energy loss of each drag update. Halving the split step changes the drag-only decrement by less than 2 × 10⁻⁸. This proxy ignores wind, shielding, flutter, orientation and horizontal drag. Ambient wind could also do work on the system. The records contain no wind measurement.

At 300 N excess the assumed air term alone removes 39.0 J in 26 s and about 2.37% of amplitude per cycle. At 500 N excess its δ rises to .0363. In contrast, the 4800 N relaxation-only values for 100, 300, 500 and 650 N excess are .130, .128, .126 and .124 over seven cycles. These competing trends matter when extrapolating to catches.

### Calibration and independent checks

Use C alone to choose K by smallest absolute decrement error on 14 amplitudes at τ = 80 ms. The [local grid](../fem/results33b/calibration.csv) brackets the optimum in 200 N increments. The model starts at the second measured rebound, with 300 N excess giving 283 N half-range versus 275 N observed. No force offset, time stretch or later realignment is applied. E uses a new initial amplitude, 500 N excess giving 451 N versus 470 N, with the same damping. The other logs use the nearest of these amplitude groups and the 650 N case for B. These are conditional checks given the starting amplitude. The 2.21 kN static target is shared.

![Measured and simulated traces and envelopes, C and E](../fem/results33b/decays.png)

| Window | Measured δ | Model δ | Envelope RMS N | Force history RMS N |
|---|---:|---:|---:|---:|
| C, rubber 4800 N | .1312 | .1324 | 10 | 46 |
| C, drag plus 4400 N | .1312 | .1334 | 6 | 45 |
| E, rubber 4800 N | .1007 | .1290 | 28 | 60 |
| E, drag plus 4400 N | .1007 | .1415 | 46 | 64 |
| A5651, rubber 4800 N | .1004 | .1209 | 28 | 104 |
| B3822, rubber 4800 N | .1430 | .1218 | 25 | 76 |
| D4248, rubber 4800 N | .1099 | .1239 | 15 | 33 |

[All comparisons](../fem/results33b/validation.csv) use the common number of complete cycles, ending the history at the earlier bounding peak. The original and scaled elastic controls on E give 311 and 197 N history RMS over ten amplitudes. The fitted C simulation averages 3.339 s over 15 cycles and E 3.335 s over 11. The relaxation fit improves the held-out history substantially but underestimates remaining amplitude. Adding air improves C's envelope while worsening E. K and τ trade against each other, and assigning losses to the rubber alone conflates several mechanisms. Webbing loss is nearly invisible in slow motion yet can suppress fast waves during a fall.

## Freestyle releases

Two families probe the missing kinematics. Both retain the nominal walker, 1.25 m leash and the original vertical guide. Instantaneous separation ignores subsequent foot contact. The ring can cross the projected body and the leash can load in either orientation.

1. **Entry** follows 3.1b from a stationary unloaded line with downward speeds 3, 5 and 7 m/s, a 9 kN/m leg, 0.95 m reach and an 80 mm extension from 1.00 to 1.45 s. The elastic original chart produces broad arrest peaks of 4.67–5.34 kN. Even with the scaled curve and 4800 N rubber branch they reach 4.12–4.58 kN. A 1 m/s damped control never takes off in 17 s and is excluded from catch comparisons.
2. **Early release** starts directly at loss of support during ascent. Use static shapes under equivalent 10, 30 and 50 kg midpoint loads plus ring, giving initial sags 0.98, 2.27 and 3.31 m. These masses parameterize shape only. Give all line nodes the equilibrium shape derivative with respect to load, computed by ±0.01 kg differences and normalized to 1, 3 or 5 m/s upward at the ring. Start the COM 0.95 m above the ring with the same vertical speed. The initial leash is slack. The sudden removal of support can excite strong waves. These are plausible trial states, with no measured prehistory. The default here includes the earlier 120 kN web branch as well as 4800 N rubber. The still-air release grid uses 4200 N, near the short-window fit, with a 4400 N check at the strongest comparison.

The early-release speed grid corresponds to 0.05–1.27 m of ballistic rise if unconstrained. For the representative 50 kg shape at 5 m/s, changing mass from 73 to 75 kg gives 3.635–3.683 kN. Leash lengths 1.20 and 1.30 m give 3.656 and 3.654 kN. Reducing the initial COM gap to 0.45 m gives 3.571 kN. Removing web relaxation gives 3.764 kN and retaining the original chart instead of scaling gives 4.232 kN. This local comparison does not fix leash length or posture.

![Peak-aligned measured and modelled pulses, rebounds and later oscillations](../fem/results33b/catches.png)

For each log use the trough between the preceding crest and selected crest, the connected pulse above half the excess over 2.21 kN, then the trough and next crest. For early release the preceding trough search starts at release. The simulated peak search is 1.2–2.8 s after early release or 3.8–5.6 s after entry, with successive crests sought 2.6–4.0 s later. These identify broad arrest pulses, distinct from first leash engagement. [Signed differences](../fem/results33b/differences.csv) are model minus data. Waveform RMS uses experimental samples from −1.5 to +4.2 s around the aligned peak.

| Case | Pre kN | Peak kN | Width s | Post kN | Rebound kN | To rebound s |
|---|---:|---:|---:|---:|---:|---:|
| B475 | 1.29 | 3.76 | .779 | 1.36 | 3.26 | 3.556 |
| C861 | 1.60 | 3.12 | .906 | 1.68 | 2.68 | 3.213 |
| E847 | 1.21 | 3.61 | .787 | 1.42 | 2.86 | 3.356 |
| Entry 3 m/s, damped | 1.44 | 4.12 | .795 | 1.38 | 3.78 | 3.445 |
| Early 50 kg shape, 5 m/s | 1.35 | 3.66 | .825 | 1.47 | 3.40 | 3.400 |
| Air, 30 kg shape, 5 m/s, K 4400 | 1.44 | 3.72 | .863 | 1.46 | 3.37 | 3.388 |
| Air, 50 kg shape, 1 m/s, K 4200 | 1.46 | 3.10 | .945 | 1.63 | 2.93 | 3.363 |

**Compatibility depends on the observable.** The 10 kg shape without air exceeds 3.90 kN throughout. The 30–50 kg shapes at 1–5 m/s with air span 3.10–3.72 kN, encompassing much of the observed range. Without air the 50 kg shape spans 3.19–3.66 kN and the 30 kg shape at 1–3 m/s gives 3.56–3.70 kN. These are discrete peak-compatible scenarios, with no basis for a unique speed interval. The 4400 N air case has 109 N waveform RMS against B475. Its trough leads the peak by 2.03 s versus 1.55 s and its rise/fall half-widths are .392/.471 s versus .364/.415 s. Its second rebound is 3.12 kN versus 3.15 measured. Against E even the 30 kg, 1 m/s air case rebounds 282 N too high. C's shoulder and some deep unloadings remain unexplained.

Over four complete half-ranges beginning at arrest, the 50 kg, 5 m/s no-air case drops from 1096 to 717 N, δ = .142. The 30 kg, 5 m/s air check drops from 1132 to 618 N, δ = .202. These include the arrest transient, unlike the free-decay fits. In the latter run first leash tension occurs at 0.904 s and peak cell load at 2.193 s. Identifying the measured maximum with leash engagement would misplace the event.

## Energy and convergence

[Full-rate extrema and balances](../fem/results33b/energy.csv) · [Independent reduction](../fem/validation/compare.py) · [Numerical diagnostics](../fem/results33b/diagnostics.png)

Retain the [3.3a](FEM3.3a.md) and [3.3a.1](FEM3.3a.1.md) criteria. There is no structural step, contact, Rayleigh damping or interface work here. Use the tighter 2.5 J global screen on every tree run, including elastic controls, and 0.001 N s on each momentum component. No tower guard or tolerance changed. At every microstep evaluate

    R = Δ(K + G + U_line + U_branches + U_leg + U_leash)
        + D_rubber + D_web + D_air − W_active.

Use the existing trapezoidal powers, both terminal weights, guide reactions, initial momentum and the separate drag impulse. The reducer independently recomputes R at output times and checks nondecreasing losses. Positive residual indicates numerical gain. Among 84 runs, 83 pass. Maximum passing imbalance is 1.176 J or less and maximum momentum discrepancy below 3.84 × 10⁻⁸ N s. The coarse elastic early release fails at 3.857 J and is excluded from all physical comparisons. At 2.5 µs it passes with 0.066 J maximum and +0.006 J final. Its 41 ms arrest peak is 3.94 kN and the next crest is 4.02 kN. Its apparent δ of .038 over four amplitudes despite zero physical loss illustrates redistribution and filtering. Elastic entry and release controls can drive local webbing well beyond the charts, up to 22.7 kN in passing runs. They use the inherited terminal tangent continuation and offer no strength evidence.

![Physical losses, signed residuals and resolved cell force](../fem/results33b/diagnostics.png)

**Independent refinements.** Freeze the 8-interval inventory across mesh changes, re-equilibrate the same cuts and compare equal time spans. For 300 N excess on the scaled elastic curve, refining 10 → 5 → 2.5 µs at n = 8 reduces maximum absolute error from 11.95 to 3.00 to 1.13 nJ. The final signed drift at 10 µs is −11.2 nJ. At 5 µs, n = 8 → 16 → 32 gives 3.3621, 3.3599, 3.3587 s and δ of −.000171, −.000117, −.000087. With 4800 N relaxation the seven-amplitude δ changes by less than .0001 across the meshes, around .1281. The 52 s calibration run dissipates 124.55 J with a residual below 13 nJ. Numerical loss cannot explain the experimental attenuation.

The following 17 s early releases use the 50 kg shape at 5 m/s with both branches and no air. Raw extrema span the complete history. The last column is the 41 ms arrest peak.

| Intervals | Step µs | Max abs R J | Rubber / web J | Raw min / max kN | Broad peak kN |
|---:|---:|---:|---:|---:|---:|
| 8 | 10 | .03337 | 1618 / 460 | .577 / 4.069 | 3.663 |
| 8 | 5 | .00985 | 1605 / 467 | .419 / 3.884 | 3.654 |
| 8 | 2.5 | .00189 | 1619 / 445 | .487 / 3.868 | 3.689 |
| 16 | 5 | .02003 | 1645 / 394 | .127 / 3.955 | 3.693 |
| 32 | 5 | .05386 | 1719 / 327 | 0 / 4.106 | 3.675 |

The 8/10 case peaks at 4.065, 3.663 and 3.605 kN using 1, 41 and 101 ms windows. Sampling the 41 ms mean at different phases gives 3.590–3.663 kN. First engagement across the grid stays around 127 ms. The raw trough, its time, loss partition and rebound timing remain sensitive. For the 30 kg, 5 m/s air grid case the combined change from 8/10 and 2 ms splitting to 16/5 and 1 ms moves the broad peak from 3.719 to 3.720 kN. Its raw minimum changes from 1.316 to 1.189 kN. During the 17 s coarse run the drag proxy removes 1261 J versus 1303 J rubber and 12 J web. This large high-speed effect depends strongly on assumed exposed area and fast motion of light nodes. It warrants a separate measurement before extrapolation.

## Reproduction

Use the repository root, [existing Python dependencies](../fem/requirements.txt) and g++ with C++17. The tree calculations read the committed material and rig definitions and CSVs directly. The full historical test suite also needs the earlier installation and simulation archives as in 3.3a.1. The scripts replace their own derived outputs. Allow about 160 MiB for local 1 ms histories. The supplied reference analysis is retained separately from generated results.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem33bmpl
python3 -m fem.validation.records
python3 -m fem.validation.static
python3 -m fem.validation.run --jobs 5
python3 -m fem.validation.compare
python3 -m fem.validation.figures
python3 -B -m unittest -v fem.test_validation
python3 -B -m unittest discover -v
```

[Cases](../fem/validation/run.py) can also be run by name, e.g. `python3 -m fem.validation.run chart soft train holdout`. Reduction expects the complete set. Each ignored NPZ in `fem/results33b/runs` has the JSON report and interval mean cell force in N. Body and ring heights, velocity, leash force and energy fields are sampled at bin ends in SI. For drag runs air work is cumulative positive loss. In the energy table n counts intervals per section, us denotes step size, scale multiplies rubber forces, excess is in N, upward and incoming are speed magnitudes in m/s, and air holds the effective body area and line width. Default excess is 300 N for decays, release gap 0.95 m, and drag split 2 ms. The negative takeoff flag means no separation occurred. [Seven new tests](../fem/test_validation.py) cover import, decay, equilibrium, inline force, drag, accounting and archive screens. All 81 tests passed locally.

## Transfer to coupled towers

* **Carry forward** the topology, mass accounting, measured loading data for the corresponding assemblies, terminal force definition and energy checks. Use 74 ± 1 kg and the 1.20–1.30 m leash range when representing this walker. Keep the actual tower installation's span, inventory and bungee type. In particular the earlier B_4_60_m2 is a different assembly.
* **Use as paired sensitivity cases** the original B_4_56 law and the scaled curve, relaxation at several K and τ, and a separately accounted drag model. Treat the observed periods and decrements as fixed-tree system checks. Recompute the installation and velocity field on the actual moving supports. Avoid counting aerodynamic loss again inside a fitted rubber coefficient. The measured scalar history cannot prescribe a three-dimensional tower wrench.
* **Leave uncalibrated** tree motion, tower damping, soil dissipation, precise material hysteresis, fast web loss, leash stiffness, release kinematics and high-frequency loads. Neither the 0.827 multiplier nor a single fitted δ is a transferable material property. The fitted release states alone cannot validate a coupled peak.

The most discriminating next measurements are simultaneous unloaded and occupied cell readings with both assembly lengths, sag and visible midpoint position. Record native timestamps and a common video trigger, walker and ring trajectories, local wind and anchor displacement. Follow with passive decays at several amplitudes and cyclic force–length loops on the actual assemblies. These would separate the installation discrepancy from body, air and material losses before attributing changes to tower feedback.
