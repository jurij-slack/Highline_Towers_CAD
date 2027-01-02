# FEM 3.3f — Rebound-assisted remount and the January force records

**A first-rebound remount can change the next crest substantially while leaving the arrest unchanged.** In the regular upper-release example it lowers the next broad A-cell peak from 3.255 to 3.066 kN and delays it by 161 ms. In five frozen-clock comparisons it reduces the mean absolute next-crest error by 113 N but increases the mean eight-second force RMS error by 23 N. A peak match is a poor way to choose the contact history.

**The later oscillations constrain the whole system.** The seated and hanging controls differ in period by about 7 ms, well below the observed cycle scatter. Both reproduce much of C861 and attenuate E847 too rapidly. The previous relaxation constants remain useful conditional settings. These records cannot identify the contact times, posture, rubber law or aerodynamic loss separately.

[Three simultaneous trajectories](../fem/results33f/branches.gif) · [Ring-frame load transfer](../fem/results33f/transfer.gif) · [Numerical audit](../fem/results33f/energy.csv) · [Reproduction](#reproduction)

## What changed in the experiment record

The [1 January 2027 metadata](../data/50mRigwith4_56bungees/LineScale_benchmark.json) now records the walker's usual practice. After a freestyle leashfall the walker generally catches the mainline on the first upward rebound and actively remounts to sit. A later approximately passive interval can therefore involve the seat. The clarification applies across all five files. It supplies **no per-event labels**. No synchronized video exists.

I used the [original exports](../data/50mRigwith4_56bungees/) through the [3.3b importer](../fem/validation/records.py), keeping the five clocks separate. Index zero follows the 15 header lines. Time is index times the native plot duration divided by N−1. The 10 N quantization, uncertain bandwidth and possible 100–200 N offset or drift remain. There is no clock stretch or offset correction in this study.

![The five complete recordings and candidate windows](../fem/results33f/records.png)

| File | Samples / plot s | Range kN | Candidate arrest crests | Tails retained after crest |
|---|---:|---:|---|---|
| A | 6368 / 256 | 1.39–3.54 | 5487, 5651 | 5651 |
| B | 4590 / 192 | 1.23–3.76 | 475, 1203, 2787, 3822 | 2787, 3822 |
| C | 5414 / 223 | 1.55–3.12 | 861 | 861 |
| D | 5964 / 255 | 1.23–3.45 | 725, 1746, 4248 | all three |
| E | 4591 / 195 | 1.19–3.61 | 847 | 847 |

[Interval catalogue](../fem/results33f/intervals.csv) · [Event rules](../fem/remount/records.py) · [Cycle diagnostics](../fem/results33f/transitions.csv)

Use the original visually identified growing envelopes and the [3.3b crest screen](FEM3.3b.md#what-the-instrument-recorded). Bracket arrest rise by the previous trough and crest 0. Use the subsequent unloading to the trough as a proxy for the first ascent. Allow the whole interval 0–1 for possible remount and 1–2 for a delayed attempt where a tail exists. Test approximate passivity from crest 2 to the original end. These hypotheses overlap. Unmarked samples remain unclassified. The close pair in A and renewed activity after B475 and B1203 defeat a single uninterrupted decay fit. B1203 is particularly ambiguous. The C shoulder, later D activity and second E collapse remain unexplained.

For each complete cycle use half the peak-to-following-trough range a. Fit δ as the negative slope of log a versus cycle number. Normalize each cycle to 101 equally spaced phase samples with trough zero and starting crest one. Compare with the pointwise median of cycles starting at crest 2 and later in the same tail. The shape score is dimensionless RMS. The reference includes the later cycles being scored, which favors them. T below uses precisely the cycles from crest 2, one interval fewer than the period calculation in 3.3b.

| Event | T₀₋₁ / T₂ onward s | First trough fraction | Shape RMS first / later mean | a₁/a₀ | δ from 1 / 2 / 3 |
|---|---|---:|---|---:|---|
| A5651 | 3.257 / 3.257 | .457 | .118 / .042 | .557 | .122 / .100 / .094 |
| B2787 | 3.556 / 3.389 | .447 | .111 / .027 | .670 | .164 / .138 / .141 |
| B3822 | 3.598 / 3.361 | .453 | .137 / .029 | .675 | .158 / .143 / .152 |
| C861 | 3.213 / 3.308 | .436 | .144 / .044 | .563 | .138 / .131 / .131 |
| D725 | 3.421 / 3.336 | .438 | .123 / .052 | .600 | .151 / .124 / .126 |
| D1746 | 3.336 / 3.354 | .462 | .137 / .037 | .610 | .126 / .110 / .117 |
| D4248 | 3.464 / 3.314 | .420 | .133 / .028 | .596 | .124 / .110 / .106 |
| E847 | 3.356 / 3.288 | .443 | .150 / .035 | .553 | .109 / .101 / .098 |

The first range ratios are well below the later fitted .867–.904. Some of that difference follows directly from selection for a high crest and subsequent drop. The first interval differs from the later mean by −94 to +237 ms. Later period standard deviations are 43–137 ms. B2787 and B3822 show conspicuously long first intervals. D725 and D1746 instead have relatively long **second** intervals. The first trough comes before half phase in every record. The hanging calculation also changes shape (.126 first versus .025 later), and its first trough falls at .516, moving to .546 with the first remount. The simulated first change therefore fails to explain that early trough. These are transients with several plausible causes, including arrest waves, nonlinear stiffness, renewed input and posture. None is a unique marker of grasp.

## Mechanics and event clocks

[Initial states](../fem/remount/model.py) · [Native contact law](../fem/remount/contact.h) · [Integrator](../fem/bounce/step.cpp) · [Runs](../fem/remount/run.py)

Use the fixed, level 50 m [3.3d inventory](FEM3.3d.md#what-was-held-constant), the [3.3e lateral walker](FEM3.3e.md#system-and-boundaries) and the [3.3c drive and slip law](FEM3.3c.md#one-evolving-mechanical-system). Each 20.77413 m outer main has a 2.5% longer backup. Each side has five equal bays or independently generated 3–5 m bays (seed 11), with four mobile eyes, 5 mm clearance, 2 kN/m and μ = .05. Keep the 5 m shared centre, hardware, both limiters and the two B_4_56 assemblies. The reference multiplies the measured rubber loading ordinates by .82662. The original chart case re-solves the empty cut at 1460 N. The source materials are unchanged.

Start in occupied equilibrium with relaxed branches and 0.01 m/s peak first-mode perturbation. Preserve the longitudinal walker guide, free lateral motion, 3000 N/m foot shear, 74 kg point COM, harness 50 mm below it, 58 g material ring and 1.25 m unilateral leash with EA 50 kN. Pump with 1.08 m reach, .35 m stroke, .55 s ramps, 3.3 s period, 9 kN/m normal stiffness and 2600 N limit. Withdraw foot support over 10 ms from 20.400 s near the upper turn or 19.468 s during ascent. The leash always remains available. Only the foot misses permanently. Original 3D nodes, momentum, branch memories, eye labels and slip totals continue through arrest, hand loading and seating. There is no body teleport or energy reset.

### Reduced hand and seat law

Let z = COM height minus ring height and v = ż. Hands and seat act against the centre web at the ring's material node. They have no separately integrated mass. All added forces act in opposite pairs. A massless bilateral vertical actuator can pull the body up while below the line and press down on the web to finish the vault. This removes the force reversal that a tension-only tether to the COM would impose as the body crosses the web. It assumes adequate grip and body rotation. The model omits grip torque, hand spacing, articulated inertia, finite body clearance, longitudinal sliding and explicit balance control.

* After foot withdrawal require leash tension, then downward COM speed exceeding .5 m/s. Count a bottom at the next change to nonnegative vertical COM velocity. Rearm on renewed descent below −.5 m/s. During the selected rising branch require positive COM velocity, elapsed time since bottom ≥ delay, 3D COM–ring distance ≤ reach and |v| ≤ speed gate. Apply at the first qualifying integration point. A missed window stays missed. Only the initial reach uses full distance. The velocity gate and actuator are vertical.
* S(u) = 3u² − 2u³ on [0,1], clamped at both ends. From grab time g set u = (t−g)/duration, target z* = z(g) + (.36−z(g)) S(u), fraction b = S(u/.08)[1−S((u−1)/.22)]. Let clip(x,L) saturate symmetrically at ±L. The active component P = b clip(7500(z*−z),cap) is a feedback force with no elastic storage. Resultant hand force H = clip(P−b cₕ v,b cap). Count signed actuator power Pv and nonnegative grip dissipation (P−H)v separately. The net pair power is Hv. Force begins and ends at zero. Release finishes at u = 1.22 even after a failed attempt.
* Enable seating only on clearing z = .24 m before release, with zero stored energy. On subsequent compression x = max(.24−z,0), use N = max(0,kx−c S(x/.025)v). Storage is kx²/2 and loss power (kx−N)v. Compression ramps viscosity in from zero. Opening gives zero force and allows recontact. Lateral seat force is −.4 c S(N/300) times relative lateral velocity, dissipating the corresponding quadratic power. There is no lateral clamp. A permanently available seat after clearance assumes continued alignment. The largest sampled lateral separation in B0 is 19 mm.
* Evaluate damping with synchronized end velocities. The incoming half-kick fixed point has slope magnitude bounded by Δt(1/mCOM+1/mring)(cₕ+c)/2, screened at .15. Lateral damping uses a scalar implicit division. No impact impulse or prescribed body velocity enters at capture.

| Assumed quantity | Reference | Range investigated |
|---|---:|---:|
| Delay from bottom, s | .45 | .12–1.05 |
| Effective COM reach, m | 1.26 | 1.15–1.26 |
| Relative speed gate, m/s | .50 | .01–.50 |
| Target rise duration, s | 1.15 | .80–1.65 |
| Active and resultant force limits, N | 1800 | 700–2300 |
| Grip viscosity, N s/m | 420 | 100–700 |
| Seat stiffness, kN/m | 24 | 12–48 |
| Seat viscosity, N s/m | 550 | 0–1100 |

These are scenario bounds. Reach brackets the computed hanging gap. The seat range corresponds to about 15–60 mm static compression. Neither the forces nor the command work establish human capability. A high feedback gain and a large opposing viscous force can imply large internal work even at moderate net hand force. There is no independent metabolic or fatigue model.

## Matched outcomes

![Support exchange, motion, cell force and work](../fem/results33f/contact.png)

[Full sweep](../fem/results33f/sensitivity.csv) · [10 ms branch traces](../fem/results33f/motion.csv) · [Work partition](../fem/results33f/transfer.csv)

A, B and C denote simulated branches here. File IDs refer to experiments only when followed by a sample number such as B475. Each triplet has identical motion, cells and ledgers before the first differing grip. D is an independently equilibrated control with the same installation. A pre-fall trajectory cannot simultaneously be a seated rest state. To isolate compliance, solve the taped force balance with a temporary point load giving the desired excess cell force, preload the leash or seat accordingly, then release at rest with the true mass. No such initialization occurs in A–C.

| Upper branch | Grab / seat load after slip s | Arrest / next / third kN | First / second crest interval s |
|---|---|---|---|
| A regular | — | 3.553 / 3.255 / 3.043 | 3.388 / 3.379 |
| B regular | 2.189 / 3.564 | 3.553 / 3.066 / 2.910 | 3.549 / 3.390 |
| C regular | 5.576 / 6.928 | 3.553 / 3.255 / 2.894 | 3.388 / 3.612 |
| A seed 11 | — | 3.552 / 3.254 / 3.043 | 3.412 / 3.361 |
| B seed 11 | 2.189 / 3.564 | 3.552 / 3.067 / 2.909 | 3.611 / 3.371 |
| C seed 11 | 5.577 / 6.928 | 3.552 / 3.254 / 2.891 | 3.412 / 3.637 |

In regular B the leash first loads at .247 s. The filtered arrest crest at 1.644 s leads the COM bottom at 1.739 s. At grip the walker rises at 5.47 m/s but relative vertical speed is only +.108 m/s. Leash unloads by 2.410 s. After clearance at 3.238 s the relative gap peaks at .328 m around 3.432 s. Normal seat load starts at 3.564 s with about 28 ms of remaining grip. COM reaches its upper turn at 3.632 s. The main and walker can move rapidly together with little closure. An anchor extremum alone cannot schedule the hands.

### What assists the remount

![Mechanical energy, actuator work and losses](../fem/results33f/work.png)

In B0 the pumping command contributes +2437 and −965 J. The grip interval contributes +1779 and −6 J active, of which the grip model absorbs 1142 J. Integrating the measured-in-simulation forces against displacements over that interval gives about +2432 J hand work on the walker and −1801 J on the rising line, or +631 J net. Relative height increases 1.463 m, equivalent to 1062 J of weight times relative rise. The moving support supplies part of the upward work. The walker also enters with significant upward kinetic energy. Walker gravity increases by 4461 J and line gravity by 100 J in the fixed frame. Leash storage falls by 19 J and total mechanical energy rises by 531 J. These quantities describe different parts of the same balance and cannot all be added as inputs.

For C0 the corresponding active contributions are +1881 and −11 J, grip loss 1123 J and net hand work 747 J. Over 77 s in B0 the seat dissipates 9.15 J vertically and .17 J laterally. Mechanical assistance is plausible in this calculation. A unique work saving or athletic effort cannot be inferred. For example, decreasing grip viscosity to 100 N s/m gives +980 J positive work and 282 J grip loss. Increasing it to 700 gives +2405 and 1817 J. The resulting next peaks differ by only 49 N. Video alone will not separate these internal terms.

### Sensitivity

One variable changes at a time around regular B unless indicated. Times and energies are computed from the actual trajectories. Some changes also alter the pumping history.

| Change | Net hand work J | Next peak N | Interpretation |
|---|---:|---:|---|
| Delay .12 / 1.05 s | 1159 / 255 | 3297 / 2867 | Earlier grip at −.172 m/s relative speed opposes a larger downward relative load |
| Speed gate .01 m/s | 626 | 3066 | Waits another 3.7 ms to +.0097 m/s |
| Reach 1.215 / 1.15 m | 327 / 0 | 2913 / 3255 | Delayed grip at 2.529 s / missed branch |
| Duration .80 / 1.65 s | 876 / 403 | 3179 / 2958 | Faster movement increases viscous work |
| Cap 700 / 2300 N | 231 / 631 | 3321 / 3067 | First rises only .78 m relative and fails to seat |
| Seat 12 / 48 kN/m | 631 / 631 | 3062 / 3069 | Little immediate cell effect |
| Seat viscosity 100 / 1100 N s/m | 631 / 631 | 3068 / 3067 | Tail loss remains compliance dependent |
| Ascent release | 774 | 2854 | Arrest falls to 3194 N, hanging next peak 2999 N |
| Stroke .25 m | 708 | 2950 | Last 3.3 s COM range falls from 4.88 to 3.63 m, arrest to 3357 N |
| Original rubber chart | 516 | 3435 | Same command, 3975 N arrest and different static state |

A gate changes the time and therefore the motion as well. A small isolated effect of tightening the speed gate here gives no general bound on capture impact. This controller assumes a progressive grasp and imposes no sudden velocity match. Tape spacing effects in this pair are small for broad force, especially compared with the delay sweep.

## Experimental comparisons

Use the sum of incoming rubber and limiter tensions at A, trapezoidal 1 ms means, centred 41 ms box and interpolation to each recording's own clock. Raw numerical extrema stay in the energy table. Search .9–3 s after slip and 2.6–4 s after each preceding crest as in [3.3c](FEM3.3c.md#forecasting-the-five-candidate-falls). A broad maximum can move between nearby ripples. Three comparisons answer different questions.

**1. Forecast from pumping.** Reuse the [five frozen conditional settings](../fem/results33c/selected.csv), last pump registrations and upper clocks rounded to 2 ms. No crest alignment after the fit. Use the complete next eight seconds of available samples. [Scores](../fem/results33f/forecasts.csv) and [every sample](../fem/results33f/forecast_samples.csv) include the preceding fitted train.

![Measured and predicted pump, arrest and rebound](../fem/results33f/forecast_samples.png)

| Event | Pre RMS N | Forecast RMS N, A / B / C | Next peak error N, A / B | First interval error s, A / B |
|---|---:|---|---|---|
| B475 | 86 | 122 / 159 / 120 | −5 / −194 | −.168 / −.007 |
| B2787 | 81 | 391 / 429 / 392 | +272 / +66 | −.156 / +.024 |
| B3822 | 103 | 249 / 284 / 249 | +198 / +8 | −.202 / −.021 |
| C861 | 53 | 289 / 255 / 286 | +465 / +294 | +.202 / +.432 |
| E847 | 108 | 455 / 497 / 458 | +387 / +200 | +.013 / +.218 |

All branches give 146 N mean absolute arrest error. The mean absolute next-peak errors are 265 / 152 / 265 N and the mean of event RMS values is 301 / 325 / 301 N. Only C861 improves in full RMS for B. Timing improves strongly for all three events from file B, deteriorates on C and E and is correlated within files. The forecast often ends before most of branch C's transfer.

**2. Shape given the crest.** Align one common regular upper-release example at each [candidate crest](../fem/results33f/crests.csv) from approximately −1.5 to +4.2 s. Mean RMS is 190 / 199 / 190 N. Across the [eight complete crest-to-tail windows](../fem/results33f/aligned.csv) it is 174 / 149 / 153 N and envelope RMS is 149 / 92 / 102 N. Later agreement favors a smaller envelope. This discards arrest timing and uses a common arbitrary excitation, so it cannot identify the remount branch.

**3. Posture given a starting amplitude.** For each tail choose the closest initial seated half-range among 282, 448 and 562 N (300, 500 or 650 N excess). Use the same excess for hanging and align once at crest 2. Compare through the final observed bounding crest without rephasing. The [validation table](../fem/results33f/tails.csv) gives period, decrement, sampled extrema, end phase, bias and envelope errors. [Sample histories](../fem/results33f/tail_samples.csv) preserve the entire comparison.

![All eight controlled decays](../fem/results33f/tail_samples.png)

| Window | Cycles | Measured / hanging / seated T s | Hanging / seated RMS N |
|---|---:|---|---|
| A5651 | 5 | 3.257 / 3.327 / 3.335 | 102 / 108 |
| B2787 | 4 | 3.389 / 3.328 / 3.336 | 105 / 97 |
| B3822 | 6 | 3.361 / 3.334 / 3.342 | 68 / 60 |
| C861 | 14 | 3.308 / 3.342 / 3.349 | 45 / 45 |
| D725 | 4 | 3.336 / 3.323 / 3.330 | 80 / 74 |
| D1746 | 7 | 3.354 / 3.333 / 3.340 | 96 / 88 |
| D4248 | 6 | 3.314 / 3.331 / 3.338 | 37 / 36 |
| E847 | 10 | 3.288 / 3.337 / 3.345 | 64 / 72 |

Mean event RMS is 74.6 versus 72.6 N. Mean envelope errors are 25.1 and 25.3 N. The roughly 7 ms period separation produces cumulative phase drift but is small relative to uncertainty in the exported clock and installation. These controls lack residual waves and the actual branch history. No probabilities of sitting follow from these scores.

## Reassessing physical losses and earlier reports

[Matched C and E tests](../fem/results33f/calibration.csv) · [Controlled decays](../fem/results33f/controls.csv)

Retain the unilateral parallel branch of [3.3b](FEM3.3b.md#free-decay). Its strain memory relaxes toward positive strain with time constant τ. Extra force is K times the positive strain excess above memory. Normally web K is 120 kN at 1 ms and rubber K is 4400 N at 80 ms. Keep the [3.3c vertical drag split](../fem/pumping/air.py), ρ = 1.2 kg/m³, effective body area .6 m² and effective width .03 m per exposed path metre. These are assumed effective drag areas. No wind, flutter or orientation is measured.

![Controlled amplitude envelopes](../fem/results33f/envelopes.png)

| Seated variant | δ C / E | Envelope RMS N, C / E |
|---|---|---|
| Observed | .1312 / .1007 | — |
| K 4400, air | .1343 / .1426 | 6 / 47 |
| K 4800, no air | .1334 / .1300 | 10 / 29 |
| K 3600, air | .1138 / .1228 | 16 / 29 |
| K 4400, air, seat 12 kN/m and 1100 N s/m | .1416 / .1499 | 7 / 54 |
| Air, seat and eyes, no relaxation | .0239 / .0363 | 116 / 92 |

At fixed Kτ = 352 N s, 40 / 80 / 160 ms give .1362 / .1343 / .1271 in C. The prior 700 N branch without air gives .0208. Removing seat viscosity alone gives .1329. Changing contact parameters or excluding another early cycle does little to reconcile C and E here. A local linear interpolation of C between K = 3600 and 4400 at 80 ms with air would suggest about 4280 N. E lies below both brackets. No shared constitutive refit is justified.

For equal 33 s upper histories, drag removes 1034 / 894 / 962 J in A / B / C. In earlier ascent release the totals are 1597 / 1520 / 1558 J (see the [energy rows](../fem/results33f/energy.csv) for exact run durations and values). The contribution above 10 m/s is about 932 J on ascent versus 10 J at the upper turn and arises before the remount changes that contribution. Reducing backup exposure to 25% in upper B gives 796 J, 3581 N arrest and 3102 N next peak. Omitting air from the start changes pumping itself and gives 3792 / 3348 N. Such work terms cannot be subtracted from the data as known corrections.

| Historical result | Revised status |
|---|---|
| [3.3b static inverse and decay calibration](FEM3.3b.md#calibration-and-independent-checks) | Recorded force levels, clock caveats and system decrements remain. The static discrepancy survives a centrally seated load of equal weight. The 4800 N dry and 4400 N with-air settings depend on contact, assumed initial amplitude and chosen tail. Posture and intrinsic rubber hysteresis remain unresolved. |
| [3.3c continuous histories](FEM3.3c.md#work-and-timing) | Pump fits, release ambiguity and pre-grab mechanics survive. The old rebound residuals mix actuator work, timing and losses. Accurate arrest alone cannot select the chart or release clock. Whole-run drag attribution depends on the later branch. |
| [3.3d tape study](FEM3.3d.md#continuous-b475-pumping-and-release) | The controlled wave results, simulated fast motion and weak dependence of broad arrest on spacing remain conditional numerical findings. Post-arrest slip distance, spectra, loss and rebound comparisons used hanging. The logs do not establish shielding or spacing benefits. |
| [3.3e three-dimensional study](FEM3.3e.md#experimental-constraint) | The standing tangent, lateral growth under continued pumping and empty-line sweeps address different boundary conditions. Those results stand within their tested model. Neither seated modal behavior nor post-grab lateral motion is validated. The earlier B475 release comparison remains recoverable through the passive branch. |

No 3.3b–e numerical archive was replaced. These experiments supply no measured transfer to moving towers, structural demand envelope or clearance assessment.

## Verification

[Tests](../fem/test_remount.py) · [Independent checks](../fem/remount/verify.py) · [Equilibrium](../fem/results33f/equilibrium.csv) · [Balances](../fem/results33f/energy.csv) · [Reducer](../fem/remount/compare.py)

At every microstep use the existing 2.5 J global and .001 N s per-component fixed-tree screens. No coupled threshold changes. For signed input W and positive dissipation D compute

    E = K + G + Upaths + Ubranches + Ufoot + Uleash + Ueyes + Useat
    R = ΔE + Dweb + Drubber + Dair + Drelease + Dslide
           + Dgrip + Dcushion + Dlateral − Wleg − Warm

Integrate powers by trapezoids and include both terminal weights, guide reactions, gross support pulls, gravity, initial momentum and exact drag impulses. Count seat shear only in lateral dissipation. Reconstruct the ledger every 2 ms and check monotone losses and separate eye and air totals. Independently sum trapezoidal forces times microstep displacement increments. Check hand pair work against active work minus grip loss, normal work against seat storage and dissipation, leash tension times change in length against leash storage and tape nodal work against eye storage plus slip. A further 2 ms reduction in [transfer.csv](../fem/results33f/transfer.csv) splits hand work by body and checks lateral and signed actuator work. Its largest arm discrepancy is .012 J and seat discrepancy .253 J, demonstrating sampling error.

* All 65 runs pass. Worst |R| = .06068 J and component momentum defect = 7.76 × 10⁻¹⁰ N s. Maximum accumulated contact discrepancies checked at block boundaries are .000043 J hands, .000023 J seat normal, .000217 J leash and .000115 J eyes. The 52 s elastic control (free eyes, zero air, seat damping and relaxation off) peaks at 1.22 × 10⁻⁸ J. Its apparent δ over 14 cycles is −.000030.
* Regular and irregular equilibria each carry 725.94 N at the walker and about 2210.16 N in cell A. The gaps are −1.21815 m hanging and +.20975 m seated. Over .1 s maximum nodal drift is below 7 × 10⁻¹³ m. Both 1 ms inline channels exactly reproduce 3.3e over 34.4 s for both upper hanging cases and 33 s for regular ascent.
* For B0 the largest single microstep changes in hand and seat force are .50 and 1.38 N. At 5 and 2.5 µs they fall to .239 / .099 N and .694 / .367 N. Capture starts unloaded, the seat activates with zero compression, and hand release ends smoothly. Direct actuator work and nonnegative dissipation checks include unloading.
* A restart test serializes the live solver and air state seven times through a synthetic turning-point continuation, including grip and seating. At unchanged 2 ms blocks the final coordinates, velocities, memories, tape state, controller and drag statistics agree bit for bit. **Changing block lengths is a separate limitation.** In an exploratory no-air test with unequal block schedules, initially tiny differences grew to 7.34 mm maximum nodal difference after 1.73 s and the seat threshold differed by one 10 µs step. Use the same stepping and splitting schedule on restart. Arbitrary reblocking is unresolved.

| n per path | Δt µs | Grip after slip s | Arrest / next N | Peak seat N | Net hand J | Max error J |
|---:|---:|---:|---|---:|---:|---:|
| 40 | 10 | 2.18871 | 3553 / 3066 | 1483 | 630.73 | .017965 |
| 40 | 5 | 2.18867 | 3551 / 3069 | 1487 | 630.76 | .004290 |
| 40 | 2.5 | 2.18871 | 3554 / 3069 | 1491 | 630.66 | .000756 |
| 32 | 5 | 2.18896 | 3554 / 3069 | 1498 | 630.54 | .003222 |
| 60 | 5 | 2.18835 | 3554 / 3068 | 1486 | 631.20 | .002019 |

Hold the cuts and support geometry fixed. The first three rows isolate time resolution. Compare 32, 40 and 60 at 5 µs for space. The 10 µs record extends to 77 s, others to 33 s. All tabulated contact and crest events occur within the common time. Grip relative velocity varies from −.015 to +.112 m/s across the grid. Broad crest magnitudes and net work are more stable than the instantaneous relative speed, local peaks or exact crest time. Refinement of a narrow speed gate remains open.

## Next experimental phase

1. **Time first.** Save native timestamped force from both ends if available, original exports, calibration, mode, firmware and all filters. Characterize sample drops and delay on the bench. Record an identifiable common timing signal at start and end on both camera views and force acquisition. If no trigger input exists, use a visible instrumented bench pulse and quantify the alignment uncertainty. Fit clock offset and drift separately per recording. Aim for residual alignment below 10 ms and report what was achieved.
2. **Measure motion independently.** Use two calibrated views with overlapping coverage and fixed scale targets, ideally 100–200 frames/s or faster for contact. Track the ring, material marks, pelvis/harness, trunk, feet, each hand, seat, bungee endpoints and supports. Record occlusions. Estimate COM with uncertainty. Distinguish hand arrival, loaded grip, leash slack, pelvis clearance, first seat compression, hand release and persistent seating. Extract COM and ring velocities, relative trajectory and turning points before comparing with cell phase. Direct time-resolved leash load and contact forces would best constrain the work split.
3. **Separate mechanisms.** Record actual loaded and unloaded end lengths, both sleeve identities, prior cycles, temperature, wind, zero drift, tape labels and excess inventory. Characterize each assembly cyclically at representative rates. Prefer controlled surrogate-mass decay and compliance tests. In independently approved observational sessions label available hanging, first and later remounts and quiet seated records, matching starting amplitude and release phase where possible. Do not prescribe intentional misses or delayed catches for validation.
4. **Hold out sessions.** Have two observers label contacts without seeing model fits. Retain uncertainty intervals and ambiguous trials. Fit material terms to component data, then test contact parameters on motion and force together. Reserve whole sessions for checking phase, crest errors, work, envelope and residual spectra. Only transfer to the moving-support study after validating the signed vector reactions and local kinematics.

## Reproduction

Run from the root using the [project setup](../README.md#software-and-reproduction). Allow about 400 MiB for ignored NPZ files. No prior binary archives are needed for this study except the optional 3.3e equality checks.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem33fmpl
python3 -m fem.remount.run --jobs 6
python3 -m fem.remount.compare
python3 -m fem.remount.verify
python3 -m fem.remount.figures
python3 -m fem.remount.movie
python3 -B -m unittest discover -v
```

All 116 tests passed here with earlier local data available. For a subset append case names such as `A0 B0 C0 D0` to the run command. Full reduction needs all cases. Suffix 0 means regular, 11 the irregular seed. For names like BC861 the first letter selects the simulation branch and the rest identifies the event. In sensitivity.csv slip is absolute, other event times are relative to slip and next/third intervals start at the preceding crest. In motion.csv work columns are cumulative joules, dx and dy are COM minus ring in metres and residual is in joules. 1 ms force bins and 2 ms end states differ by up to half a bin. Use native histories for refinement. The comparison film shows computed elevation at real time, the close-up runs at one-third speed. Force paths in the close-up are offset for legibility. They do not reconstruct limbs.
