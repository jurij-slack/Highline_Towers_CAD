# FEM 3.3a — Moving supports in a leashfall

**The coupled standing release transfers 101.7 J net into Tower A and 91.4 J into B.** The line account records −101.7 and −91.4 J at the same exits. The largest discrepancy between the two cumulative work calculations is 2.42 × 10⁻¹³ J. Numerical integration of the whole system still loses 1.22 J in six seconds. Halving the structural step reduces the maximum imbalance to 0.44 J.

**Feedback weakens the repeated structural excitation in this example.** With identical installed coordinates, inventory and stepping, the one-way control supplies 365.7 and 419.5 J to the towers from a line whose boundary work is zero. Its largest tube stress is 52.6 MPa versus 44.9 MPa coupled. The original [FEM 3.2](FEM3.2.md) replay gives 677.7 and 891.0 J and 65.4 MPa. Changing the fixed boundary, preload and load processing already changes the result substantially. The matched control is essential for attributing a difference to feedback.

[Standing film](../fem/results33a/figures/standing.mp4) · [Eleven figures in PDF](../fem/results33a/figures/study.pdf) · [Body and ring](../fem/results33a/motion.csv) · [Tower responses](../fem/results33a/response.csv) · [Energy transfers](../fem/results33a/transfer.csv) · [Balances](../fem/results33a/balance.csv) · [Reproduction](#reproduction)

![Standing motion and signed material stresses](../fem/results33a/figures/standing_motion.png)

## System and installation

[Preparation](../fem/coupled/line.py) advances the original [FEM 2.1](FEM2.1.md) installation through seating, LC1 and LC2. D retains the two 244-segment aluminium frames, 175 mm eccentric exits, welded and rigid offsets, six upper and four intermediate guys per tower at nominal 600 N, eight dynamic intervals per strand, recessed plates, 24 × 24 underside springs, μ = 0.4 and lateral walls. B omits the intermediate guys. The full structural dimensions are 942 and 858 free coordinates per tower respectively. Material laws, geometry and the foundation return map come from the earlier solvers.

LC2 establishes the 2 kN unloaded A-end setting before the ring. Lock the resulting outer main cut (20.794857872 m in D), fit the 58 g ring, change to the requested dynamic mesh, then apply 36 and 72 kg for standing. Each converged stage commits soil history. Entry stops at the unloaded ring-equipped stage. As in 3.2, include 0.10 kg per internal chord splice at the final re-equilibration. Iterate the exact chain and expanded structural statics at their common exits until the pull update is below 2 µN, always returning to the same previous soil state. There is no cut adjustment during this correction.

The [FEM 3.1](FEM3.1.md) mesh supplies both B_4_60_m2 assemblies, internal and external limiter proxies, separate Dyneemite PRO outer backups with 2.5% extra inventory and the common-node sleeved 5 m trickzone. The two 431 g junctions, endpoint half masses, ring and 72 kg walker belong to the line calculation. The terminal half weights and inertia enter the **traction** once. The tower plates, splices and guy masses belong to the structures. The horizontal walker guide does no work. The intact 1.20 m leash has provisional EA 50 kN. Instantaneous standing release removes the balancing foot pair. Entry starts at −5.00 m/s with the [FEM 3.1b](FEM3.1b.md) 9 kN/m leg, 80 mm stroke from 1.00 to 1.45 s and permanent separation on upward opening.

| D preparation | Intervals per section | A / B axial N | Sag m |
|---|---:|---:|---:|
| Unloaded, ring fitted | 16 | 2000.08 / 1999.83 | 0.12970 |
| Standing | 16 | 2524.77 / 2522.60 | 3.69397 |
| Standing | 32 | 2524.85 / 2522.67 | 3.69397 |

The 16-interval held control keeps the full foot pair for six seconds. It uses the existing cubic unloading law with a duration so long that the force is exactly mg in double precision throughout. Maximum vertical ring speed is 1.27 × 10⁻⁹ m/s. Both heads remain stationary, with zero exchanged work and maximum absolute energy change 2.69 × 10⁻⁹ J. This checks stationarity at the stated residual tolerance. A separate [dynamic audit](../fem/results33a/restart.csv) measures the force implied by the first unexcited Verlet velocity increment on every free line node and evaluates both tower residuals with the actual dynamic endpoint pulls.

## Coupling equations

The [partitioned solver](../fem/coupled/solver.py) advances two independent nonlinear Newmark blocks inside one iteration with the [moving-boundary Verlet kernel](../fem/bounce/step.cpp). The line uses a constant orthonormal frame along the initial horizontal span, transverse and up. Only initial coordinates are planar. Subsequent motion, tractions and accelerations use all three components. Both towers interact through the same line integration.

For a structural step H let q include all frame and guy coordinates, v be its rate and R include internal resistance, gravity and soil, with no highline force. Define ā = (v₁ − v₀)/H. For 0 ≤ s ≤ H use

    q(s) = q₀ + s v₀ + s² ā/2
    v(s) = v₀ + s ā
    M ā + C (v₀ + v₁)/2 + (R₀ + R₁)/2 = Q̄

This is average-acceleration Newmark in impulse form. It replaces the endpoint trapezoid of the **applied** wrench with its microstep integral divided by H. With endpoint trapezoidal loading it recovers the 3.2 update. The dense output is continuous in position and velocity. Acceleration is one-sided at a step boundary. The saved frame acceleration is the step mean. Sharp acceleration peaks depend on this convention. The reference mass is fixed, including consistent beam and guy inertia. Baseline C = αM + βK₀ matches 1% at 5 and 80 Hz with the initial prestressed tangent. This inherited viscous model can continue to restrain coordinates after opening.

The [transport kernel](../fem/coupled/port.cpp) evaluates the following at **every** line substep. Let θ denote the reference node rotation vector, J its SO(3) left Jacobian and r the rotated installation arm. With reference translation x, angular velocity ω = J θ̇ and angular acceleration αᵣ = J θ̈ + J̇ θ̇,

    X = x + r
    V = ẋ + ω × r
    A = ẍ + αᵣ × r + ω × (ω × r)
    F = Σ cable pulls + mₑ g_vector − mₑ A
    Q = [F, Jᵀ(r × F)] on the six head entries
    P = F · V = F · ẋ + (r × F) · ω

The support power is computed separately with opposite sign in the local line frame. A single terminal mass mₑ therefore contributes to line kinetic and gravitational energy while its reaction includes the acceleration subtraction. In particular a spinning offset has centripetal acceleration even with constant angular speed.

1. Predict using the previous interval acceleration. On a longer coupling window, predict all structural steps and then iterate their entire piecewise quadratic trajectory.
2. Copy the last accepted line coordinates, velocities, relaxation variables, takeoff flag and clock. Integrate with velocity Verlet, including leash and foot changes. Trapezoid the simultaneous force, generalized moment and both powers at the line clock. Each window retains an independent line state at each structural boundary.
3. Restart each structural sweep from the accepted states. Solve the nonlinear equations using the previous soil history in every residual evaluation. The trial pull is corrected by −mₑ B₀ᵀ B₀ (ā_new − ā_trial) on the head, where B₀ is the installed exit velocity map. This implicit treatment of terminal inertia accelerates the fixed point. The correction vanishes there. The structural mass and energy ledger contain no additional terminal lump. Reuse sparse effective factorizations, refreshing on slow Newton convergence.
4. Reintegrate the line on the solved trajectory. Accept **this** line state together with the structure that supplied that exact trajectory. The maximum applied mean wrench discrepancy must be below 0.002 N or N m (impulse discrepancy below H times that bound), its dot product with the head coordinate increment below 2 µJ, and the change in exit velocity across all microsteps below 2 µm/s. The internal Newton bound is 0.001 N or N m. At H = 0.5 ms the translational bound is 10⁻⁶ N s against about 1 N s of preload impulse. Over 12,000 intervals the work bound would allow 0.024 J per side if every iteration error had the same sign.
5. Reject unconverged windows after eight passes. Split the window first, then split a single structural step on integer line ticks, up to four levels. Commit only after **both** halves succeed. Soil landing, slip, relaxation, foot release and event records from rejected trials cannot advance accepted history. Crossings are interpolated only after acceptance. A manufactured failure test compares recovery to manual subdivision.

The partitioned method retains the existing microsecond force evaluations and the full structural contact solver. Solving 1,884 structural coordinates implicitly at every microsecond would remove the rate separation. The reduced monolithic comparison below tests the chosen approximation.

## Energy and momentum

[Accounting](../fem/coupled/study.py) keeps separate walker, line, ring, frame and guy kinetic and gravitational terms, webbing, rubber, both relaxing branches, leash, leg, beam, strand and foundation storage. The frame-only mass assembly separates guy kinetic energy including its attachment terms. Gravity uses the original subsystem datums throughout each run. Accumulate branch powers, active leg power, midpoint Rayleigh loss and the existing Coulomb slip work. The residual is

    ΔE_mechanical + D_rubber + D_web + D_Rayleigh + D_friction − W_active.

No interface term is added to that expression. At each exit the microstep power integral W_plate should cancel W_line. Separately compute the work W_discrete = Q̄_applied · Δq of the impulse Newmark update. A time-varying load and velocity have a covariance that a single mean force cannot retain. The projection residual W_discrete − W_plate includes this quadrature error and the much smaller fixed-point error. It can inject or remove energy. For diagnosis sum the line integration residual, each structural residual against discrete work, the projection terms and the two-sided work sums. This reproduces the global residual without adjusting any energy. Soil spring unloading and the first-order friction estimate remain in the structural residual.

For linear momentum project Mv onto uniform translations and include the eliminated ground mass rows, m_segment v_adjacent/6 per strand. External impulse uses the corresponding anchor force, terminal half weight and eliminated inertia, underside and wall reactions, all gravity, walker guide and the resultant of −Cv. The reduced Rayleigh operator can carry net force. The line uses kick-consistent trapezoids and the structures use the same endpoint averages as the momentum equation. No tower-to-line force appears in the global external sum.

![Subsystem energy changes and signed closure](../fem/results33a/figures/balance.png)

## Verification and sensitivity

[Fast tests](../fem/test_coupled.py) · [Oscillator grid](../fem/results33a/oscillator.csv) · [Archive checks](../fem/results33a/audit.csv) · [Common-clock differences](../fem/results33a/sensitivity.csv)

The [reduced test](../fem/coupled/verify.py) places a unit line mass on a unit spring connected to a grounded flexible support of mass m and stiffness k, with terminal mass 0.1. Start at displacement (1,0) from rest. For M = diag(1,m+0.1) and K with rows (1,−1), (−1,1+k), use the exact cosine solution from M-orthonormal eigenvectors and an independent monolithic DOP853 integration. The partition uses the production structural block, eight scalar Verlet substeps, quadratic motion and terminal reaction. Across the nine pairs m,k ∈ {0.01,1,100}, compare over two periods of the fast mode. The monolithic maximum position difference is below 10⁻¹¹. At 200 steps per fast period the largest partitioned position error is 0.000369 and relative energy deviation below 0.000072. For m = k = 1, position errors at 50, 100 and 200 are 0.00298, 0.000747 and 0.000187. The support temporarily holds 90.8% of the energy. Stability here is conditional on resolving the fast mode and on the Verlet stability limit. The benchmark cannot bound long sequences of unilateral events.

The fixed and moving support tests compare 1,000 microsteps against the original FEM 3.1 integrator. The prescribed-force test uses 3.2 endpoint wrenches with the changing arm and compares the Newmark displacement. A random non-planar motion independently checks position, velocity, acceleration and eccentric power against the tower adapter. Further tests induce friction return, takeoff, relaxation and a rejected second-tower solve. A deliberately biased potential checks rejection even when the force iterations converge. The [restart study](../fem/coupled/restart.py) serializes the states and modified Newton matrices after 0.30 s, rebuilds sparse factors and obtains identical line and tower states over 20 further steps in standing, both-branch and entry runs. The standing and both-branch runs already contain irreversible slip. Initial dynamic residuals are below 1.55 × 10⁻⁷ N on the line and 5.69 × 10⁻⁶ N or N m in the structures, with position discrepancy below 3 × 10⁻¹³ m.

The fast suite has 66 passing tests across seven modules. Before extending the histories, 0.30 s trials covered standing with and without release, both branches, entry and a B release. The retained B case ends at 0.30 s. It exercises the second layout and gives a 0.074 J maximum imbalance. It does not rank layouts.

### What changes with temporal resolution?

Each row is a six-second D standing release with elastic line laws and baseline damping. W is the length of one iterated window. Internal structural boundaries are retained in a longer window. The same converged equations apply, so changing W alone tests iteration and trajectory sensitivity. H controls the polynomial resolution. There is no separate coarse interpolation across the window endpoints.

| Run | n | Line µs | H / W µs | Leash kN | VM A MPa | Work A J | Max absolute global error J |
|---|---:|---:|---:|---:|---:|---:|---:|
| coarse | 16 | 2 | 500 / 500 | 3.008 | 38.52 | 129.08 | 1.900 |
| micro | 16 | 1 | 500 / 500 | 2.341 | 40.35 | 129.57 | 0.952 |
| group | 16 | 2 | 250 / 500 | 2.574 | 39.09 | 114.33 | 0.797 |
| window | 16 | 2 | 500 / 1000 | 2.508 | 36.36 | 122.39 | 1.421 |
| half | 16 | 2 | 250 / 250 | 2.828 | 38.53 | 84.52 | 0.437 |
| standing | 32 | 1 | 500 / 500 | 2.156 | 44.89 | 101.74 | 1.224 |
| fine | 32 | 1 | 250 / 250 | 2.204 | 44.04 | 106.08 | 0.436 |

* At fixed H and W, halving the line step at n = 16 reduces the line-only error from 0.083 to 0.038 J. At fixed W = 500 µs the structural refinement reduces the maximum per-side projection error from 0.166 to 0.045 J. On the primary 32 mesh, halving H and W changes the corresponding error from 0.407 to 0.116 J.
* At H = 250 µs, halving W alone changes A's net work by 29.8 J. At H = 500 µs the difference is 6.7 J. Near-identical engagement times coexist with substantial later wave differences. For standing versus fine the A vector RMS difference on 1 ms means grows from 43 N in the first 0.3 s to 464 N over six seconds, while the COM RMS difference is 10.6 mm. Unilateral engagement, dispersive waves and repeated changes in contact make long trajectories sensitive even to small differences in iteration history.
* The 32-interval peak pair VM changes by less than 0.1 MPa on structural refinement, but the governing side switches. Transverse travel at B grows from 6.74 to 9.54 mm. A loses all underside contact briefly in coarse and retains at least 58% in standing. The smaller energy errors support improving time integration. They give no evidence of convergence of individual late loads, rocking or slack durations.

For the baseline runs the regression thresholds are 2.5 J global error (about 0.1% of standing elastic energy), 0.001 N s momentum and interface impulse error (about one millionth of a second of a 1 kN pull), and 10⁻⁸ W or J for independent power and work cancellation. Use 5 J as a screening threshold for the more demanding zero-viscous-loss controls. These are numerical screens for this installation. The raw ENU movie coordinates are float32, so the archive audit allows 5 µm at site coordinates near 105 m. The double-precision work check uses recorded velocities to recover increments. The primary maximum fixed-point work discrepancy is 1.10 × 10⁻⁸ J per step and its per-side absolute sum stays below 1.39 × 10⁻⁶ J. No force peak is accepted solely on a balance test. In the primary standing run the maximum Newton residual is 0.001 N or N m, the maximum mean wrench discrepancy 1.72 × 10⁻⁵ N or N m, cumulative impulse discrepancy 1.59 × 10⁻⁷ N s, power discrepancy 3.64 × 10⁻¹² W and global momentum residual 6.21 × 10⁻⁶ N s. The line-only integration residual peaks at 0.087 J and the largest individual tower residual at 0.3405 J.

![Step sensitivity and runtime](../fem/results33a/figures/convergence.png)

## Six-second comparison

The controls labelled matched freeze the dynamic line at the **same** initial exits throughout. The resulting simultaneous vectors drive the moving structures with the same generalized impulse quadrature. The rigid line side contributes zero boundary work. The original 3.2 standing input instead came from LC2 exits, filtered at 400 Hz, with the structures independently re-equilibrated to the recording. Compare the historical result as a separate reference. Standing uses n = 32 and 1 µs, entry uses n = 16 and 2 µs, both at H = 500 µs. Force peaks scan the entire Verlet record including terminal weight and inertia. Structural peaks scan accepted structural states.

| History | Engagement s | Ring vertical m/s at engagement | Peak leash kN | Peak A / B kN | Absolute inward A / B mm | VM A / B MPa |
|---|---:|---:|---:|---:|---:|---:|
| Standing 3.1 and 3.2 | 0.096958 | 31.82 | 2.368 | 4.391 / 4.313 | 87.3 / 87.9 | 57.4 / 65.4 |
| Standing matched | 0.096939 | 31.73 | 2.595 | 4.421 / 4.204 | 75.0 / 74.9 | 50.8 / 52.6 |
| Standing coupled | 0.096938 | 31.73 | 2.156 | 4.004 / 3.852 | 50.3 / 48.0 | 44.9 / 44.2 |
| Entry 3.1b and 3.2 | 2.6881 | −0.85 | 3.31 | 4.854 / 4.754 | 68.7 / 70.8 | 38.7 / 40.3 |
| Entry matched | 2.7043 | −2.48 | 3.295 | 4.906 / 4.797 | 65.1 / 68.8 | 37.2 / 37.8 |
| Entry coupled | 2.6933 | +0.09 | 3.390 | 4.592 / 4.643 | 62.2 / 62.9 | 35.0 / 36.6 |

The historical entry pair uses the raw [3.2 vectors](../fem/results32/runs/b150.npy) before filtering. The standing walker reverses at 1.733 s, returns to an apex at 3.451 s, and reaches a second bottom at 5.170 s. Maximum descent is 3.903 m versus 3.892 m in matched replay and 3.901 m in 3.1. There are 72 engagements versus 106 matched and 104 historical. A 5 m/s approach brings 900 J, adds 158.3 J of active work, separates at 2.508 s and first loads the leash on ascent at +3.77 m/s. The subsequent bottom at 4.878 s is 10.28 m below takeoff. The matched bounce separates at 2.464 s. Changes in drive response and takeoff contribute to the later difference.

The 5 m/s case has the larger leash and attachment peaks. Standing produces larger stress amplitudes and accelerations. On the common 16/2 mesh conservative standing still exceeds entry in maximum VM (41.5 versus 36.6 MPa). At A, acceleration magnitude peaks at 315 m/s² standing and 65 m/s² on entry versus matched 390 and 94. Local rigid-plate accelerations remain sensitive to bandwidth. The A head amplification relative to a static tangent response drops from 1.14 to 0.62 standing but rises from 1.00 to 1.09 on entry. The standing brace factor drops from 1.88 to 1.46. Each ratio uses the peak absolute response increment divided by the peak absolute initial-tangent response to that run's own mean force increments. The denominator therefore changes too.

[Standing forces and spectra](../fem/results33a/figures/standing_forces.png) · [Entry forces and spectra](../fem/results33a/figures/bounce_forces.png) · [Entry histories](../fem/results33a/figures/bounce_motion.png) · [Band peaks](../fem/results33a/spectra.csv)

A fixed termination reflects with zero velocity. At a flexible exit, motion changes the incident cable stretch and the reflected disturbance. Standing first engagement changes by less than a microsecond in the matched pair, consistent with the earlier short-time centre and junction reflections. [Differences along the backbone](../fem/results33a/figures/reflections.png) show the returning disturbance. On the 0.5 ms clock the difference of the mean A force vectors first exceeds 1 N at 55 ms. Ring vertical speeds first differ by over 0.01 m/s at 82.5 ms and by over 1 m/s at 106 ms. These are threshold measurements with a distributed source. Over six seconds A receives 2,442.1 J and returns 2,340.3 J, while B receives 2,423.7 J and returns 2,332.4 J. These gross values integrate positive and negative power separately and include reversible preload work. They are not incident and reflected wave energies. No single reflection coefficient can be identified from these transients.

Vector spectra use interval means, mean removal, a Hann window and twice the norm of the component FFT divided by window sum. At six seconds the spacing is 1/6 Hz. At A, the standing 2–10 Hz peak stays at 4.17 Hz, but the leading 10–30 Hz bin shifts from 13.00 matched to 12.83 coupled (10.67 in 3.2). The root sum of squared amplitudes in (10,12.5] Hz around the 3.2 bending family falls from 133 to 97 N, with 111 N on refinement. On entry it rises slightly from 43 to 45 N even as the leading 10–30 Hz bin moves from 14 to 12 Hz. Changes in timing and phase matter. Finite window peaks cannot establish a changed natural frequency. Interval averaging alone provides limited rejection above Nyquist.

![Power and cumulative work](../fem/results33a/figures/exchange.png)

### Material locations, guys and foundations

Use the [3.2 recovery](../fem/dynamics/results.py) with continuous section envelopes, 16 material generators per tube end and the same three-point rainflow convention including half cycles. In [fibres.csv](../fem/results33a/fibres.csv), **range** always follows the earlier standing maximum-range material point for that layout and side, **brace** follows X34V chord 3 at 7.100 m, and **critical** follows the largest range found in the current record.

* On A's H34V 4 m chord 2, segment 1, end 1 at 315°, the signed range changes from −43.55 to +25.99 MPa in matched replay to −34.62 to +16.84 MPa coupled. The half-range falls from 34.77 to 25.73 MPa. The 3.2 value was 45.06 MPa. The new largest amplitude on A is 32.57 MPa on an H34V end brace.
* A's fixed X34V brace amplitude falls from 26.08 to 18.31 MPa, yet cycles of range ≥5 MPa increase from 108 to 125. Refinement gives 99. Entry gives 10 versus 38.5 matched. These are preliminary unfiltered counts without a fatigue model.
* [Upper guy A2](../fem/results33a/guys.csv) is slack at the tower for 3 ms standing, versus 37 ms matched and 62 ms historically. Along that strand any interval is slack for 100 ms coupled. Entry gives 22.5 ms at the tower and 197 ms anywhere. These durations use accepted right-end states.
* A's standing tilt falls from 8.10 to 5.10 mrad and corner lift from 1.37 to 0.65 mm versus matched. Peak horizontal base movement is 3.15 mm while the most travelled patch slips 27.4 mm cumulatively. Coupled entry maintains contact on both plates and B's maximum additional slip is 0.0093 mm. The ideal soil law remains a major source of uncertainty.

[Deformed line and corner lift](../fem/results33a/figures/geometry.png) · [Material losses and guy histories](../fem/results33a/figures/materials.png)

### Provisional material branches

Only compare branch effects at common n = 16, 2 µs. Use the existing unilateral relaxation rule with (K, τ) of (700 N, 80 ms) for rubber and (120 kN, 1 ms) for webbing. The spring branches can change loading stiffness and phase. All values are illustrative.

| Standing | Rubber / web loss J | All physical losses J | Net A / B J | Peak leash kN | Largest VM MPa |
|---|---:|---:|---:|---:|---:|
| Elastic | 0 / 0 | 261.5 | 129.1 / 155.6 | 3.008 | 41.5 |
| Rubber | 461.6 / 0 | 646.8 | 91.2 / 104.7 | 2.600 | 40.3 |
| Web | 0 / 675.5 | 833.2 | 83.4 / 82.7 | 2.561 | 39.8 |
| Both | 243.1 / 575.6 | 917.7 | 66.6 / 45.7 | 2.466 | 39.0 |

The 32/1 standing run dissipates 166.0 J through Rayleigh damping and 16.4 J through soil sliding. The matched structures dissipate 753.3 J and the historical pair about 1,490 J. Entry dissipates 10.67 J coupled versus 42.69 J matched. The attenuation hypothesis is supported for repeated structural work under these assumptions. It fails as a general rule for every local measure, as illustrated by the entry leash maximum, A's entry amplification and the brace cycle count.

## Failed control and recovery

Removing the provisional Rayleigh operator leaves Coulomb friction active. This tests the structural integration without viscous suppression of short waves. The reduced oscillator is the fully conservative control.

**Reject the 500 µs unguarded zero-Rayleigh history.** All its force iterations converge. Its global energy error nevertheless reaches 220.35 J near the end. The line-only maximum is 0.067 J and the per-side work projection error stays below 0.163 J. Tower A alone reaches a 222.73 J structural error. This example shows why testing only interface cancellation or Newton convergence would have missed a serious instability.

An [independent reconstruction](../fem/results33a/guy_error.csv) uses the archived moving endpoints of every upper-guy interval. Sum ΔU − ½(f₀ + f₁) · Δd, with d the interval separation and f the tensile vector along it. For A3 the sum is +203.10 J, of which +202.22 J comes from intervals crossing zero tension. A trapezoid that straddles a kink in the tensile law can create work on unloading. Repeated slackening and retensioning with appreciable unresolved kinetic energy can accumulate this error. The reconstruction uses rounded positions and translated endpoint work, so it diagnoses the dominant term without exactly decomposing every rotational contribution.

The solver now checks the local structural error Δ(U + G) + D_slide − ½(R₀ + R₁) · Δq before committing an otherwise converged window. The default 0.05 J threshold is a safeguard against large isolated errors (about 2 × 10⁻⁵ of the initial elastic scale). It is configurable and disabled only for the explicit unguarded diagnostic. The stricter adaptive experiment uses 0.01 J. The original damped runs predate this extra check. Their largest single-step structural ledger discrepancy is under 0.028 J, including the Newton residual. The check cannot stop the accumulation of many smaller errors. The full-record screen remains necessary.

The fixed 250 µs control reduces the maximum imbalance to 5.764 J, with −5.762 J at the end. The adaptive run bisects 4,231 failed steps, reaching 62 µs locally. Across 16,231 accepted steps the largest absolute structural error increment is 0.0099995 J. The final global error is −9.83 J. Both fail the 5 J screen. Local refinement removed the large positive burst in this trial but did not guarantee accuracy over six seconds. The cost of the adaptive experiment was 294 s versus 178 s for a uniformly halved step.

At H = 100 µs, the six-second zero-Rayleigh control passes the separate energy screen with 3.71 J maximum imbalance, below 0.008 J per side of projection error and 3.58 × 10⁻⁶ N s momentum error. It takes 296 s with 3.24 mean coupling passes. A and B receive 109.6 and 117.4 J net and dissipate 83.8 and 89.1 J through sliding. Peak VM reaches 59.2 and 48.5 MPa and each plate briefly loses underside contact. This is a warning about sensitivity to damping and contact. Both the step and the damping differ from the main 16-interval control, and there is no second passing zero-Rayleigh refinement for these peaks. I would use this result only as a sensitivity check. The three failed runs remain in the tables with an explicit FAIL verdict to document the limit of the method.

[Zero-damping diagnostics](../fem/results33a/figures/control.png)

## Performance and reproducibility

[Per-run timings](../fem/results33a/performance.csv) · [Repeated trajectories](../fem/results33a/benchmark.csv)

One process per simulation, one BLAS thread, AMD Ryzen 7 3700X. There were concurrent jobs on the machine. Times cover integration, accepted-state measurement and streamed geometry writes. They exclude installation, native compilation, final array packing, reductions and rendering. The line timer includes motion, wrench quadrature, copies and convergence checks. Newton counts are corrections per tower solve, including iterative sweeps. Coupling counts are passes per accepted structural interval, including the final line evaluation. Rejected trials cost wall time too.

| Run | Wall s | Simulated s / wall s | Line / structure / other s | Coupling mean / max | Newton mean / max | Rejections |
|---|---:|---:|---:|---:|---:|---:|
| standing | 250.3 | 0.0240 | 175.0 / 68.3 / 7.0 | 3.80 / 4 | 1.95 / 10 | 0 |
| fine | 247.7 | 0.0242 | 149.4 / 85.1 / 13.2 | 2.99 / 4 | 1.56 / 7 | 0 |
| coarse | 108.2 | 0.0554 | 42.3 / 59.7 / 6.2 | 3.10 / 4 | 2.42 / 19 | 0 |
| both | 108.1 | 0.0555 | 51.1 / 50.6 / 6.4 | 3.01 / 4 | 2.10 / 10 | 0 |
| bounce | 90.6 | 0.0662 | 41.2 / 43.2 / 6.3 | 2.99 / 3 | 1.55 / 10 | 0 |

Native Verlet, transport and structural residual loops avoid Python microstep dispatch. The effective tangent and terminal mass correction reduce repeated factorization and interface iteration. At n = 32 reducing H also reduced the average number of line integrations, largely offsetting the extra structural cost here. Large histories use sequential output and memory-mapped recovery. Initially a few NumPy views kept whole microstep wrench buffers alive. Copying just the retained rows reduced the coarse process high-water mark from 720 to 220 MiB and the standing run from 1,214 to 220 MiB. Repeating standing with the structural work guard took 213.6 s. Both repeats matched the original sampled fields and ledger byte for byte, with identical events. RSS is sampled through the end of stepping. The [repeat check](../fem/coupled/benchmark.py) includes the complete archived ledger and event sequence. Absolute runtime comparisons are subject to concurrent load.

## Reproduction

Use the [FEM requirements](../fem/requirements.txt), C++17, Eigen, Pillow and FFmpeg with libx264 as in 3.2. Run from the repository root. Retain the resolved installation exports and ignored D equilibrium from 2.1. The 3.2 fibre table defines the common probes. The figure comparison additionally uses DA and DB standing and b150 NPZs from 3.2. Previous studies are read-only inputs. The Git deliverables include the code, report and compact CSVs. The large fields and media under `fem/results33a/{runs,figures}` are local and ignored. Allow about 12 GiB of working storage. Each named run replaces its own files.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem33mpl
python3 -B -m unittest -v fem.test_fem fem.test_foundation fem.test_intermediate fem.test_fall fem.test_bounce fem.test_dynamics fem.test_coupled
python3 -m fem.coupled.verify
python3 -m fem.coupled.restart
python3 -m fem.coupled.study --seconds .3 --output /tmp/short33 hold coarse both bounce standing B
python3 -c 'import json; print(*json.load(open("fem/coupled/cases.json"))["cases"],sep="\n")' |
  xargs -P 3 -n 1 python3 -m fem.coupled.study
python3 -m fem.coupled.results
python3 -m fem.coupled.audit
python3 -m fem.coupled.figures
python3 -m fem.coupled.movie --ffmpeg "$HOME/miniconda3/envs/freecad_env/bin/ffmpeg"
for case in coarse standing; do
  python3 -m fem.coupled.study --output /tmp/benchmark33 "$case"
done
python3 -m fem.coupled.benchmark /tmp/benchmark33
```

Choose unused scratch paths for verification and repeats. The last two commands compare same-machine runs. Timing and memory will be remeasured with the current implementation. The small memory values should now occur in both columns. The archive audit prints energy failures and stops on unexpected failures. The deliberately retained diagnostic rows are labelled in the case specification. Always inspect the verdict as well as solver convergence.

[Study specification](../fem/coupled/cases.json) selects the original bounce source, layout, hardware allowance, duration and solver overrides. A `line` object overrides source parameters including the relaxation coefficients and leg drive. The solver's `step_us` is H. The line's `step_us` is the Verlet tick. Use integer ratios, even line subdivisions and an integer number of windows. Use `--config` and `--output` to isolate alternatives. The supplied reducers and figures target the named study and standard geometry. A custom driver can consume each accepted interval directly.

```python
from fem.bounce.study import cases
from fem.coupled.line import install
from fem.coupled.solver import Options, Solver

towers, line = install(cases()["both"], layout="D")
system = Solver(towers, line, Options(step_us=250, damping=0.01))
for accepted in system.step():
    history, wrench, line_power, boundary = accepted.data
```

Each accepted boundary has axes time, position/velocity/acceleration, A/B and local component. Wrench columns are ENU force, generalized moment, spatial moment and plate power. The returned line and structural states include the internal histories needed for the next window. Save the solver only at an accepted window boundary. The restart example uses local trusted Python objects and is version dependent.

### Local data dictionary

* `run.json` records settings, installation, events, equilibrium residuals and timing. `ledger.npz` uses double-precision SI with an initial row and then one row per accepted step. Use `time` and `dt`, particularly after bisection. `load` and `moment` are end samples, `mean` is the applied step-average force, `impulse` the integrated line reaction on the towers. `mismatch` has six generalized components per side. `power` and `support` are end powers. `power_error` is the largest absolute sum at any microstep within the interval.
* `line_J` columns are walker K,G, line K,G excluding the ring, ring K,G, elastic web and rubber, web and rubber branches, leash and leg. `structure_J` has a side axis then frame K, guy K, frame U,G, guy U,G and soil U. The signed residuals include `global_error`, `line_error`, `tower_error`, `projection`, `momentum_error` and `impulse_error`. Positive energy drift denotes artificial gain. Cumulative `received`, `returned`, `to_plate`, `to_line`, `discrete`, `muscle`, `web`, `rubber`, `damping` and `friction` use joules.
* [read](../fem/coupled/results.py) maps raw float32 `q`, `output` and `position` as time × side × structural coordinate, time × side × packed 3.2 output, and time × line node × site coordinate. `A.npz` and `B.npz` contain signed traces in MPa, LTU head motion in mm, guy tensions in N, tilt in radians and corner lift in metres. The film uses equal physical scales, schematic widths and walker, a straight leash connector even when slack, and separate oblique views of frame motion ×20 relative to release. Playback at 30 fps and quarter speed can alias rapid vibration.

## Independent assessment

I would use this solver for exploratory comparisons of energy pathways, early timing and broad response envelopes, with matched one-way controls and explicit temporal refinement. The independent oscillator, subsystem limits, rest test, restarted contact histories, reciprocal work and momentum checks support that use. The main finding is robust in direction for the tested D examples. Moving supports substantially reduce sustained structural energy input. The magnitude depends strongly on the reference history.

I would keep late individual peaks, exact cycle counts, guy unloading, loss of bearing, high-frequency phase and small differences between configurations open. Run more than one line mesh and integration clock, report the spread, and reject histories that fail the energy screen. The nominally conservative highline retains terminal-tangent chart extrapolation, ideal release, a fixed ring label and a vertical guide. The reference structural inertia, contact law, stiffness at low guy tension and provisional viscous and relaxation laws need independent measurements. This calculation establishes neither equipment capacity nor fatigue life, terrain clearance or a design load.
