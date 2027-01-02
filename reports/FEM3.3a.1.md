# FEM 3.3a.1 — Discrete work of structural guys

**The discrete gradient removes the slackening instability. The 500 µs zero-Rayleigh control still fails.** Reconstructing the [3.3a](FEM3.3a.md) failure gives a 220.350 J maximum global imbalance. A3 gains 202.223 J on switching intervals alone. With the new rule its net error over all intervals is −2.24 × 10⁻¹² J. The new history loses 7.53 J globally, including a −7.10 J defect in the two underside shear accounts. Keep the energy screens.

[Balances](../fem/results33a1/balance.csv) · [Work per strand](../fem/results33a1/work.csv) · [Per interval](../fem/results33a1/intervals.csv) · [Structural sources](../fem/results33a1/sources.csv) · [Wall separation](../fem/results33a1/walls.csv) · [Response](../fem/results33a1/response.csv) · [Physical tensions](../fem/results33a1/guys.csv) · [Motion](../fem/results33a1/motion.csv) · [Matched differences](../fem/results33a1/pairs.csv) · [Timings](../fem/results33a1/cost.csv) · [Local figure set](../fem/results33a1/figures/integration.pdf)

## Why the trapezoid can add energy

Let d point from the tower towards ground on each interval, l = ‖d‖, n = d/l, L the unstretched length and e = l/L − 1. T is the physical tension and U = L ∫₀ᵉ T(s) ds, zero in compression. Use Δ for final minus initial and bars for arithmetic means. With constant M and impulse Newmark,

    Δq = H v̄
    M Δv / H + C v̄ + R∗ = Q̄
    ΔK + H v̄ᵀ C v̄ + R∗ · Δq = Q̄ · Δq

The last line follows by dotting with Δq. The old rule uses R∗ = R̄. Positive ΔU − work adds mechanical energy. For freely translating endpoints with f = T n and c = n₀ · n₁,

    δ = ΔU − f̄ · Δd
      = [ΔU − T̄ Δl] + (1 − c)(T₀ l₁ − T₁ l₀)/2.

For a straight crossing from extension −a to +b, a,b positive, k = EA/L, ΔU = kb²/2 and the trapezoid does kb(a+b)/2. **Engagement loses kab/2. Release gains kab/2.** At fixed excursion s = a+b the maximum magnitude is ks²/8 at a = b. Thus the leading scale is EA H² v_axial²/(8L) for almost uniform relative speed. For smooth taut response the bracket is −T″(l_mid) Δl³/12 to leading order. Both terms vanish at exactly constant length. For small rotations 1 − c ≈ H² ‖v_transverse‖²/(2l²). A moving attachment adds the discrepancy between endpoint-vector and generalized work. Even constant-length motion can test that map.

Crossing phases, velocities and counts need not match on loading and unloading. The signed errors can accumulate or conceal one another. Halving L doubles k and approximately halves particle mass for fixed line density, raising the axial wave frequency scale as 1/L. At fixed local relative speed this aggravates a crossing. For a smooth field the neighbouring relative speed itself scales with L. There is no universal aggregate mesh power law. Short unresolved waves, repeated crossings and errors in event times all matter.

![Point mass, work sign and time refinement](../fem/results33a1/figures/element.png)

## Force and discrete transport

The [native step](../fem/dynamics/guy.cpp) uses

    g = (d₀ + d₁)/(l₀ + l₁)
    T∗ = ΔU / Δl    or    T(l₀) at equal lengths
    F = T∗ g

The difference of squared lengths gives g · Δd = Δl exactly. The forces on the two ends are equal and opposite, collinear with the midpoint separation. For free particles the torque about any origin using midpoint positions vanishes. The other term in Δ(x × mv), Δx × mv̄, vanishes as well. This establishes discrete linear and angular momentum balance for the isolated element. T∗ ≥ 0, and both endpoints slack imply F = 0. A releasing step can carry a positive mean with zero final physical tension. A large turn reduces ‖g‖, reaching zero for exact reversal at constant length. Exact work alone cannot resolve the path or an interior opening with taut endpoints. Collapsed intervals and out-of-chart trials are invalid.

The secant is the integral average of T over the strain interval. Sort the two strains and include the slack portion with zero integrand in the full denominator. For linear EA use the positive triangular or trapezoidal area. On each intersected cubic panel of width w the integral is exactly w[T(mid) + w²T″(mid)/24] with strain derivatives. This also covers linear panels. It avoids subtracting two nearly equal potentials and retains the original chart limits. The physical [endpoint kernel](../fem/dynamics/residual.cpp) still supplies every reported tension, stored energy, stress and static tangent.

For the first segment write the attachment as x + r(θ), with installed arm r₀, S = [θ]×, u = θ · θ and r = r₀ + a(u) S r₀ + b(u) S² r₀. Here a = sinc(√u), b = (1−cos√u)/u. Apply Δ(AB) = Ā ΔB + ΔA B̄ recursively, including ΔS² = S̄ ΔS + ΔS S̄. For z = a,b use Δz = z[u₀,u₁] (θ₀+θ₁) · Δθ with the scalar divided difference. The resulting linear map D has D Δθ = Δr to working precision. For |Δu| ≤ 10⁻⁶ use the midpoint derivative, with a series near zero. The truncation in the derivative is O(Δu²). In the limit D = −[r]× J_left. The mean rotational resistance is Dᵀ(w/2 − F), where w is the positive potential gradient for the segment's weight. This transports the half weight consistently too. The full structure has fixed reference inertia, supports, offsets, external forces and damping. No exact global rotational invariant is asserted for it.

For a free endpoint define s = l₀ + l₁. The derivative holding d₀ fixed is

    ∂F/∂d₁ = (T∗/s) I + (T∗′ − T∗/s) g n₁ᵀ
    T∗′ = (T₁ − T∗)/Δl → T′(l₀)/2

Away from a kink this follows by differentiating the quotient. A coincident zero-extension pair has one-sided limits. For a generalized relative map B∗ the derivative of B∗ᵀF includes (∂B∗ᵀ)F and B∗ᵀ(∂F/∂d₁)B₁. It can be nonsymmetric. The [tower tangent](../fem/dynamics/model.py) differences the entire corrected residual in the existing sparse column groups, including the derivative of transport. Refreshes use ±3 × 10⁻⁸ in each coordinate, giving a centred approximation at kinks. The [solver](../fem/coupled/solver.py) retains modified Newton and the initial effective factor. It adds twice the difference between the new and trapezoidal guy resistance to the doubled residual. The old endpoint remains physical for the next step. The work guard uses this same correction dotted with Δq/2. The [ledger](../fem/coupled/study.py) corrects the eliminated anchor impulse, keeping terminal inertia and support power unchanged. No correction is added to measured global energy.

The method is symmetric in the endpoints and consistent with Tn. Smooth mean-force error is O(H²), giving second-order motion for the isolated smooth problem. A crossing can have O(H) mean-force error, or O(H²) impulse error, compatible with second order for finitely many isolated events. Dense switching, dry friction and multirate projection preclude extrapolating this argument to all tower peaks. Energy bounds the speed of a conservative positive-mass system with potential bounded below. It does not bound phase error or ensure Newton convergence. Exact event splitting is attractive for a scalar piecewise oscillator. In two moving towers every split restarts the line and contact trials. The 3.3a adaptive reference used 4,231 splits and still reached 9.83 J imbalance. The local discrete gradient avoids event searches, with the original retry logic available for difficult steps.

## Independent tests

[Small models](../fem/coupled/transition.py) use the production Block and packed residual. [Assertions](../fem/test_transition.py) compare against analytical work, an independent SciPy chart primitive, arbitrary rotation increments, a 90° turn at fixed length, near-equal lengths, chart limits and the tangent above. The full directional difference uses ±2 × 10⁻⁶ along a seeded direction. The derivative comparisons allow 2 × 10⁻⁶ relative error plus 2 × 10⁻⁵ absolute for the rotating assembly or 0.005 N/m on the steep chart.

For one mass start at zero extension with outward speed V, constant outward force P = 0.6mωV and ω² = k/m. The tensile arc is x = (P/k)(1−cos ωt) + (V/ω) sin ωt. At t₁ = [2π−2 atan(mωV/P)]/ω it reaches zero at −V. Continue with x = −Vτ + Pτ²/(2m) for τ = t−t₁ until τ = 2mV/P. Repeat this exact event solution and include −Px in energy.

* [Three-cycle grid](../fem/results33a1/transition.csv) covers (kg, N/m, m/s) of (1, 1000, 1), (0.1, 400000, 5) and (12, 500, 0.25), with steps from 18.9 µs to 23.4 ms. At 50, 100 and 200 steps per period the first case has maximum errors 0.853, 0.214 and 0.0534 mm. Orders are 2.00 and 2.00 to two decimals across the scaled cases. Maximum corrected drift is below 2.2 × 10⁻¹⁰ J with a 10⁻⁹ N solve tolerance and at most five corrections. Over 100 cycles at 50 steps the maximum drift falls from 0.00310 J to 3.29 × 10⁻⁹ J. Position still deviates by 28.7 mm.
* [Free pair](../fem/results33a1/rotation.csv) uses two 1 kg particles 1.02 m apart, k = 1000 N/m, opposite transverse speeds √10.2 m/s and an inert slack tail to the centre. Over 500 steps of 4 ms with 10⁻¹⁰ N tolerance the maximum changes are zero linear momentum, 2.64 × 10⁻¹¹ N m s angular momentum, 1.65 × 10⁻¹⁰ J energy and 3.34 × 10⁻¹³ m length.
* [Distributed test](../fem/results33a1/distributed.csv) starts a 4 m, 1 kg/m strand at 10 N preload with EA = 1000 N, a cosine unloading velocity of 1 m/s at the mobile end and constant end load. At 1.25 ms over one second, 4, 8 and 16 intervals give 20, 86 and 256 corrected switches. Maximum drift stays below 2.5 × 10⁻¹¹ J versus 0.000139, 0.00164 and 0.00239 J previously. Halving the step keeps corrected drift below 4 × 10⁻¹¹ J. The peak changes from 43.5 to 53.8 N across the coarse-clock meshes.
* [Restart](../fem/results33a1/restart.csv) after 0.30 s of standing, relaxation and bounce reproduces 20 more steps exactly, including irreversible history. The held six-second D control has zero structural motion and maximum global error 2.68 × 10⁻⁹ J. The suite also exercises failed solves, rollback, forced bisection and an intentionally biased energy.

## Tower controls and failure diagnosis

Twenty new runs cover six seconds each. Keep the 3.3a LC2 cut, seating and standing sequence, splice allowance, 600 N nominal installation, 8 structural intervals per guy, frame mesh, moving exits, prestressed Rayleigh matrix, return map, relaxation constants and clocks. D has six upper and four intermediate guys per tower. B has six upper guys. All runs are bidirectional, one structural step per window. The 16 and 32 counts below are **highline intervals per section**. The baseline damping targets 1% at 5 and 80 Hz. Zero Rayleigh retains friction. All new runs keep the 0.05 J per-tower local rejection check and the original Newton, coupling and subdivision tolerances. Apply the full-record absolute global limits of 5 J without Rayleigh and 2.5 J otherwise. Every FAIL row is diagnostic only.

The original 500 µs diagnostic had disabled the local guard. To preserve the safeguards I reproduced that failure by rebuilding the balance from the existing six-second mechanical fields and re-evaluating every interval from the archived coordinates. **Archive** is this reconstruction. Its geometry is float32, so its work split is approximate. **Old** denotes new guarded runs of the original trapezoid. Identical starting configurations and nominal clocks can produce different subdivisions. All new histories preserve double-precision coordinates for the audit.

| D standing, zero Rayleigh | H / line µs | Max global J | Final J | Max single tower J | Guy gain / loss J | Screen |
|---|---:|---:|---:|---:|---:|---|
| Archive | 500 / 2 | 220.350 | +195.072 | 222.731 | see A3 below | FAIL |
| Old | 500 / 2 | 5.211 | −5.197 | 3.234 | +37.91 / −35.99 | FAIL |
| Gradient | 500 / 2 | 7.539 | −7.527 | 5.505 | ±1.37e−7 | FAIL |
| Old | 250 / 2 | 5.764 | −5.762 | 3.687 | +6.78 / −6.92 | FAIL |
| Gradient | 250 / 2 | 6.434 | −6.433 | 3.541 | ±2.70e−7 | FAIL |
| Gradient | 500 / 1 | 9.886 | −9.881 | 6.047 | ±1.36e−7 | FAIL |
| Gradient | 250 / 1 | 7.048 | −7.048 | 4.893 | ±2.69e−7 | FAIL |
| Old | 125 / 1 | 3.098 | −3.089 | 1.794 | +5.72 / −5.63 | pass |
| Gradient | 125 / 1 | 3.667 | −3.666 | 1.891 | ±5.41e−7 | pass |

The highline mesh here is 16. The 125 µs step needs a different line clock because it is not divisible by 2 µs. The additional 500 and 250 µs runs at 1 µs isolate this change. Signs are summed **before** cancellation over intervals and steps. The largest absolute corrected work defect on any single guy interval and step is 1.45 × 10⁻¹² J. Repeated floating-point differences explain the increase in gross roundoff with step count.

![Control failures and cumulative guy defects](../fem/results33a1/figures/balance.png)

Archived A3 switches 5,696 times across eight intervals. Engagement contributes −1,446.123 J and release +1,648.345 J. The corresponding purely axial terms are −1,436.783 and +1,639.545 J. Across all steps geometry and offset add a net 0.343 J to the axial result. Total A3 gain and loss are +1,665.687 and −1,462.582 J. The net +203.105 J and the peak global error occur on different accounting bases, so their difference is not a residual source. In the corrected 500/2 run A3 switches 2,128 times. The opposite signed errors are each about 3.61 × 10⁻⁹ J. Its maximum physical tension at the tower is 1,010 N. The maximum algorithmic scalar over the whole strand is 1,002 N.

The [audit](../fem/coupled/audit331.py) replays the accepted sequence through isolated frame and foundation rows, including the original contact history. The normal-only evaluation omits wall rows and sets shear to zero for accounting. A separate wall evaluation closes the split. No such changes enter dynamics. Use ΔU + ΔG + D_slide − R∗ · Δq per subsystem. For a sticking tangential spring with constant reference and linear translation the trapezoid is exact. During slip the reference changes. Even with linear translation the right-end traction times plastic slip differs from the mean traction dotted with the reference shift. On opening, shear storage may disappear without a corresponding sliding term. Landing interpolates a fresh reference. These effects and angular transport are included in the shear residual. The independent physical loss remains the original sum of μ times pressure, area and slip.

* At 500/2 the corrected two-tower defects are −7.0960 J shear, −0.1024 J normal, −0.00027 J walls and −0.00764 J frame including gravity. Physical sliding dissipates 110.43 J. The line-only maximum is 0.133 J and the largest per-side work projection discrepancy is 0.123 J. The guarded old guys supplied +1.920 J net, partly masking the −6.783 J shear and wall error. This and the changed trajectory explain why global error can **increase** despite solving the guy work problem.
* The remaining step discrepancy after subtracting the reconstructed restoring defects from the tower ledger is below 3.68 × 10⁻⁶ J throughout the new runs. This includes finite Newton tolerances and roundoff. Across all records the largest cumulative port work cancellation error is 2.85 × 10⁻¹³ J or less, mean-force versus microstep impulse mismatch below 2.30 × 10⁻⁷ N s and global momentum error below 7.07 × 10⁻⁵ N s. These checks do not detect errors internal to a tower.
* Both 125/1 controls pass, yet the maximum stress changes from 49.31 to 58.82 MPa, the largest head acceleration from 412 to 538 m/s² and A3's duration slack anywhere from 1.424 to 0.383 s. Both predict momentary complete loss of underside bearing. Neither passing result establishes convergence of those individual quantities.

## Damped response

The standing baseline uses 32/1, the provisional two-branch release and 5.00 m/s incoming bounce use 16/2. All rows here pass. Maxima are across both towers. VM is the section envelope. Amplitude is the greatest signed half-range at a fixed material generator using the 3.2 recovery. Slip is the greatest additional cumulative patch slip. Leash peaks scan every Verlet tick. Structural peaks and slack durations use accepted states and actual step widths.

| D case | H µs | Max global J | Rayleigh / sliding J | VM / amplitude MPa | Head acceleration m/s² | Slip mm | Leash kN |
|---|---:|---:|---:|---:|---:|---:|---:|
| Old standing | 500 | 1.224 | 166.0 / 16.4 | 44.89 / 32.57 | 317 | 27.43 | 2.156 |
| Gradient standing | 500 | 1.393 | 199.2 / 20.3 | 44.20 / 31.46 | 314 | 36.81 | 2.797 |
| Old standing | 250 | 0.436 | 176.1 / 15.7 | 44.90 / 31.96 | 332 | 30.64 | 2.204 |
| Gradient standing | 250 | 0.443 | 172.0 / 15.5 | 44.37 / 31.85 | 310 | 23.98 | 2.510 |
| Gradient standing | 125 | 0.195 | 187.3 / 17.5 | 44.37 / 32.27 | 327 | 25.14 | 2.275 |
| Old relaxation | 500 | 0.330 | 92.3 / 6.8 | 38.97 / 28.65 | 266 | 6.72 | 2.466 |
| Gradient relaxation | 500 | 0.258 | 96.4 / 6.9 | 34.84 / 25.48 | 263 | 5.20 | 2.468 |
| Old bounce | 500 | 0.0185 | 10.67 / <0.001 | 36.62 / 13.80 | 68 | 0.009 | 3.390 |
| Gradient bounce | 500 | 0.0116 | 8.17 / 0 | 34.38 / 11.84 | 52 | 0 | 3.174 |

![Tower A physical tension, stress, motion and global closure](../fem/results33a1/figures/response.png)

**Did the old numerical gain drive the damped response?** The evidence weighs against significant direct energy injection in baseline standing. At 500 µs the guys added 0.159 J and removed 0.191 J before cancellation, against 182.48 J of dissipation. At 250 µs their net was −0.0091 J. The eight intermediate guys each contributed less than 0.00012 J net in magnitude at 500 µs. The change in peak pair VM is under 2% at either clock. Yet changing the rule materially affects particular late loads, slip, cycles of engagement and energy transfers. At 500 µs the first leash engagement remains at 0.09694 s and the walker's descent changes from 3.903 to 3.904 m. Engagement count changes from 72 to 82. The peak leash force increases about 30%. Net plate work A/B changes from 101.7/91.4 to 110.5/114.7 J. Early A traction differences on common 1 ms means have 36.7 N vector RMS over 0.30 s, rising to 480 N over six seconds. The walker height RMS difference is 13.7 mm. A similar spread arises on halving H with the new rule alone (488 N and 14.9 mm). This prevents attributing the full change in a particular late peak to artificial work.

From 500 to 250 to 125 µs, corrected standing A head inward maxima are 51.3, 52.7 and 51.3 mm. B transverse maxima are 7.73, 6.30 and 11.83 mm. Maximum corner lift is 0.629, 0.644 and 0.643 mm. Minimum contact fraction stays at 58.3%. A3 is slack somewhere for 55.0, 28.75 and 36.38 ms. At 125 µs A and B receive 108.0 and 110.7 J. Stable-looking section envelopes coexist with continuing sensitivity of leash peaks and lateral movement.

With both provisional branches, rubber/web losses change from 243.1/575.6 to 239.3/549.8 J. The stress change is larger here than in elastic standing. On bounce, takeoff shifts from 2.50817 to 2.50792 s, first engagement from 2.69328 to 2.69317 s, and active input from 158.27 to 158.28 J. Both plates retain full bearing. The six-second walker height difference has 2.86 mm RMS. These are single-clock comparisons. In upper-only B the 500 µs baseline fails at 3.474 J. A 250 µs repeat passes at 1.516 J, with 34.63 MPa peak VM and 21.7% minimum contact. This exercises the alternate topology without ranking installations.

## Cost and reproducibility

![Cost, energy and local sensitivity](../fem/results33a1/figures/refinement.png)

Mean Newton counts are corrections per tower solve. Coupling counts are passes per accepted interval, including the last line verification. Old and new D standing at 500 µs average 1.95 and 1.92 Newton corrections (maxima 10 and 11), with 3.80 and 3.82 coupling passes. Wall time changes from 224 to 275 s. Corrected 250 and 125 µs runs take 268 and 364 s at 2.99 passes and 1.57 and 1.12 Newton corrections. At zero Rayleigh and 500/2, retries fall from 203 to 7, with up to 19 Newton corrections in both and about 3.94 passes. The corrected 125/1 control needs no retries and at most five corrections. Timing covers stepping, measurement and streamed writes including double coordinates, excluding installation, compilation, packing and offline audit. Jobs ran concurrently with variable contention. Treat timings as observed cost. The archive timing comes from 3.3a.

[Cases](../fem/coupled/cases331.json) use the existing source configurations. The coupled API now defaults to `Options(guy_rule="gradient")`. Use `"trapezoid"` to reproduce the earlier update. The 3.3a case file and its restart command explicitly retain the earlier rule. The separate 3.2 prescribed-history solver is unchanged.

Run at the repository root with the [existing dependencies](../fem/requirements.txt), C++17 and Eigen. Retain the installation exports and 2.1 equilibrium used by 3.3a. The historical comparison requires the unmodified local `fem/results33a/runs/undamped` archive. All new runs are independent of that failed history. Allow roughly 21 GiB for new results. Each case replaces its own output files. Large histories, audit caches and figures remain local and ignored. Each rejected history has a separate case directory and explicit verdict. The [four-page PDF](../fem/results33a1/figures/integration.pdf) and PNGs regenerate locally.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem331mpl
python3 -B -m unittest -v fem.test_fem fem.test_foundation fem.test_intermediate fem.test_fall fem.test_bounce fem.test_dynamics fem.test_coupled fem.test_transition
python3 -m fem.coupled.transition
python3 -c 'from fem.coupled.audit331 import SPEC; print(*SPEC["cases"], sep="\n")' |
  xargs -P 3 -n 1 python3 -m fem.coupled.study --config fem/coupled/cases331.json --output fem/results33a1/runs
python3 -m fem.coupled.audit331
python3 -m fem.coupled.figures331
```

All 74 tests passed. To reduce a subset, pass names to the audit and use `--combine` once all local audits exist. The reducer checks the original global thresholds independently and flags changes to the set of rejected histories. Its expected-failure list records this experiment only. Different compilers or small changes to iteration history can change late results. Reinspect the residual and local traces if verdicts change.

In the tables, work and interval gain/loss sum individual signed increments. Segment 1 starts at the tower. The `trap_` columns diagnose what endpoint quadrature would do **along the recorded trajectory**. Geometry includes moving-arm work. `max_algorithmic_N` always evaluates the discrete gradient scalar, including as a comparison on old trajectories. Physical extrema in guys.csv refer to the first interval unless prefixed with `any_`. Source gains and losses use step totals per side and term, with guys grouped by strand first. Walls.csv separates the wall share from the combined shear and wall entry. The motion table measures descent from the initial height. Takeoff time applies only to bounce. Force differences use 1 ms means from impulse increments. The early window is the first 0.30 s.

## Assessment for FEM 3.3b

**Proceed with screened, refined studies of damped response and energy pathways.** Use 250 µs with a 1 µs line clock and 32 intervals as a starting point for D standing, repeat at 125 µs, and vary the line mesh independently before interpreting local peaks. The zero-Rayleigh control at 125 µs is useful for detecting gross sensitivity. Its one passing corrected resolution is insufficient for ranking local forces or contact histories. Reject the coarser failed controls, including B at 500 µs.

The next numerical priority is work consistency of the foundation shear update through slip, unloading and separation. At 125 µs with zero Rayleigh it still contributes −3.656 J net. Individual positive increments coexist with the net loss. Other signed sources include contact activation, wall engagement, frame and eccentric gravity quadrature, line integration and the covariance lost when reducing varying support force and velocity to mean impulse work. Finite iteration tolerances contribute much less here. The selected method addresses the identified source in guys without changing stiffness, dissipation, installation or coupling. The data support neither a converged fatigue history nor a design load.
