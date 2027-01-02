# FEM 3.2 — Prestressed tower modes and one-way leashfall response

**The largest line pull did not produce the largest tower stress.** In the selected six-second replays, standing release produced 56.2 MPa with upper guys only (B) and 65.4 MPa with both levels (D). The 7.18 m/s entry produced 32.9 and 48.2 MPa respectively. These are maximum elastic tube-end von Mises values across both towers. The standing history repeatedly excites sway, bending and rocking. In B both plates briefly lose all underside contact. Even D reaches only 23% bearing on Tower A.

**Intermediate guys improve some responses and worsen others.** In the high bounce they cut A's peak absolute inward motion from 110.0 to 88.5 mm and corner lift from 1.85 to 0.33 mm, while increasing peak tube stress from 32.9 to 46.4 MPa. In the standing release they reduce A's inward peak by only 2.4%, with more transverse travel and higher bearing pressure. A stiffness change alone is an inadequate basis for choosing the layout.

These are **conditional numerical experiments**. The reflected waves came from fixed heads. Real moving heads could remove or supply considerable energy. The quoted forces, accelerations, soil motions and stresses have no experimental calibration and establish no design load, life or capacity.

[Response by case and tower](../fem/results32/response.csv) · [Material locations](../fem/results32/fibres.csv) · [Modes](../fem/results32/modes.csv) · [Amplification](../fem/results32/amplification.csv) · [Local figure book](../fem/results32/figures/study.pdf) · [Reproduction](#reproduction)

## Installation and linearisation

[The structural adapter](../fem/dynamics/model.py) reruns [FEM 2.1](FEM2.1.md) B and D using the exported 70° pit installation, aluminium properties, welded graph, rigid offsets and original static solver. Each tower has 244 beam segments and 122 independent frame nodes. The 3 m and 4 m H34V and 5 m X34V sections retain their respective tubes, joints and short split segments. Each base is recessed 300 mm. The upper exits rotate with the head, and intermediate loads act directly on four X34V chord nodes at 7.118 and 7.18409 m. The AB exits are 175 mm off centre in plan. ENU denotes east, north, up. L points horizontally towards the other tower, T is up cross L, U is up. L and T reverse at B.

1. Seat the frame under gravity, then install all active guys at the original 600 N nominal shortening (LC1). The six upper strands per tower retain EA 400 kN and 35 g/m. D adds four Half-Marathon strands at 48.5 g/m with the original monotone cubic law. The origin-to-1 kN branch is still poorly constrained.
2. Solve the installed line at 2 kN unloaded A-end axial tension (LC2). Lock the cut and apply the 72 kg walker via 36 kg (LC3). Carry forward accepted contact history. Reconstruct the interior nodes from the equilibrated weighted chains. Verify the unconstrained residual with the original gravity and pulls before adding any mass allowance.
3. For each modal branch hold its equilibrated ENU traction fixed, zero for LC1. For each transient branch start instead from LC3 for standing and LC2 for entry, and re-equilibrate the structure with the exact first vector of that recording. This includes the small change from the rigid source, ring and terminal quadrature. For example, standing A starts at (746.77, 2386.45, −407.03) N. No step from a mismatched standing preload is applied.
4. Include **0.10 kg per internal chord splice** at 3 and 7 m, 0.80 kg per tower. This configurable allowance for unlisted couplers is an assumption. Its gravity enters the final structural re-equilibration after the legacy sequence, so the FEM 2.1 cut and earlier slip history remain reproducible. The estimated 6.859 kg perforated head plate and 1.597 kg bottom plate with connectors are already included. The two 0.431 kg line hardware sets, ring and terminal half weights belong to the supplied pulls. No line inertia, walker mass, gravity load or line stiffness is added again.

The static frame formulation is suitable for the restoring forces. Its condensed guys, absence of an inertia operator and incremental spatial rotations required extensions for dynamics. [The residual](../fem/dynamics/residual.cpp) uses translations and rotation vectors θ relative to the installed frame, R = exp([θ]×) R₀. Spatial moments, including current lever arms, are pulled back by the transpose of the SO(3) left Jacobian. The AB load contributes −F and −Jᵀ(r × F) to the resisting residual. The derivative of the force arm remains even with prescribed F. This is a conservative dead force at a moving point.

For a tube of current length l and direction n, define hᵢ = Rᵢ n₀ − n. The inherited energy is

    EA (l−L)²/(2L) + (2EI/L)(h₁² + h₁·h₂ + h₂²) + GJ s²/(2L)

where h² means h·h and s is the antisymmetric relative twist measure in [Beams](../fem/beam.py). Small elastic strain and round cross-sections are assumed. For each of eight free-to-move intervals per guy, use strain l/L₀ − 1, force T ≥ 0 along n and potential L₀ ∫T dε. Slack intervals have zero force and tangent. Positive tension contributes both (dT/dε) nnᵀ/L₀ and T(I−nnᵀ)/l. Interior nodes have three translations, ground positions are fixed. The native implementation integrates the original polyester polynomials and stops outside their upper limit.

The 24 × 24 compression-only underside springs retain 150/50 MN/m³ normal/tangential stiffness and μ = 0.40. Each trial starts from accepted gap, tangential reference and accumulated slip. Interpolate landing, return trial shear to the Coulomb disk, release open cells and commit only upon convergence. [FEM 2.1 side samples](../fem/foundation.py) retain their 10 mm nominal gap, inclined normals, rotated surface offsets, interpolation weights and 30 MN/m³ penalty. Negative reported wall clearance means numerical penetration into a compliant spring. Centimetre-scale penetration calls the uncapped soil law into question.

For infinitesimal vibration freeze compression and stick on initially closed cells and omit open cells. There are 504–576 closed patches per tower, zero at the slip limit, no engaged walls and no slack initial intervals across the twelve modal blocks. Large cycles violate this active set. Differentiate the complete residual by centred differences of 3 × 10⁻⁷ m or rad with disjoint sparse column groups, including material, geometric, gravity, contact and transport terms. Symmetrise only the conservative tangent. Maximum skew relative to the largest entry is below 7 × 10⁻¹².

The consistent reference mass integrates linear axial and cubic Hermite transverse tube velocities by four-point Gauss quadrature, with linear sectional rotary inertia including polar inertia. Truss intervals use m[2,1 / 1,2] ⊗ I / 6 before endpoint constraints. Apply the installed rigid velocity maps on both sides of each mass block. Plate inertias approximate uniform squares with the stated total masses, head CG offset and bottom mass centred on its master. Gravity retains the original half-segment rule. The nonlinear runs keep this reference mass fixed. They omit changes of the inertia map and associated gyroscopic terms, an approximation for small frame rotations.

## Modes and forced response

[Full eigensystem implementation](../fem/dynamics/modal.py) · [Active sets, participation totals and errors](../fem/results32/eigen.csv) · [Spatial sensitivity](../fem/results32/spatial.csv) · [Resonance table](../fem/results32/resonance.csv)

Solve Kφ = ω²Mφ by dense symmetric definite decomposition for **every** mode of each independent tower, 858 in B and 942 in D. These are tower–guy–foundation frequencies. The one-way operator is block diagonal, so a mode on A has zero B displacement. Fully coupled modes could involve both towers and the highline. There were no nonpositive eigenvalues, rigid mechanisms or near-zero branches. The lowest mode has almost all its kinetic participation on the guy interiors. Between 310 and 387 modes per block fall below 600 Hz. Very high eigenvalues from short elements are numerical resolution scales.

| Standing tower | Lowest guy Hz | Transverse sway Hz | Longitudinal bending / rocking Hz | Strong head twist Hz | Vertical Hz |
|---|---:|---:|---:|---:|---:|
| B, A | 1.925 | 4.101 | 11.195 | 15.010 | 55.419 |
| B, B | 2.250 | 3.989 | 11.139 | 14.666 | 55.145 |
| D, A | 2.378 | 5.679 | 11.319 | 15.744 | 57.463 |
| D, B | 2.537 | 5.990 | 11.220 | 14.977 | 57.510 |

For the table take largest |point participation|/ω in 3–7 and 9–13 Hz for the two sway families and largest head yaw/ω for twist. Other mixed modes compete. For D on B the largest single unrestricted longitudinal modal flexibility is at 7.12 Hz but the summed head FRF peaks at 11.22 Hz. Base motion is strongly mixed with frame bending. D on A at 11.319 Hz has base tilt 0.0359 rad per unit mass-normalised coordinate and L point participation 0.2089. Rigid extrapolation of tilt through 12 m exceeds the actual head motion, indicating frame curvature. Examples with little head kinetic participation include local panel distortion near 153 Hz in D and 167 Hz in B on A. The automatic labels screen for guy share above 50%, local motion above 150 Hz with head share below 5%, yaw relative to lateral motion, vertical motion and substantial base tilt. They are descriptive and can change within a closely spaced family.

Use φᵀMφ = 1. For uniform free-coordinate translation r along each axis, Γ = φᵀMr and effective mass = Γ². For unit force at the actual exit use b = φᵀBᵀe with B the exit Jacobian. The latter is a point participation, distinct from base excitation. D on A, LC3 mode 25, has T Γ = −7.082 √kg, 50.16 kg effective and b = −0.1388 kg⁻¹ᐟ². Mode 52 has only 0.143 kg L effective despite its large point response. Signs depend on mode orientation. Total effective translation mass per direction is 74.96/74.77 kg for B and 77.40/77.20 kg for D, excluding the constrained ground share.

For output derivative C, sum (Cφ)b/(ω²−Ω²+2iζωΩ) at forcing angular frequency Ω. The complex archives cover 0–600 Hz with extra samples at eigenfrequencies and 0.02 Hz spacing through 30 Hz. Output maps cover head translations and rotations, four signed X34V fibre probes, every guy at the tower, foundation force and moment about the original base and plate rotation. Tables give the strongest sampled interior maximum per channel at 1% modal damping. A's standing L compliance falls from 20.42 to 16.85 µm/N, but its resonant value falls only from 464 to 433 µm/N. The T peaks are 1033 and 795 µm/N. Vertical peaks are 7.98 and 7.63 µm/N. These gains apply only to small harmonic loads.

![Modal flexibility and receptance](../fem/results32/figures/frequency.png)

[Other transfer functions](../fem/results32/figures/transfer.png) · [Mode shapes](../fem/results32/figures/shapes.png) · [Mode animation](../fem/results32/figures/modes.mp4)

## Excitation, bandwidth and damping

[Force adapter](../fem/dynamics/loads.py) · [Spectral table](../fem/results32/spectra.csv) · [Time, band and truncation checks](../fem/results32/bandwidth.csv) · [Damping sweep](../fem/results32/linear.csv)

Reintegrate [FEM 3.1b](FEM3.1b.md) at the original 1 or 2 µs step. Record all six simultaneous pulls on the towers. The 32-element standing replay matches all 600,001 archived 10 µs vectors of [FEM 3.1](FEM3.1.md) exactly here. All 13 histories match their 1 ms vector snapshots within 10⁻⁷ N. The bounce baselines use 16 elements per section and 2 µs. The standing loss controls also use 16/2, so compare them to `coarse`. The available loss variants are rubber, webbing and both for standing and 5 m/s. The high bounce has a refined conservative recording only. Each tower pair sees the same rigid-D input for B and D. The highline has zero transverse excitation in its own vertical plane, but the tower geometry, attachments and support reactions give transverse response.

Use cascaded symmetric Kaiser FIR resampling (β = 10) to an intermediate rate at least twice the requested output where possible, then a zero-phase FFT low-pass with half-second constant end extensions and a cosine transition from f to 1.25 f before final downsampling. Restore the exact initial static vector. End handling and acausal smoothing are offline choices. For production f = 400 Hz, output 2 kHz, so the stop band starts by 500 Hz. This reserves samples for contact changes. Short-wave timing and individual acceleration peaks need separate scrutiny.

The spectral table uses 10 kHz samples, f = 3 kHz, component means removed, a Hann window, twice FFT magnitude divided by window sum, and the Euclidean norm across components. Power fractions are sums of squared amplitudes divided by the full windowed sum. The bin spacing is 1/6 Hz. Standing A has strong content at 4.17 and 10.67 Hz near the tower families. About 25% of its squared amplitude lies in 100–400 Hz and 0.118% in 400–3000 Hz. For 5 and 7.18 m/s about 88% and 87% lies below 2 Hz excluding DC. The leading 10–30 Hz bins are 14.17 and 12.33 Hz. A vector spectrum need not peak at the inline tension frequency. Proximity is suggestive only, since a finite transient drives multiple directions and changing constraints.

![Forcing spectra and modal frequencies](../fem/results32/figures/spectra.png)

[The linear control](../fem/dynamics/linear.py) uses the matched tangent, all modes, incremental pulls and the average-acceleration bilinear transfer. First assign the same provisional ζ to every mode. Standing Tower A in D gives the following sensitivity.

| Modal ζ | Peak absolute L increment (mm) | Chord 3 first-brace amplitude (MPa) |
|---|---:|---:|
| 0 | 79.92 | 74.12 |
| 0.5% | 53.04 | 33.36 |
| 1% | 47.67 | 28.71 |
| 2% | 40.91 | 24.70 |
| 5% | 30.62 | 16.74 |
| Matched Rayleigh | 52.36 | 32.21 |
| Nonlinear, same Rayleigh | 59.95 | 29.48 |

For direct nonlinear integration and the matched linear comparison use C = αM + βK₀ with initial tangent K₀. Choose α = 2ζω₁ω₂/(ω₁+ω₂), β = 2ζ/(ω₁+ω₂), ζ = 0.01 at 5 and 80 Hz. Modal loss ratio (α/ω + βω)/2 dips to 0.47% at 20 Hz and rises to 4.72% at 400 Hz. This fixed operator also damps motion on coordinates whose original restraints subsequently open. The illustrative choice can suppress short-wave response and effectively retain viscous restraint after release. Static soil friction, this viscous loss and the highline's own relaxing branches are separate. No highline loss is charged to the structure.

## Nonlinear replay and energy

[Integrator](../fem/dynamics/transient.py) · [Energy results](../fem/results32/energy.csv) · [Restart checks](../fem/results32/restart.csv)

Advance M a + C v + R(q, history, F) = 0, where R already includes gravity, soil and the **absolute** simultaneous force including offset moment. Start from rest in the matched equilibrium. For step h use

    q* = qₙ + h vₙ + h² aₙ / 4
    a = 4(q − q*)/h²
    v = vₙ + h(aₙ + a)/2

Solve for the new q by modified Newton iteration with effective tangent K + 4M/h² + 2C/h. Reuse its factorisation and refresh on slow convergence with the current unfrozen Jacobian. Every evaluation recomputes finite rotations, guy states, contact and soil forces from the previous accepted history. Accept at maximum component residual below 0.002 N or N m. Fail a step that cannot converge. There is no modal truncation in this calculation.

Work increments are the endpoint-average pull dotted with the change in the actual exit position. Kinetic energy is vᵀMv/2. Elastic energy includes beams, strands, normal and shear springs and wall penalties. Track gravity relative to the installed datum. Damping loss uses midpoint velocity. Sliding loss sums current shear limit times irreversible slip distance times area over closed cells. The residual is Δ(kinetic + elastic + gravity) + damping + sliding − work. It includes integration error, the first-order friction work estimate and unloading of shear springs at opening. It cannot certify force convergence.

D on A in standing receives 677.7 J net, dissipates 457.0 J viscously and 196.7 J by sliding, with 1.38 J maximum absolute imbalance. B on B reaches 5.22 J against 816.4 J input. In the 7.18 m/s baseline all residuals are below 0.28 J. Rigid-head source simulations exchange zero boundary work. This **additional structural work has no equal debit in the driving simulation**, a significant limitation for long resonant sequences.

![Energy accounting](../fem/results32/figures/balance.png)

## Structural response

Absolute L peaks include the installed displacement. VM is the largest tube-end von Mises stress, and amplitude is the largest half-range on the fixed angular grid. Pressure refers to the underside. Times and locations can differ between columns. [Complete results](../fem/results32/response.csv) include both head translation components in plan, elevation, rotation vector norm, acceleration norm, individual tube compression and bending, signed normal extrema, support motions and slack. The six seconds cover the source record without a free-decay extension.

| Input    | Layout |   L A/B (mm) | VM A/B (MPa) | Amplitude A/B (MPa) | Lift A/B (mm) | Pressure A/B (kPa) |
| -------- | ------ | -----------: | -----------: | ------------------: | ------------: | -----------------: |
| Standing | B      |  89.4 / 93.3 |  44.4 / 56.2 |         38.5 / 51.1 |   2.30 / 3.14 |          262 / 310 |
| Standing | D      |  87.3 / 87.9 |  57.4 / 65.4 |         45.1 / 48.5 |   1.92 / 1.92 |          304 / 370 |
| 5.00 m/s | B      |  84.5 / 85.1 |  16.7 / 18.9 |         11.8 / 14.3 |   0.88 / 1.24 |          224 / 238 |
| 5.00 m/s | D      |  68.7 / 70.8 |  38.7 / 40.3 |         15.7 / 15.8 |   0.11 / 0.15 |          139 / 156 |
| 7.18 m/s | B      | 110.0 / 94.5 |  32.9 / 30.8 |         23.9 / 27.0 |   1.85 / 1.81 |          286 / 312 |
| 7.18 m/s | D      |  88.5 / 89.5 |  46.4 / 48.2 |         22.0 / 29.5 |   0.33 / 0.55 |          192 / 221 |

In standing the D pair reaches 19.79 kN individual tube compression, 174 N m member bending and 360 m/s² head acceleration. The high acceleration is a local model output at a rigid plate. In the highest bounce, adding the loops increases A's maximum tube bending from 59.4 to 80.1 N m. For the 5 m/s entry D leaves at least 87.5% contact on both plates. In standing its transverse peaks grow from B's 16.0/14.0 to 19.1/25.3 mm. On B's second tower the maximum horizontal plate movement is 32.1 mm, but the most travelled spring accumulates 215 mm slip through reversals. Wall penetration reaches 22.5 mm. The ground parameters and the continued validity of the idealised excavation at such motion are major uncertainties.

[Guy histories and durations](../fem/results32/guys.csv) count zero-tension samples times the step, separately for the tower interval and for any interval along the guy. Upper A2 unloads at the tower for 90.5, 264.5 and 248.5 ms in B versus 62, 121.5 and 208 ms in D, ordered as above. Intermediate A2 still reaches 50 N in the high bounce. The [anchor table](../fem/results32/anchors.csv) gives peak norm and simultaneous ENU components acting on the installation. Sum final interval force vectors and terminal half weights by shared ground ID, adding the eliminated consistent mass row (last interval mass times adjacent acceleration divided by six). The provisional damping operator acts on free coordinates only. The high-bounce largest combined norm rises from 2.28 to 2.98 kN.

![Motion and signed stresses](../fem/results32/figures/histories.png)

[Guy and soil evolution](../fem/results32/figures/contact.png) · [Member fields](../fem/results32/figures/fields.png)

### Material points and preliminary cycles

[Recovery and rainflow](../fem/dynamics/results.py) · [Signed extrema, times and counts](../fem/results32/fibres.csv)

Project each end moment onto the current chord for torsion T and remove that component to obtain bending M. Use N/A ± |M|r/I for the continuous normal envelope and combine extreme normal magnitude with shear Tr/J by the von Mises formula. Transverse shear, weld geometry and local stress concentrations are unresolved. For a fixed angle ψ, rotate the original beam pair u,v with the end section. The signed value is N/A + (−1,+1) r (M × [u cos ψ + v sin ψ])·d / I for ends 0,1, with d the rotated material axis. Opposite sides of a joint remain distinct.

Search 16 generators per end, retain the history with largest range, and also track the material direction selected at the VM peak. The angular grid can underestimate maximum amplitude. Track ψ = 0 on chord 3 at the upper end of segment 1 (the 7.100 m brace), the lower end immediately above the loop and the upper end of segment 12 independently. The following are D on A at the brace in MPa.

| Input | Initial | Min at s | Max at s | Range | Amplitude | Midrange mean |
|---|---:|---:|---:|---:|---:|---:|
| Standing | −19.80 | −51.36 at 1.724 | +7.60 at 0.4775 | 58.95 | 29.48 | −21.88 |
| 5.00 m/s | −16.59 | −38.01 at 4.938 | −12.05 at 2.355 | 25.96 | 12.98 | −25.03 |
| 7.18 m/s | −16.59 | −45.81 at 4.5775 | −7.28 at 5.624 | 38.53 | 19.27 | −26.55 |

Standing D on A reaches peak VM on X34V chord 2 at 1.341 s. The largest fixed amplitude occurs below it on H34V 4 m chord 2 segment 1, end 1, 315°. Its −55.77 to +34.36 MPa excursion gives 45.06 MPa amplitude. At the original brace, peak magnitude 51.36 MPa and amplitude 29.48 MPa describe different quantities. Rainflow uses turning points, closes inner cycles when the new range reaches the preceding one and counts open residues as halves. At that brace the counts with range at least 5 MPa are 99.5, 39 and 70 cycles. This illustrative reporting threshold and the unfiltered small reversals imply no fatigue damage law.

## Static references and amplification

The [FEM 2.1 5 kN branch](../fem/results21/summary.csv) follows a particular cut and downward midpoint load. Its B peak is 14.09 MPa and D peak 37.49 MPa. Compare to the replay table with care. Even at 5.00 m/s both dynamic envelopes exceed these values. The vectors and trajectories differ, so division by this earlier stress would conflate load and response.

[Nonlinear static checks](../fem/results32/ramps.csv) independently ramp from the matched start to the simultaneous filtered vector at each tower's greatest resultant, in six increments with bisection on failed equilibrium. The times of the two towers' maxima differ. No contact history from the intervening shaking is carried into these ramps. In standing the B ramp peaks across the towers at 13.60 MPa and D at 33.01 MPa. At 7.18 m/s D gives 41.01 and 43.35 MPa, with A's ramp reaching 83.14 mm. Its actual dynamic stress peak occurs at 4.5785 s, before A's maximum pull at 4.604 s.

The [complete quasi-static control](../fem/dynamics/linear.py) uses the matched tangent inverse for every vector increment. A full history of nonlinear static equilibria would require over 600,000 path-dependent solves, including ill-conditioned intervals near slack. Nonlinear statics are confined to the selected ramps. Linear quasi-statics can predict negative cable tension or bearing. Use the following ratios as comparisons to a common small-signal reference.

    DAF = max over time |y(t) − y(0)| / max over time |C K₀⁻¹ Bᵀ (F(t) − F(0))|

Use the same signed output in both terms. The linear ratio isolates inertia and damping for that tangent. The nonlinear ratio also includes changes in geometry, stiffness and contact. Peaks need not be simultaneous. [All ratios and denominators](../fem/results32/amplification.csv) include the second upper guy in export order (A1.1 or B2) and vertical foundation reaction. The table shows Tower A.

| Input | Layout | L linear / nonlinear | Brace linear / nonlinear | Guy nonlinear | Base nonlinear |
|---|---|---:|---:|---:|---:|
| Standing | B | 1.60 / 1.24 | 13.74 / 9.77 | 1.35 | 4.31 |
| Standing | D | 1.38 / 1.58 | 2.73 / 2.48 | 1.73 | 4.97 |
| 5.00 m/s | B | 1.29 / 1.23 | 4.96 / 3.46 | 1.24 | 1.59 |
| 5.00 m/s | D | 1.19 / 1.16 | 1.32 / 1.34 | 1.21 | 1.66 |
| 7.18 m/s | B | 1.14 / 1.39 | 6.05 / 7.31 | 1.39 | 2.10 |
| 7.18 m/s | D | 1.21 / 1.30 | 1.53 / 1.52 | 1.42 | 2.06 |

The large B brace factor partly reflects its small quasi-static denominator, 3.11 MPa versus 12.74 MPa for D in standing. Both exhibit about 29 MPa signed amplitude there. Lower amplification can coincide with greater absolute stress.

[Amplification plots](../fem/results32/figures/amplification.png)

## Verification and uncertainties

[Automated checks](../fem/test_dynamics.py) · [Archive audit](../fem/dynamics/audit.py) · [Mesh and mass study](../fem/dynamics/spatial.py) · [Transient refinements](../fem/dynamics/refine.py)

* All 57 tests across six FEM modules passed. The expanded residual at the legacy states is below 0.00015 N or N m per component, including reconstruction from site coordinates. Recovery gives 19.754765 MPa at D LC3 A. A separate random-direction difference checks the assembled frozen tangent to relative norm below 10⁻⁷. The tests also differentiate non-equilibrium potential, exit work and trial velocity and acceleration.
* Twelve beam elements recover the first cantilever angular frequency 1.875104² √(EI/ρA)/L² within 0.002%. The small sectional rotary term is retained. A 64-interval taut string recovers √(T/μ)/(2L) within 0.011%. Across all coarse tower modes the maximum |ΦᵀMΦ−I| is below 4 × 10⁻¹⁵, stiffness orthogonality error after dividing each column by ω is below 2.4 × 10⁻⁸ and relative eigen-residual below 2.5 × 10⁻⁷.
* A released 5 Hz oscillator conserves energy to relative spread below 10⁻⁸ without damping. At 1% loss the one-second square-root energy ratio follows exp(−ζωt) within 0.0002. A 4 N pulse on D at LC3 matches the modal displacement history within 0.3% of peak. A filter test rejects a 1980 Hz tone that would alias onto 20 Hz. Four accepted 10 ms blocks per primary archive were re-evaluated from stored contact state, checking both Newmark relations, output recovery, the force residual and the next committed state. B and D use bit-identical filtered vectors.
* Doubling both beam subdivisions and guy intervals at standing shifts D on A's first mode from 2.378 to 2.367 Hz, transverse from 5.679 to 5.674 and longitudinal from 11.319 to 11.297. D on B's dominant yaw shifts from 14.98 to 15.34 Hz. The leading mode in a family can switch. Varying the D A connector allowance from zero to 0.20 kg per splice moves longitudinal frequency from 11.354 to 11.285 Hz.
* At 10 kHz with the 400 Hz input, truncating D A standing at 30 Hz retains 123 modes. It gives 51.92 versus 52.30 mm linear L increment but only 823 versus 5889 N incremental normal reaction. At 600 Hz (387 modes) these are 52.30 mm and 5887 N. The upper chord amplitude still differs by about 2%. All-mode production avoids this truncation.
* At fixed 10 kHz, widening 400 Hz to 3 kHz changes D A's linear brace amplitude from 31.917 to 31.916 MPa standing, 14.601 to 14.601 at 5 m/s and 18.856 to 18.856 at 7.18 m/s. At fixed 400 Hz, changing the standing clock from 2 to 10 kHz shifts L increment by 0.06 mm and brace amplitude by 0.29 MPa. The 100 Hz reduction misses appreciable acceleration. The selected 2 kHz clock and 400 Hz band are a compromise for bulk displacement and low-mode stress.

Nonlinear standing D A, with the same incoming history throughout, shows why agreement of the first modes is insufficient.

| Clock / band (Hz) | Mesh | L (mm) | T (mm) | VM (MPa) | Brace amplitude (MPa) | Acceleration (m/s²) | Bearing (kPa) | Max error (J) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 2000 / 100 | 1 | 87.31 | 18.03 | 56.76 | 29.59 | 286 | 313 | 1.26 |
| 2000 / 400 | 1 | 87.33 | 19.10 | 57.35 | 29.48 | 351 | 304 | 1.38 |
| 4000 / 400 | 1 | 87.36 | 21.52 | 57.61 | 29.85 | 355 | 293 | 0.70 |
| 8000 / 400 | 1 | 87.26 | 23.58 | 56.81 | 29.93 | 356 | 291 | 0.36 |
| 4000 / 1200 | 1 | 87.36 | 21.44 | 57.61 | 29.86 | 371 | 294 | 0.70 |
| 4000 / 400 | 2 | 95.07 | 28.06 | 61.47 | 29.54 | 355 | 307 | 0.50 |

The doubled mesh did not converge in the nonlinear iteration at step 528 on a 2 kHz trial. It completed at 4 kHz with the same tolerance. Compare meshes at that clock. The peak moves to an H34V end brace and tower-end slack duration changes from 83.5 to 17.25 ms. Peak VM changes 6.7% while the original fixed fibre changes about 1%. **Transverse travel, contact, unloading, local maxima and cycle counts remain unresolved.** The 400 to 1200 Hz change has little effect on this displacement and stress comparison, yet increases peak acceleration by 4%. No claim is made about real unresolved waves outside the calculated band.

The [FEM 3.1b](FEM3.1b.md) concentrations were measured inside the line. Their effect on the tower depends on what reaches the exits. Filtering an unchanged trace has a much smaller effect on peak stress than changing the line solution. At standing 64/1 instead of 32/1, D A VM falls to 52.78 MPa, and the 7.18 m/s 32/1 instead of 16/2 changes B A from 32.85 to 18.21 MPa and D A from 46.43 to 41.46 MPa. The high-bounce drive and takeoff also change during refinement. There is no isolated experimental estimate of the effect of those pulses.

At matched standing 16/2, D A peaks are 50.26, 45.61, 44.70 and 51.46 MPa for no branches, rubber, web and both respectively. The corresponding 5 m/s values are 38.71, 38.17, 36.73 and 36.14 MPa. The provisional material changes alter timing and rate stiffness as well as losses. They cannot be treated as a scalar reduction in tower forcing.

## Reproduction

Run from the repository root with [the pinned numerical packages](../fem/requirements.txt), Python 3.14, g++ with C++17 and Eigen headers (tested with Eigen 5.0.1). Set `EIGEN_INCLUDE_DIR` to the directory containing `Eigen/Geometry` if outside /usr/include/eigen3 or the local freecad_env include/eigen3 directory. The kernel builds in a temporary directory. Rendering uses Pillow, DejaVu Sans and FFmpeg with libx264. Native CAD is optional.

Keep the FEM 2.1 structural exports. If missing, regenerate D's compressed equilibrium per [FEM 2.1](FEM2.1.md), the 10 µs loads per [FEM 3.1](FEM3.1.md) and the original 1 ms histories per [FEM 3.1b](FEM3.1b.md). The reference archives are read-only inputs. The following commands overwrite the selected **3.2** products. Allow about 29 GiB plus working space. The numerical archives and media are ignored under `fem/results32/runs` and `fem/results32/figures`. Git contains the scripts, report and compact CSVs.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem32mpl
python3 -B -m unittest -v fem.test_fem fem.test_foundation fem.test_intermediate fem.test_fall fem.test_bounce fem.test_dynamics
python3 -m fem.dynamics.loads --jobs 3
python3 -m fem.dynamics.modal
python3 -m fem.dynamics.spatial
python3 -m fem.dynamics.linear
python3 -m fem.dynamics.transient --jobs 3
python3 -m fem.dynamics.refine
python3 -m fem.dynamics.statics
python3 -m fem.dynamics.results
python3 -m fem.dynamics.audit
python3 -m fem.dynamics.figures
python3 -m fem.dynamics.movie --ffmpeg "$HOME/miniconda3/envs/freecad_env/bin/ffmpeg"
QT_QPA_PLATFORM=offscreen XDG_CACHE_HOME=/tmp/fem32cache LIBGL_ALWAYS_SOFTWARE=1 conda run -n freecad_env --no-capture-output python -Bu fem/dynamics/cad.py
```

[Mode film](../fem/results32/figures/modes.mp4) · [Standing B](../fem/results32/figures/BA_standing.mp4) · [Standing D](../fem/results32/figures/DA_standing.mp4) · [High bounce B](../fem/results32/figures/BA_b300.mp4) · [High bounce D](../fem/results32/figures/DA_b300.mp4)

The films project the solved CAD centreline graph. They show physical geometry beside displacement from rest at ×18, or arbitrarily normalised modes with stated factors. The 30 fps quarter-speed playback samples the motion and may alias rapid vibration. Use the computed histories for peaks. [Standing](../fem/results32/runs/DA_standing.FCStd) and [high bounce](../fem/results32/runs/DA_b300.FCStd) native documents show D on A at its respective peak VM instant. They use local mm, ×1 coordinates, solid tube envelopes and strand polylines. Each member carries instantaneous endpoint maximum VM (blue to red, 0–60 MPa) and whole-record maximum grid amplitude properties. They are visualisations without the terrain or detailed hardware. Both reopened with 244 valid members. Headless Qt produced thumbnail warnings, so use the separate figures for previews.

### Data dictionary

* Case names follow [cases.json](../fem/bounce/cases.json). The first character of a structural key is layout and the second is tower. `DA3.npz` holds D, tower A, LC3. `w` is rad/s, `P` has mode columns, `K,M` are SI, `gamma` and `B` have L,T,U rows, and `H[frequency,input,output]` uses `f` in Hz and `names` for outputs. `L` is the output derivative projected onto modes. `DA_standing_linear.npz` stores matched Rayleigh and quasi-static increments in the order in [linear.py](../fem/dynamics/linear.py).
* `standing.npy` and analogous inputs have time, tower and ENU axes. In `DA_standing.npz`, time is sample index divided by `rate`. `force` is the filtered pull in N. `state` holds q, v, a at every sample in double precision. First come six entries per frame node in sorted installation index order, head first, then three translations per free guy node from tower towards ground. These are increments from the FEM 2.1 stage, including the initial re-equilibration. `soil` checkpoints at 10 ms in the standard runs contain reference x,y, gap and cumulative slip per cell. Replay q with the previous history to recover intermediate states.
* `Tower.unpack(output)` gives beam, strand, pressure and foundation arrays in float32. Each tube has N followed by M·u, M·v, torque and bending magnitude at each end. Each guy has all interval tensions then three components of terminal traction including half weight. Pressure reshapes to 24 × 24 as in FEM 2.1. The final block contains foundation force and moment, minimum wall clearance, elastic and gravitational energy, slip work increment and the exit position relative to the installed master origin. `energy` retains double-precision kinetic, elastic, gravitational, cumulative damping, cumulative sliding, cumulative work and signed residual in J, then iteration count, equilibrium error and maximum additional slip in m.
* `DA_standing_summary.npz` includes absolute LTU head mm, acceleration in m/s², rotation and tilt in rad, lift in m, pressure peak in kPa, contact fraction, tower tensions, anchor reactions, spatial envelopes and signed traces. Cycle rows are range, mean in MPa and count. In the CSVs, stress is MPa, times and durations are seconds, and contact is the positive fraction. Additional response rows named like `4000_400_2` encode clock, bandwidth and mesh factor for D A standing.

### Replacement recordings and future coupling

A custom NPZ needs `force_N` of shape (samples, 2, 3) in A,B order with simultaneous absolute ENU forces on the towers, `rate_Hz` a uniform integer rate and `stage` equal to 2 or 3. Include the resting sample at zero, with the right preload and terminal weight convention. The duration must contain an integer number of target steps and the target rate divide the input rate. Use a separate output directory. The study-wide plots and CSV reducers assume the named study runs.

```bash
python3 -m fem.dynamics.transient --config BD --side AB --rate 2000 --band 400 --damping 0.01 --mesh 1 --hardware 0.10 --output /tmp/alternative /tmp/recording.npz
```

The structural residual accepts force and returns trial history without mutating the committed state. `Tower.interface(q,v,a)` returns absolute ENU exit position, velocity and acceleration with rotational transport, angular acceleration and centripetal acceleration. For bidirectional work, solve a common ring-equipped equilibrium first. Interpolate trial kinematics to line substeps, return tractions and match interface impulse and work. Iterate from copies of both previous states before committing either. Assign terminal inertia once. This phase implements the structural side and prescribed replay only.

## Engineering assessment

I would retain both configurations in the next investigation. The 5 m/s bounce illustrates why a slowly varying head trajectory can coexist with oscillating local stress. Standing release is the stronger test for foundation motion and repeated bending in these simulations. Intermediate guys change the sway frequencies and section forces, often reducing rocking and head motion during bounce while loading the lower X34V more heavily. They do not consistently reduce stress amplitude or prevent slack. The original 5 kN check misses that distinction.

The first measurements most likely to change this assessment are synchronised three-component pulls and head motion at both towers, free-decay tests in both layouts, actual splice and loop properties, low-tension guy response, and pressure, settlement and lateral slip at the feet. The prominent standing response depends on a repeated supply of energy from a rigid-boundary recording. Test the ranking again with two-way interaction, measured loss laws and refined local joint and soil models before drawing conclusions about the actual installation.
