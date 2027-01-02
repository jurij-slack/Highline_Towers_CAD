# FEM 3.3e — Three-dimensional vibrations on the 50 m tree rig

**Irregular spacing helped most on the empty line.** At 2.5% excess, all 24 random installations reduced the largest lateral main response to an off-centre harmonic force relative to regular tapes. The mean reduction was 21% on the finer ensemble mesh. With the walker aboard the largest peak hardly moved. Lateral forcing then gave a 7% mean reduction in integrated squared response, vertical forcing an 11% increase. These are small-signal predictions at assumed 1% modal damping.

**Vertical pumping amplified a lateral perturbation near twice the walker frequency.** At 2.14 s per stroke cycle, the walker amplitude grew by a factor of about 3.5 in 128 s. The B475 command at 3.3 s gave little sustained growth. The lateral contact stiffness sets the frequency of this effect and is unmeasured.

[Installation and tangent](../fem/vibration/model.py) · [Study inputs](../fem/vibration/study.json) · [Linear study](../fem/vibration/response.py) · [Nonlinear runs](../fem/vibration/run.py) · [Tests](../fem/test_vibration.py) · [Reproduction](#reproduction)

## Watching the motion

[Walker modes](../fem/results33e/walker.gif) · [Local lateral and mixed in-plane modes](../fem/results33e/loops.gif) · [Regular and irregular pulse](../fem/results33e/pulse.gif)

Each panel pairs an oblique perspective with an orthographic plan. Blue denotes the backbone, orange the outer backup and green the end assemblies. Purple marks each tape, including its endpoints when separated. The dark dot and hollow red circle track ring and COM. Blue includes the common centre and green includes the co-moving slack limiter nodes. The two modes in each movie advance by equal **phase**, one cycle per 3 s, normalized independently to 1.30 m maximum nodal displacement for visibility. The pulse uses actual clock time at half speed with all displacement components relative to each equilibrium multiplied by 35. Its eyes follow the recorded material labels. Marker sizes are symbolic. All use 25 frames/s.

## System and boundaries

Keep the [3.3b reconstruction](FEM3.3b.md), [3.3c actuation](FEM3.3c.md) and [3.3d material contacts](FEM3.3d.md). Nothing in either tower or foundation changes. Coordinates x, y, z are along the level span A to B, transverse horizontal and up. A and B are fixed. Report **line pull on support** including terminal weight. The inline scalar cell excludes that weight. A positive axial load gives positive x on A and negative x on B.

* Each node of the main, each hanging backup polygon, both B_4_56 assemblies and their paired limiter paths has Cartesian position and velocity. Shared end nodes and the tied 5 m sleeved centre enforce compatibility. Limiters and rubber share geometry with different rest lengths and constitutive curves. The 58 g ring stays at the central material node. The line can stretch and rotate in space. There is no bending, twist, longitudinal ring travel or finite-width collision.
* Keep the 0.82662 conditional chart factor, full hardware and nominal 20.7741299334 m outer main cuts. For each cut use 1%, 2.5% or 5% extra outer backup. The empty equilibrium retains the ring and omits the body and foot. The empty mesh is static-only. All transients include the 74 kg walker. Solve the coupled gravity polygon and settled labels again for every installation. The installed geometry is planar under gravity, including asymmetric spacing.
* Use 7, 5 or 4 bays per side for 2.968, 4.155 or 5.194 m regular rest pitches, also one continuous backup per side without tape. Only the five-bay family isolates the effect of irregularity. Reuse 3.3d's uniform 3–5 m trial gaps, rejecting an out-of-range fifth gap. Draw the other side next from the same generator. Allocate backup in proportion to each gap. Four massless eyes per side, identical inventory, boundaries and applied forces within a comparison. The shorter and longer regular pitches change count too.
* Use all 24 paired seeds at 2.5% for both occupancies and all three contact laws. At 1% and 5% use the first three seeds plus regular and untaped controls. Repeat both low-friction ensembles at 120 intervals per section against the primary 60. Change setting tension separately by repeating the original untaped inverse cut at 1200 or 1700 N, then holding each new inventory fixed within the pair. This physical means of adjusting pretension also changes the cut slightly.

### Remaining guides and work

The [native step](../fem/bounce/step.cpp) already resolved arbitrary path directions and Euclidean leash extension. The old guide removed both horizontal COM forces. Retain the x guide through the initial COM and offer the original y guide by omitting `foot_shear_N_m`. With it set, restore lateral leash force, remove that guide reaction and include lateral COM kinetic energy and foot power. The 1.25 m leash pulls only in extension from ring to a harness 50 mm below the COM. The guide and upright-body assumption can supply constraint reactions and moments. The model has no balance controller or body rotation.

For commanded reach L define compression x₊ = max(0,L − zCOM + zring), lateral offset d = yCOM − yring and b the remaining support fraction during the 10 ms withdrawal. Use the existing capped vertical primitive U₀ and clamped cubic S from 3.3c. Set

    Ufoot = b [ U₀(x₊) + ½ ky d² S(x₊/0.04) ]
    Fy on walker = −b ky d S
    Fz on walker = b [ min(9000 x₊,2600) + ½ ky d² S′ / 0.04 ].

Apply the opposite pair to the ring. Include Fz L̇ as active power and the full bracket times −ḃ as withdrawal loss. The shear spring models small lateral compliance of a planted, adhering foot, with no residual traction on opening. The extra normal term follows from the same potential. The 2600 N cap applies to the primary vertical spring alone. The 40 mm transition and ky = 3000 N/m are assumptions. There is no friction bound or prediction of a sideways miss. These forces are appropriate only for small offsets. The equilibrated compression is 80.66 mm. For d = 0 the original vertical law is recovered exactly.

Keep the [sliding return](../fem/tapes/contact.h) in three dimensions. At a fixed backup label and a moving main interpolation point, the eye stores ½ k [|r| − c]₊² with k = 2000 N/m and c = 5 mm. The vector force on the main uses the instantaneous shape weights. Normal bearing is the norm perpendicular to the local tangent. Slide locally through knots under the Coulomb rule, or fix the main label. Use material velocities for nodal work and current travel for slip loss. The loaded trusses, eye pairs and leash are central in their own endpoint coordinates. Gravity and prescribed body axes break arbitrary rotational symmetry of the complete experiment.

## Conservative tangent

[Mode table](../fem/results33e/modes.csv) · [Shape checks](../fem/results33e/convergence.csv) · [Participation](../fem/results33e/participation.png)

For length l, rest length L₀, direction t and force T assemble the two-node difference form with relative block

    H = (dT/dε)/L₀ ttᵀ + (T/l)(I − ttᵀ).

The second term supplies the entire transverse stiffness of straight taut strings. Dropping it would leave all unloaded lateral truss directions without restoring force. Use the same rule for parallel paths, summing at shared nodes. The slack limiters and leash have zero tangent, as do slack intervals and open eyes. Take the closed, uncapped foot branch with stiffness 9000 vertically and ky laterally if enabled. No unilateral relaxation branch or drag contributes to these conservative modes.

For r = B(u)q from main to backup use the radial eye Hessian H with derivative k and geometric coefficient |F|/|r|. A locked label contributes BᵀHB. Low friction μ = .05 uses this sticking tangent at the **settled** label, including eyes on a cone edge. It is a reversible trial there. An infinitesimal motion toward slip may instead yield and has no unique two-sided linearization. For μ = 0 eliminate the main fraction u by stationarity. With e the current main edge, subtract

    ggᵀ / (eᵀHe),    g = (∂B/∂u)ᵀ F − BᵀHe.

The first term in g includes the change in force weights. This assumes a loaded interior projection. Clearance crossings, vertex switches, dry sliding and opening require the nonlinear step. There is no frictional damping implied by this eigenproblem.

Remove fixed rows, mass-normalize and solve by sparse shift-invert until both blocks exceed the cutoff. Reflection through the gravity plane separates y exactly from x,z even with asymmetric tapes. In-plane slopes mix x and z. Finite changes of length, direction, support and sliding couple all three in time. Keep restrained rows for −Ksupport Φ, the incremental forces per modal coordinate at both anchors. Fixed anchor displacement participation is zero. Mode signs use the largest component positive. Direction and walker shares are mass fractions. Main and backup shares use half-element masses of the outer paths, so the remaining fraction includes ends, hardware and centre. Bay numbers run along A then B. The table also gives ring norm, signed generalized loads and signed reaction vectors.

![Participation and localization](../fem/results33e/participation.png)

The left marker area increases with lateral patch participation and the right orange area with vertical participation. Compare regular and seed 11 at n = 60.

* The first pair at 0.23508 and 0.29416 Hz carries 98.27% and 98.10% walker mass participation. The former is purely lateral and the latter has 0.088% x participation. With the old guide the dominant patch-y peak is instead 1.882 Hz. Changing ky to 1000 or 9000 N/m moves the first mode to 0.22354 or 0.23933 Hz. Changing the setting from 1200 to 1700 N moves occupied A from 2164 to 2302 N and the first mode from 0.23264 to 0.23982 Hz.
* The first backup-dominated lateral mode moves from 0.4014 Hz bare to 0.7535, 0.8250 and 0.9361 Hz with four, five and seven regular bays. At five bays it falls from 1.150 to 0.661 Hz as excess rises from 1% to 5%. At 2.5% the free, low and fixed results are 0.802, 0.825 and 0.882 Hz. Settled label migration changes tension and effective bay length.
* The regular 0.82500 / 0.82523 Hz pair splits to 0.79898 / 0.81658 for seed 11. The largest single-bay share of the lower mode rises from 49.7% to 99.6%. Across 24 layouts its median is about 99.8%. Close symmetric modes can be recombined, so individual localization near degeneracy should be interpreted with the pair. Weak patch participation limits their visibility. Around 4 Hz, seed 11 mode 83 has 38.9% x, 61.1% z and 66.6% outer backup participation. Hybrid shapes exchange load participation with nearby modes under refinement. This supports mixing and splitting without establishing a particular avoided crossing.

## Frequency response

[All 310 cases and six inputs](../fem/results33e/response.csv) · [Complex transfer samples](../fem/results33e/spectra.csv) · [Paired ensembles](../fem/results33e/statistics.csv)

Apply 1 N at the ring or distribute it over interior A-main nodes with a Gaussian centred 6.2 rest metres from the end of the assembly, standard deviation 1 m. Use y, z and equal in-phase y,z components of unit resultant. With exp(iωt), sum mass-normalized modal residues divided by ωᵢ² − ω² + 2iζωᵢω. Add the exact static flexibility minus retained static residues. Apply the same operation to reaction rows. These reaction FRFs use the elastic terminal pull only. Modal damping is a response assumption with no separate physical support force. No contact transitions are simulated in this calculation.

Scan 0.1–15 Hz and continue to 18 Hz to cover the participating higher modes and the prior 16 Hz pulse feature. Use logarithmic background spacing near ζ/5, additional 0.025 Hz spacing, seven points within ±ζfᵢ of every mode and 81 points over ±2ζf around each dominant response. Retain modes through 25 Hz. Raising the cutoff to 40 Hz changes regular occupied lateral patch integrated response by 0.010% and peak by less than 0.001%. This check does not bound spatial discretization error.

Sample 15, 30, 55 and 80% of each outer rest path. The response is the spatial RMS magnitude of the three-component complex displacement at eight main stations. DAF divides its maximum by the corresponding static RMS. Width uses the connected half-power interval with interpolated crossings. Count peaks above 5% of the maximum in prominence. Integrate squared RMS over Hz by trapezoids. `local` denotes the largest response within 3–5 Hz. For main and backup phasor arrays a,b at the main maximum, report ‖b‖/‖a‖, |aᴴb|/(‖a‖‖b‖) and arg(aᴴb). This measures spatial alignment. Single-source deterministic magnitude-squared coherence would be trivial. Separate maxima for each support component from values and phases at the main maximum. The compact spectra sample 0.1 Hz increments plus the two walker modes. Use the refined table for maxima.

![Receptances and resonance maps at 60 intervals, low friction](../fem/results33e/response.png)

| Low friction, n = 60 | Peak Hz | mm/N | DAF | Width Hz | Backup ratio | Alignment | Phase ° |
|---|---:|---:|---:|---:|---:|---:|---:|
| Occupied patch y | .2350 | 47.48 | 24.46 | .00471 | 1.060 | .999 | −.10 |
| Occupied patch z | .2941 | 34.56 | 20.66 | .00590 | .993 | 1.000 | −.04 |
| Occupied ring y | .2351 | 145.50 | 47.50 | .00470 | 1.060 | .999 | −.07 |
| Occupied ring z | .2942 | 100.79 | 48.84 | .00588 | .993 | 1.000 | −.03 |
| Empty patch y | 1.5902 | 77.29 | 27.53 | .03183 | .824 | .126 | −173 |
| Empty patch y, seed 11 instead | 1.6030 | 56.61 | 20.16 | .05011 | 1.615 | .290 | 127 |

For low alignment a single phase poorly describes the field. The broadened empty seed 11 peak coexists with stronger relative backup displacement there. Empty untaped gives 45.59 mm/N at 1.511 Hz, below both taped examples. For occupied patch y, ζ = .003, .01 and .03 give 158.2, 47.5 and 15.9 mm/N. A unit receptance is a derivative. Directly imposing the predicted displacement at a full newton could leave the linear contact regime.

![Distributions on the finer ensemble mesh](../fem/results33e/distribution.png)

| Mean irregular / regular, n = 120 | Peak | Integral | Smaller integral out of 24 |
|---|---:|---:|---:|
| Empty patch y | .786 | .775 | 24 |
| Empty patch z | .987 | .939 | 24 |
| Empty ring y,z | .987 | .888 | 24 |
| Occupied patch y | 1.000 | .930 | 20 |
| Occupied patch z | 1.000 | 1.114 | 2 |
| Occupied patch y,z | 1.000 | 1.012 | 8 |
| Occupied ring y,z | 1.000 | 1.008 | 0 |

Black ticks show medians. At n = 60 the empty patch-y peak ratios average .813, .800 and .807 with free, low and fixed eyes. The occupied peak ratios round to unity throughout. Yet in the occupied 3–5 Hz band, mean peak ratios are 1.018, 1.171 and .746 respectively. At n = 120 low friction gives .993 with 10th–90th percentiles .789–1.257. The regular occupied response has eight prominent peaks, with the irregular central 80% spanning seven to nine at n = 60. Individual loop resonances can appear while a dominant peak declines. Large changes of the local ranking with resolution preclude a universal spacing rule.

**Sampling.** For the empty low-friction peak at n = 120 the first 6, 12 and 24 layouts give means .816, .817 and .786, final standard error .015. For the occupied lateral integral the sequence is .942, .951, .930 with standard error .013. The latter mean is .988 at n = 60. For the occupied 3–5 Hz peak the corresponding fine sequence is 1.050, 1.038, .993 with standard error .034. Mesh shifts can exceed sampling error. Twenty-four trials characterize central tendencies for this generator, with limited evidence on the tails. The force, damping and installation assumptions are shared across seeds.

## Nonlinear checks and redistribution

[Work and settings](../fem/results33e/energy.csv) · [Motion](../fem/results33e/motion.csv) · [Modal energy projections](../fem/results33e/projection.csv) · [Reduction](../fem/vibration/compare.py)

Use the shared Verlet kernel with a 10 µs step and 40 intervals per section unless indicated. Apply prescribed patch impulses every 2 ms, charging the exact kinetic increment and vector impulse. Hold leg reach constant on wave tests. Use the 3.3c web and rubber branches without air for waves, and the same branches with the 2 ms vertical still-air split for pumping and falls. The reference air model uses 1.2 kg/m³, 0.03 m effective width and 0.6 m² walker area with no lateral drag. Elastic controls use free eyes, no branches and no air. They also change the settled configuration slightly. No modal damping enters time integration.

**Small perturbations.** Initialize free-eye modes 0, 1, 2 and 4 by a modal velocity with largest component 0.1 mm/s. Measure upward zero crossings of the mass-projected velocity over 36 s and regress time against crossing number. The nonlinear frequencies 0.235079, 0.294133, 0.653489 and 0.796979 Hz agree with their own conservative mesh within 4 × 10⁻⁸ relative. This checks lateral and vertical body modes, an x,z sliding mode and a hanging lateral mode. Even the smallest initial modal energy (0.46 nJ) exceeds its worst global residual by a factor of 56. This check is internal to the idealized numerical system.

**Finite motion.** Use 0.5 J of initial lateral velocity at the patch, or 32 s tones at the strongly participating 4.089 and 4.158 Hz seed 11 and regular lateral modes of the transient mesh. The 32 s window spans about two inverse frequency differences. Add a 40 s linear chirp from .1 to 18 Hz and a 40 s random-phase sum of 180 equally spaced tones over that band, seed 3305, divided by √180. Both use a .8 N multiplier and equal y,z components, as does a combined 4.158 Hz test. The pulse runs 40 s. Compare the last 8 s RMS y velocity over interior outer main nodes.

| Drive | Regular m/s | Seed 11 m/s |
|---|---:|---:|
| Pulse | .204 | .167 |
| Elastic pulse | .249 | .253 |
| 4.089 Hz, .04 N | .0272 | .0407 |
| 4.089 Hz, .8 N | .353 | .536 |
| 4.158 Hz, .04 N | .0060 | .0133 |
| 4.158 Hz, .8 N | .139 | .171 |
| Combined 4.158 Hz | .155 | .122 |
| Combined sweep | .213 | .219 |
| Combined broadband | .276 | .258 |

The regular 4.089 Hz velocity rises by a factor of 13 for a 20-fold force increase. At .8 N the purely lateral input also produces .287 m/s vertical main RMS. Seed 11 absorbs 7.28 J against 5.46 J regular. More response can reflect increased input work. These are finite trains with switching, modal beats and slow transients. The two tones cannot locate a steady-state nonlinear backbone or resolve the much closer symmetric loop doublet.

![Spatial kinetic energy, projected energy and time-frequency response](../fem/results33e/transient.png)

Top panels use 0.2 s averages of ½ρₗvᵧ² on the two outer mains. The lower right shows 2 s Hann short-time Fourier amplitudes of A-y with 0.1 s hop, referenced to 1 N, and the imposed sweep in white. Persistent horizontal bands and the drive coexist. For the lower left use ½[(ΦᵀMv)² + ω²(ΦᵀMΔq)²] per lateral mode below 25 Hz, sampled every .1 s. The exact nonlinear ledger includes all frequencies and directions.

* The regular pulse loses .314 J in the web, .079 J in rubber and .038 J in slip. Seed 11 loses .331, .080 and .038 J. Extra loss is mostly in web relaxation. The respective worst global residuals are .00070 and .00044 J.
* The elastic regular pulse starts with .272 J in the retained lateral projection and averages .053 J there over the last 8 s. The tape forces transfer a net .328 J to the backup. No physical loss is active. The global numerical change is **+**.0042 J with maximum absolute error .00672 J. Motion redistributes into other modes, axes and higher frequencies. The projection is a quadratic diagnostic outside the small-motion regime.
* As a return measure, correlate current lateral velocity with the initial patch in the mass inner product, divided by the initial squared mass norm. The largest elastic regular return after 4 s is .185 at 4.424 s. The seed 11 maximum is .160. Partial recurrence and a falling envelope are consistent with dephasing. There is no full recurrence over the observed late interval.

## Pumping, parametric excitation and release

[Stability calculation](../fem/vibration/parametric.py) · [Reduced growth rates](../fem/results33e/parametric.csv) · [Anchor histories](../fem/results33e/anchors.csv) · [Force bands](../fem/results33e/bands.csv) · [B475 scores](../fem/results33e/falls.csv)

Seed the first lateral mode with 0.01 m/s maximum component, then command only vertical reach. Use 0.55 s smooth ramps beginning at 0.1 s, 24 cycles for periods 2.05–2.23 s and 15 for 3.3 s. Define the walker amplitude proxy as √(y² + (vᵧ/ω₀)²), with ω₀ from the first equilibrium mode. Divide its last 8 s mean by its initial value. Fit log amplitude over the whole run as a separate finite-time growth diagnostic.

![Gain, long perturbations and simultaneous pulls](../fem/results33e/pumping.png)

| Period s | Frequency Hz | Regular gain .15 / .35 m | Seed 11 gain .15 / .35 m |
|---|---:|---:|---:|
| 2.05 | .488 | 1.016 / 1.091 | 1.016 / 1.091 |
| 2.14 | .467 | 1.149 / 1.600 | 1.149 / 1.599 |
| 2.23 | .448 | 1.014 / 1.034 | 1.014 / 1.033 |
| 3.30 | .303 | 1.007 / 1.028 | 1.007 / 1.018 |

The stationary controls give unity. At 2.14 s and .35 m, removing material relaxation, air and friction leaves 1.495 / 1.504 gain. With baseline losses and a tenfold smaller velocity, regular gain is 1.660 over 24 cycles. Extend to 60 cycles (128.4 s) and the factors are 3.55 regular and 3.42 seed 11, log slopes .0101 and .0098 s⁻¹. Starting regular in displacement quadrature at the same linear modal energy gives 3.70. No lateral force is applied after initialization. The first 24-cycle regular trial keeps the foot loaded above 575 N in 1 ms means. These results support an instability in this model over the tested time, without establishing indefinite growth, saturation or its occurrence on a real rig.

![First instability region of a single-mode surrogate](../fem/results33e/stability.png)

**Mechanism check.** Estimate horizontal pull H from (Ax − Bx)/2. A slightly deflected taut span has midpoint stiffness 4H/50. Put it in series with ky to obtain k(t). Scale the measured equilibrium eigenfrequency by √(mean k / initial k) and extract relative first harmonic h of k. For the surrogate

    ÿ + ω̄² [1 + h cos(2π fcommand t)] y = 0

advance two fundamental solutions for one command period by 400 exact constant-stiffness midpoint rotations. Use log spectral radius divided by period. The diagram shows this **undamped scalar** prediction with regular nonlinear sample locations for the three near-resonant clocks. At 2.14 s and .35 m, h = .0413 and the predicted exponent is .0107 s⁻¹ against .00975 measured. At 3.3 s, h reaches .255 but the reduced exponent is zero. At .15 m and 2.14 s the surrogate is stable despite modest finite-time growth. The full motion includes startup, other harmonics, changing geometry and many more coordinates. It is not a periodic base orbit for a full Floquet analysis.

### Experimental constraint

Use the [original exports](../data/50mRigwith4_56bungees) and prior static calibration without refitting. The empty and occupied regular A cells are 1459.7 and 2210.2 N. Retain 3.3c's B475 choice, 3.3 s and .35 m, with 19.468 s ascent or 20.400 s upper release and 14 s follow-through. Use the A scalar, 1 ms means, centred 41 ms filter and B clock of 192/4589 s per sample. Register B395 to bin 18667 and score the first 396 samples and following eight seconds separately. Apply the inherited 0.9–3.0 s arrest search and 2.6–4.0 s rebound search after arrest.

| Trial | Pre-fall / forecast RMS N | Arrest / rebound N | Peak walker / ring y mm | Max abs A / B y N |
|---|---:|---:|---:|---:|
| Recorded | — | 3760 / 3260 | — | — |
| Planar regular ascent | 86 / 483 | 3195 / 2998 | 0 / 0 | 0 / 0 |
| Regular ascent | 86 / 483 | 3194 / 2999 | 12.4 / 20.2 | 40.9 / 29.5 |
| Seed 11 ascent | 86 / 482 | 3192 / 2999 | 12.4 / 13.0 | 39.3 / 43.7 |
| Regular upper | 86 / 122 | 3553 / 3255 | 7.6 / 13.3 | 28.3 / 27.6 |
| Seed 11 upper | 86 / 122 | 3552 / 3254 | 7.6 / 12.5 | 35.0 / 26.2 |

The lateral maxima use 10 ms body snapshots and 1 ms reaction means. Release phase dominates axial changes. The ascent deficit remains. One retrospectively selected scalar record reused for both clocks cannot validate lateral motion, support direction, fast peaks or the assumed leg stiffness.

## Verification

Use the [3.3a](FEM3.3a.md) and [3.3a.1](FEM3.3a.1.md) sign convention with the stricter fixed-tree screens. At every microstep compute

    R = Δ(K + G + Upaths + Ubranches + Ufoot + Uleash + Ueyes)
        + Dweb + Drubber + Dair + Drelease + Dslide − Wcommand − Wpatch.

Sum all momentum components including the COM against initial momentum plus gravity, guide reactions, negative support pulls, air and imposed impulses. Count both terminal weights. Audit eye work independently as Wmain + Wbackup + ΔUeyes + Dslide. Reconstruct the ledger every 2 ms and check the summed eye and air losses and nondecreasing cumulative dissipation. All 56 histories pass 2.5 J and .001 N s per component. The worst magnitudes are .08178 J global, 4.02 × 10⁻¹⁰ N s momentum and .000127 J eye work. Limiters stay slack. These absolute screens alone would be insufficient for tiny pulses.

* The regular unperturbed ascent reproduces both archived 3.3d cell histories and A lateral pull exactly in the 1 ms means. The tests also compare every channel after an in-plane perturbation and recover the original guided lateral eigenvalues.
* Remove gravity and foot loading, keep the leash slack, rotate a moving irregular taped mesh about a general axis and compare the entire position field and both vector reactions. Static load tests recover unit resultant in all four independent input columns. A separate difference of native restoring forces after reprojection checks the frictionless in-plane tangent. The tests exercise shear ramp, withdrawal, lateral leash pull and the prior moving-eye work checks.
* Interpolate by material label onto n = 180. Compare each selected reference shape with the highest squared mass-normalized inner product (MAC) below 5 Hz. For n = 40, 60 and 120 the two walker modes have MAC above .99999. The first regular loop mode moves .82017 → .82500 → .82788 → .82839 Hz with MAC above .9999. The 3.97527 Hz regular reference instead scores .279, .464 and .985. Seed 11's 3.97404 Hz reference still gives only .895 at 120. Nearby shapes share participation. Above this range the short backup wavelengths make individual frequencies and reaction maxima particularly uncertain.
* At 4.158 Hz and .8 N the regular 8–16 s y RMS changes from .162013 to .162006 m/s at n = 40 when halving 10 to 5 µs. At fixed 5 µs it becomes .14253 and .18017 at n = 60 and 80. The analogous 2.14 s pumping gains at (n, µs) = (40,10), (40,5), (60,5) are 1.6000, 1.6003 and 1.5993. The low-frequency growth result is much better resolved than the forced string-wave ranking.

## Reproduction

From the repository root with [Python dependencies](../fem/requirements.txt), Pillow, DejaVu Sans and g++ with C++17, allow about 3 GiB for ignored histories. Use single-threaded BLAS inside the parallel studies. The full historical suite needs earlier local archives.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/fem33empl
python3 -m fem.vibration.response --jobs 3
python3 -m fem.vibration.statistics
python3 -m fem.vibration.run --jobs 6
python3 -m fem.vibration.compare
python3 -m fem.vibration.parametric
python3 -m fem.vibration.figures
python3 -m fem.vibration.movie
python3 -B -m unittest -v fem.test_vibration
python3 -B -m unittest discover -v
```

All 108 tests passed here. For a subset use e.g. `python3 -m fem.vibration.run mode2 long_0`. Reduction expects all cases. Case suffix 0 indicates regular and other numbers in the seed position identify the generator seed. The response table uses `b4` and `b7` for alternative counts, `grid120` for occupied fine and `empty120` for empty fine, `tail` for modal cutoff probes. In the motion table velocities are m/s, forces are absolute maxima of 1 ms means and transverse positions are maximum absolute snapshot values. In energy.csv, sample is in ms, us is the integration step in µs and the four release comparisons plus planar have their own slip clocks. In the nonlinear NPZ files, cell columns are inline A, inline B, Ay, Ax, Az, Bx, By, Bz, leash and vertical foot force. Frames hold position and velocity in SI, including the ring and final COM. The anchors CSV averages complete 10 ms bins for selected histories. For spectra use the 1 ms data, with sampling and aliasing caveats.

## Independent assessment

1. **Spacing.** I would test irregular 3–5 m spacing for an empty, laterally driven line. Its improvement relative to equal pitch survives two mesh sizes at the selected excess and low friction. I would assign no general vibration or load reduction to irregular taping, particularly under a walker. Even the empty untaped case can have a lower peak.
2. **Mechanism.** Unequal effective bay lengths and tensions separate nearby resonances and concentrate some modes in one loop. Frequency splitting, altered phase and participation redistribute energy without requiring friction. Strong localized motion and larger backup or near-anchor forces can coexist with a smaller main response. The dissipative pulse adds a modest web-loss difference.
3. **Freestyle.** Vertical actuation can supply lateral energy through varying tension near 0.47 Hz with this adhering foot model. Two perturbation phases, a conservative control, refinement and the scalar stability calculation support this interpretation. There is little evidence for such growth at the fitted 0.303 Hz command. Exactly planar initial data stay planar.
4. **Future moving supports.** Supply both signed, simultaneous x,y,z histories. Resolve the 0.235 Hz transverse mode, 0.294–0.303 Hz vertical and axial motion, 0.47 Hz modulation, harmonics near 0.6 Hz, loop motion around 0.7–1.2 Hz and the empty response near 1.6 Hz. Include mixed 3–5 Hz waves and scan 6–18 Hz before refining higher bands. In regular ascent the full-record Hann band RMS at A over .05–.5 Hz is 444 N x, .40 N y and 217 N z, with x,z strongest at .299 Hz. At 3–6 Hz A-z is 29 N RMS, strongest near 3.94 Hz. At 6–18 Hz A-x is 31 N RMS, strongest near 16.22 Hz. Lateral RMS over 18–80 Hz reaches 4.0 / 3.3 N at A / B. Fast content merits measurement and refinement. At n = 120 the occupied lateral patch peak-force ratios average 1.22 at A and .68 at B. A single scalar multiplier would miss that asymmetry. Fixed-end reflections change under coupling. These are frequency priorities for a new coupled solve, with no design-load credit.
5. **Validation.** First measure lateral foot stiffness, relative slip, support timing and the three-dimensional COM and ring trajectory. Measure tape labels, clearance, loaded sliding and bay inventories. Repeat randomized matched impulses and sweeps empty and occupied at known tension, recording synchronized high-rate reactions at both supports. Check cyclic rubber and web laws, limiter engagement, instrument zero, temperature, wind and web exposure. Lateral drag, orientation effects and active balancing could narrow or suppress the predicted instability. All lateral results remain unvalidated.
