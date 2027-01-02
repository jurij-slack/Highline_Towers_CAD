# FEM 1 — Material integration and first coupled FEM simulation

Inspect the existing Highline_Towers_CAD repository, its documentation,
structural models, configuration system and available FEM infrastructure.

The objective is to perform the first geometrically nonlinear,
quasi-static FEM simulation of the existing installation, including
both towers, all twelve guys and the complete freestyle highline.

I have added the webbing material database and measured bungee
material JSON files to the repository.

## 1. Material architecture

Implement a reusable, configuration-driven material layer independent
of FreeCAD and the FEM backend.

Support:

- Linear elastic aluminium.
- Nonlinear webbing force–strain relationships.
- Measured nonlinear bungee force–strain relationships.
- Tension-only cable elements.
- Configurable generic guy materials.
- Material mass and gravitational loading.

Use SI units internally and document all conversions.

For bungees, interpolate the measured loading curves piecewise
linearly using engineering strain. The measured forces represent
complete assemblies. Preserve individual measurement runs and
their provenance.

Explicitly handle the unmeasured low-force region and flag any
evaluation outside the measured domain.

## 2. FreestyleV1 reference configuration

Reconstruct the following Line Solver test rig.

### General

- Reference span: 50 m
- CAD span: use the actual resolved installation geometry
- Unloaded pretension: 2000 N
- Walker mass: 72 kg
- Walker position: midpoint

### Bungees on each side

- Two parallel 4/30 bungees
- Equivalent measured assembly: B_4_60
- Resting length: 1.500 m
- Mass: 2 × 1.440 kg
- Two shackles: 2 × 0.108 kg
- Weblock: 0.215 kg
- Total termination hardware mass: 0.431 kg
- Support both B_4_60 and B_4_60_m2 measurements
- One external Dyneemite PRO backup per assembly, nominally 4 m
- Dyneemite PRO proxy for extension limiters

Keep the measurement run selectable.

### Webbing

- Outer main sections: Dyneemite PRO
- Outer backup sections: Dyneemite PRO
- Central trickzone: 5 m
- Trickzone main: Half Marathon
- Trickzone backup: Dyneemite PRO
- Webbing backup extra: 2.5% of unstretched length
- LSD-Tube and Project 44 protective sleeves
- Ideal massless intermediate connections

Model the coupled main and backup trickzone behaviour.

If the authoritative FreestyleV1 configuration is accessible,
use it to resolve remaining details. Otherwise document assumptions
and expose them through configuration.

## 3. Structural model

Reuse the existing structural geometry and connectivity.

- Model tower chords and diagonals with appropriate beam elements.
- Use the existing aluminium alloy and cross-sectional definitions.
- Preserve individual top plate attachment positions.
- Model all twelve guys as tension-only elements.
- Include gravity, pretension and geometric nonlinearity.
- Represent tower bases and ground anchors with configurable
  boundary conditions.

Establish and document reasonable initial assumptions for guy
stiffness, guy pretension, tower base constraints and top plate
load transfer.

Use an appropriate nonlinear FEM backend after inspecting the
existing environment. Prefer existing infrastructure where suitable.

## 4. Equilibrium and load cases

Implement staged equilibrium calculations:

LC0 — Structural self-weight.
LC1 — Guy pretension and tower equilibrium.
LC2 — Highline installation with 2000 N unloaded pretension.
LC3 — Standing 72 kg walker at midspan.

Determine unstretched webbing lengths consistently with the target
pretension and deformed equilibrium geometry.

Preserve material rest lengths between LC2 and LC3.

## 5. Independent numerical verification

First evaluate the highline with rigid supports at a 50 m span
and compare against the existing Line Solver FreestyleV1 results:

- Unloaded pretension: 2000 N
- Outer main cut length per side: 20.469123 m
- Standing sag: 3.636799 m
- Standing tower traction: 2528.482 N

Investigate discrepancies through differences in constitutive
models, geometry, mass distribution and discretisation.

Then evaluate the actual CAD span with rigid supports, followed
by the fully coupled deformable tower model.

Use independent engineering assumptions throughout. Reference
results are comparison values, not calibration targets.

## 6. Results

For every load case report:

- Tower head displacement vectors.
- Maximum tower von Mises stress and its location.
- Chord and diagonal axial forces.
- Tower bending moments.
- Tower base reactions.
- Individual guy forces and elongations.
- Ground anchor reaction vectors.
- Highline tension and sag.
- Bungee forces, lengths and strains.
- Main and backup load sharing.
- Equilibrium residuals and convergence diagnostics.

Generate visualisations of the deformed installation, tower stress
distribution and guy forces.

Export machine-readable results and provide a reproducible
command-line entry point.

## 7. Verification and documentation

Add focused tests for material interpolation, single-element
behaviour, pretension initialisation and global equilibrium.

Perform a basic mesh convergence study.

Document the implementation, assumptions, numerical results,
limitations and remaining uncertainties in FEM1.md.

Keep the implementation focused on the first static simulation.
Dynamic freestyle loading, fatigue, detailed joint modelling and
structural stability studies belong to subsequent phases.

Complete the implementation and execute the simulations where
possible. Report any genuine blockers and distinguish verified
results from provisional assumptions.
