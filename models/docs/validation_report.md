# CAD validation report

Run on 2026-12-01 with the Conda `freecad_env`: FreeCAD 26.3.0, Git commit `a4ce44d33b7e42e16cb8156058a1894237042ab4`, OCCT 8.0.1. Reproduce with `scripts/generate_cad.sh` and `scripts/validate_cad.sh`; the latter also writes `validation/cad_results.json` on success.

**Result: preliminary CAD and export checks passed. This is not validation of the actual installation or a structural safety assessment.**

- A hollow tube was built, validated, saved and reopened as FCStd, exported to STEP, and reimported with matching volume.
- Four independent configuration tests passed for the requested section stack, tube wall positivity, initial corner-hole arrangement, bungee dimensions and unique anchor labels.
- The complete saved FCStd was reopened. All stored shapes are non-null and valid. All 264 tube shapes have one solid each; exported cross-section formulae, volume, centreline length and tube bounding positions agree. The largest relative tube-volume difference was approximately 5 × 10⁻¹³.
- The 511 structural elements have unique identifiers and unduplicated node pairs; all element endpoints form one connected graph. Every corresponding saved centreline edge has the exported endpoints. The 274 exported nodes also include intentionally unconnected base-centre reference points. Connectivity alone does not establish a correct FEM formulation.
- Configured tower stack, chord endpoints, section interface coordinates, plate shape and initial hole locations, ground anchors and tower attachment coordinates were checked. Highline-to-bungee node connectivity and separate bungee geometric, rest and maximum lengths were checked.
- STEP reimport and solid-count/volume comparisons passed for all three section exports, both tower exports, the truss assembly and the plate. The structural-centreline STEP reimported with 511 edges.
- An offscreen GUI reopen confirmed that the centreline group is initially hidden and truss colors are stored.

## Limits and open items

The tests establish consistency of the implemented provisional geometry, not its agreement with as-built geometry. In particular, exact diagonal pitch, end geometry, face phase, H34V/X34V layout differences and any additional end members are unknown. The two A1 and A4 paired lines shown in the plan are not yet individually represented. All anchor coordinates and attachment positions are provisional; some line material assignments are unknown or provisional. Tube ends overlap chord surfaces rather than being coped; no intersection/contact or interference analysis was performed. The straight highline is not mechanically equilibrated, and individual guy pretensions, cable stiffnesses, bungee law, many material properties and HAZ properties remain undefined. Rigid section and plate interfaces are abstract assumptions, and no physical support conditions are assigned. Additional hole positions are unknown. See the [inventory](data_inventory.md), [assumptions](assumptions.md), and [FEM handover](fem_handover.md).
