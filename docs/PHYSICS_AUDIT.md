# Superconductivity audit decisions, 14 December 2026

**Material selection is suspended.** The current code computes conditional
observables. No output is a calibrated discovery probability. An unavailable
temperature stays null, including for known normal metals.

## Why the predictor was removed

The audit examined [the previous source tree](https://github.com/A1k1a/wvdm-sc-predictor/tree/e33dd8a45653291967d6cb2002b86dfb358eeeb8c17aae08406494916f8061da).
On its 20 structure-only cases there were five false positives and five false
negatives. Mean absolute error was 29.41 K versus 13.46 K for always reporting
zero. These figures describe a small stress test. The separate family refits
used a surrogate anchored to a prior calibration. The sensitivity experiment
froze low occupancies and did not vary every magnetic input. Neither study
supports a general robustness claim. The angle scan changed several variables.

Six of 26 structures changed at least one reported quantity under equivalent
cell replication. The structure classifier and ranker have been removed.
The original control scripts accept two hash-checked fixtures in their documented axes.
A changed file fails closed. This is a reproducibility restriction, not a
proof of invariance. The [batch pipeline](STRUCTURE_PIPELINE.md) separately tests ordered structures
using primitive cells, periodic images and representation checks. It leaves
ambiguous symmetry unresolved.

## Evidence required before a material calculation

1. Verify the same charged solution against the full equations, boundary
   conditions, stress balance, charge, magnetic moment and stability.
2. Derive its conserved internal response after removing translation.
   FL01–03 give zero driven scalar perturbation for conserved external sources,
   zero initial data and no incoming waves or internal boundary. Vacuum
   propagation alone supplies no core amplitude.
3. Compare binding at fixed charge with the same environment, basis, gauge
   and error budget in both calculations. SC13 applies to the stated
   instantaneous chain, zero momentum and singlet sector. A phonon reduction
   inherits SC08 and SC11. Require independent evidence of mobile charged pairs.
4. Establish thermodynamic stiffness and a justified transition criterion.
   Freeze model, numerical convergence requirements, exclusions and independent
   evaluation cases grouped by composition and pressure phase before testing.
   Report unresolved differences when numerical or model errors dominate.

The [registry](MATERIAL_INPUTS.md) cannot certify these steps. The count
of available temperatures measures coverage. No failed predictions are scored.

## Numerical checks

- **Oxygen bridge** (NU01–02, SC07). Compare both signed step sizes in
  [each embedded cluster](LCO_BRIDGE.md). A nonpositive clamped curvature
  fails the stable oscillator assumption. Preserve its sign. A positive value
  in a larger region cannot establish bulk stability. Repeat with an expanded
  or periodic quantum region using matched orbital gauge and mode normalization.
- **Copper** (CM02–03). Separate the geometry of a smooth single-root section
  from semiclassical orbit interpretation. Refilling two grids at fixed potential
  leaves the self-consistent density and core treatment untested. Further
  refinement is paused.
- **Uniform XY** (SC01–04, NU07–09). The simulation uses positive bare bond
  energies in eV and a periodic even grid. It returns dimensionless scaled
  in-plane helicities. It makes no bulk thickness conversion. Compare independent
  seeds, temperature spacing, equilibration and sizes. Stationarity of the
  update rules alone does not demonstrate mixing.
- **Crossings**. Only interior sign changes enter the candidate list. Linear
  interpolation assumes continuity and local monotonicity inside a bracket.
  Report exact isolated endpoint and interior touches separately. Consecutive
  sampled zeros define one unresolved interval. No intersection refers only to
  the sampled grid. Sampling errors can move or remove any candidate.

Identifiers refer to the shared workspace formula registry. They delimit
specific checks. A complete line-by-line physics review remains outstanding.
