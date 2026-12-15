# Superconductivity research rules

**Mandatory rigor rules take precedence over historical instructions.**
Use only registered entries in the [shared formula library](../formula-library/README.md).
Before any derivation, computation, implementation or report, check IDs, units,
assumptions, boundaries and precision for every definition, law, theorem,
criterion, model and numerical method. Classify, register and validate missing
items immediately before use, including new project results, intermediate lemmas,
changes of domain and imports from other branches. Cite IDs and applicability locally.

Distinguish exact under stated premises, approximate and unresolved. Propagate
dependencies, model assumptions, truncation order and uncertainty. Document
convergence and prove any cancellation. Unresolved items are for review only.
Hypotheses support conditional conclusions only. Empirical models remain restricted
to historical reproduction. Stop affected work if the library or required conditions
are unavailable.

**Use recent AI-assisted mathematical discoveries and methods on GitHub.**
Look for original repositories, papers and reproducible proofs or code.
Record sources and assumptions, verify the results independently and distinguish
proofs from numerical evidence and conjectures. The ban on empirical parameters
still applies.

**Keep this project in English.** Use English for documentation, code comments,
messages, interfaces and figure labels. Keep standalone particle-model research
in a separate project outside this repository.

All project agents may consult other branches for ideas. When reusing results, record the source branch and commit, verify the assumptions independently and preserve concurrent work.

> **Attribution**: Specification and reference engine co-developed with the assistance of **Gemini 4 Carbon** and **Gemini 4 Neon** from an initial human conceptual seed. ChatGPT (OpenAI) reviewed the model, implemented constrained calculations and validation fixes, and revised documentation.

## Keep theory and engineering synchronized

Every theory change must review `evidence.REQUIRED`, `batch.assess` and the
[batch contract](docs/STRUCTURE_PIPELINE.md) in the same commit. Add tests
for new conditions, uncertainty, missing evidence and invalidation. Stage
new sources before running `python scripts/sync_theory.py --write`. Inspect
the changes, run the snapshot check and tests, then rerun affected batches.
Do not refresh a digest to silence a failed review. Preserve earlier reports
under their own revision. Never infer material evidence from file names.

## Superconductivity research priority

Follow the [charge and pairing checks](docs/PAIRING_CHANNELS.md). Prioritize a
stable charged solution, its low-frequency response, and independent tests
of binding, pair transport and collective stiffness. Keep the Cu neck as a
normal-state comparison. Further refinement is paused and full Fermi surface
reconstruction is optional. Separate a neutral internal phase from a charged
pair phase. A half-flux period alone is insufficient. Distinguish conventional
bond coupling from a WvdM-specific correction. Derive both from matched
inputs before using either to predict a material transition.
Follow the [oxygen displacement checks](docs/BRIDGE_RESPONSE.md). Separate magnetic exchange from hopping, preserve orbital phases and mode normalization, and test retardation before using a static interaction.
In the [La₂CuO₄ cluster](docs/LCO_BRIDGE.md), record the quantum region, orbital gauge and signed displacements. Use the [scalar response derivation](docs/LOW_FREQUENCY.md) to distinguish core matching from vacuum propagation.

## Mandatory rule for new physics

**Do not use empirical parameters.** New models must not use fitted or
hand-selected physical parameters. Prohibit
Tc calibration, material exceptions, hidden priors, empirical cutoffs, bonuses,
floors and fallback values, including inside the solver and postprocessing.
Never hide a fit in a normalization, choice of functional form or data selection.
Allow physical constants, derived factors and independently sourced material
inputs with units, conditions and provenance. Keep numerical controls separate,
record them and test convergence. Missing inputs must produce an explicit
unavailable result. Keep measured superconducting observables in conditional
analyses only. Do not use labels to construct prediction inputs.

Do not restore the retired predictor, ranking, calibration or fallback paths.
Follow the [audit decisions](docs/PHYSICS_AUDIT.md). Keep unresolved crossings
and unstable modes out of material estimates. Preserve signed curvatures.
Run the tests and check packaged data outside the source tree.

Maintain the [independent input registry](docs/MATERIAL_INPUTS.md) without target labels. Run `wvdm-sc materials` to inspect coverage. Preserve source conditions, uncertainty and band identity. Keep reference-only records out of predictions.

Distinguish hypotheses inherited from WvdM, independent observations, additional approximations and demonstrated contradictions. For [field response](docs/FIELD_RESPONSE.md), document the upstream energy functional and gauge convention. Never substitute the electron rest energy for a material energy or infer a transition from a pair binding energy alone.

Follow the [microscopic tests](docs/MICROSCOPIC_TESTS.md). State the filling rule, dispersion and density assumptions whenever deriving a Fermi energy. Keep vacuum, crystal and independent XY controls separate. A normal charge twist cannot supply a superconducting bond by itself.

For [periodic calculations](docs/PERIODIC_CONTROL.md), distinguish a loop path from an observable charge distribution. Check basis and momentum convergence separately from physical assumptions.
