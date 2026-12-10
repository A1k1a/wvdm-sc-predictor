# Physical assumptions and reproducible checks

The development series is 0.8.0.dev0. The archived v0.7.0 software remains
[available by DOI](https://doi.org/10.5281/zenodo.24961295). New physical
calculations prohibit empirical parameters. The historical commands still
implement the published phenomenology for comparison. No material in the
current benchmark has a complete, independently documented set of bare
phase couplings for the constrained calculation. Coverage for material
temperature prediction is **0/21**. Missing predictions remain unavailable.

## Reproduction

From the repository root with dependencies installed, run

```sh
python -m wvdm_sc.cli physics-constrained examples/physical_inputs.json
python -m wvdm_sc.cli benchmark --kernel alpha-em
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m wvdm_sc.cli compare > comparison.json
PYTHONPATH=. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python scripts/check_temperature_grid.py comparison.json
python -m pytest -q
```

The [synthetic example](../examples/physical_inputs.json) checks units and
solver behavior. Supply the source and physical conditions of each real input,
including phase, doping, pressure, temperature and uncertainty. The interface
checks presence and numerical domains. Scientific provenance still needs
human review. Each requested calculation is independent. There is no automatic
mapping from a diffraction factor or screened repulsion to pairing attraction.

## Constrained calculations

| Calculation | Inputs and meaning |
| --- | --- |
| `parabolic_scales` | Effective mass ratio and positive Fermi energy in eV relative to an isotropic parabolic band edge. Returns kF, π/kF and 1/(2kF) without an empirical floor. Choosing the latter as a short-range cutoff needs a separate derivation. |
| `london` | Local principal-axis London response from electron mass ratio and superfluid volume density. No empirical plasma or layer enhancement. At zero density the inverse square is zero and no finite depth exists. |
| `retardation` | Screened interaction in eV and per-spin DOS per eV in the same site or channel normalization. Returns dimensionless μ, μ* and the corresponding energy. The leading logarithm requires well-separated electronic and phonon cutoffs. The code rejects reversed cutoffs. Check separation and applicability to correlated or multiband systems separately. |
| `debye_waller` | Mass in atomic mass units, Debye temperature and sample temperature in K, momentum transfer in inverse Å. Integrates the isotropic Debye spectrum including zero-point motion. Returns the one-axis displacement variance and both amplitude and intensity attenuation. A bridge stiffness proxy cannot silently replace the Debye temperature. |
| `sheet_stiffness` | Electronic effective mass in electron masses and either sheet density in m⁻² or volume density in m⁻³ with thickness in m. Returns ℏ²n₂D/(4m*) in eV. Zero density gives zero stiffness. Measured superfluid density or penetration depth may reveal the outcome and belongs only in conditional analysis. |
| `uniform_xy` | Positive, temperature-independent bare in-plane and perpendicular bond energies in eV for one identical square layer per cell. The in-plane input can also be a sheet-density object with independently derived bare weight. The square-lattice mapping equates continuum gradient energy to the small-angle bond energy. Supply cubic sizes, a temperature grid, sweep counts and seed. |

For the last calculation the NumPy sampler uses unit plane weights and periodic
boundaries. For each adjacent pair of sizes it reports all linearly interpolated
crossings of LΥ/(kBT). Inspect the curves, repeat seeds and increase sizes,
equilibration and sampling. Empty or multiple crossings do not select a unique
transition. The small synthetic example is deliberately a smoke test. The
method assumes a homogeneous 3D phase model and cannot predict pair formation,
isolated 2D BKT transitions or inequivalent multilayer bonds. Feeding measured
renormalized stiffness into thermal XY sampling risks counting fluctuations twice.

Physical references include [Coulomb retardation](https://arxiv.org/abs/1212.2975),
[phase stiffness](https://doi.org/10.1038/374434a0),
[displacement conventions](https://www.iucr.org/who-we-are/commissions/commission-on-crystallographic-nomenclature/published-reports/adp)
and [phonon displacement formulas](https://phonopy.github.io/phonopy/formulation.html).

## Historical comparison

[Machine-readable results](../data/kernel_comparison.json) include individual
temperatures, family membership, fold scales, input and source hashes, backend
versions and numerical settings. The paired CPU run uses seed 42, requested
12 × 12 × 8 lattices, 90 equilibration and 90 measurement sweeps, and the
legacy 64-temperature grid starting at 2 K. The solver adjusts depth for layer
periodicity and can extend the upper endpoint. Two unmeasured designs are
excluded. Predictions above 1 K count as positive for both classes. This is
a reporting convention. All measured positive cases here exceed 1 K.

| Historical comparison | All MAE (K) | SC MAE (K) | R² | FP / 6 | FN / 15 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed YBCO scale | 5.74 | 8.03 | 0.9850 | 0 | 0 |
| Fixed electromagnetic α | 6.87 | 9.62 | 0.9772 | 0 | 0 |
| Six-family refit of the legacy scale | 9.78 | 13.69 | 0.9542 | 0 | 1 |

On the eight historical holdout cases the two fixed variants give all/SC MAE
of 7.99/12.78 K and 9.30/14.88 K. The family refit uses other holdout cases
in training. Its subset scores cannot be interpreted as independent holdout
predictions. Only the historical refit trains on five families. Fixed variants
give the same pooled scores when grouped by family. Their comparisons reuse
the original assumptions and the data that motivated the change.

The overall R² obscures errors. For the three covalent/boride/A15 systems
the two fixed variants have negative within-family R². The two hydrides have
MAE 12.35 and 24.35 K respectively. Small families make those estimates
unstable. Seeing zero false positives in six selected controls gives little
precision. Even under independent representative sampling the two-sided
exact 95% binomial upper limit would be about 46%. The historical structure-only
test had 50% balanced accuracy on 20 cases.

The product α(ε/4)^0.60 is invariant under a change of the dielectric reference
to R accompanied by α → α(R/4)^0.60. A reference near 3.77941 would reproduce
the electromagnetic value by convention. The paired comparison holds 4 fixed.
Identifying the effective coupling with a fundamental constant requires an
independent microscopic matrix element and normalization.

## Temperature resolution

The historical comparator retains its endpoint convention for reproducibility.
The CLI diagnostic report and interactive summary flag unresolved endpoints
and withhold derived observables. The historical Python result fields retain
their numerical convention. Call `wvdm_sc.report.unresolved_crossing` before
interpreting a simulation. A pre-screen exclusion is a separate model decision.
The FeSe family refit returned zero without resolving an interior transition.
It is counted above as a miss and flagged in the JSON. A post-hoc grid check
is stored [separately](../data/temperature_grid_check.json). It uses the
same couplings and requested lattice with three seeds. Never substitute a
preferred rerun into the primary scores.

| Case | Measured | Original grid, seeds 42/43/44 | Finer grid, same seeds |
| --- | ---: | --- | --- |
| FeSe, family refit | 8.5 K | unresolved for all three, historically stored as 0 K | 1.7 / 1.7 / 1.7 K |
| CaC₆, fixed baseline | 11.5 K | 25.7 / 26.2 / 26.2 K | 25.0 / 25.3 / 25.1 K |

The finer run starts at 0.25 K with 128 temperatures. The solver uses an
upper limit of 32 K for FeSe and automatically expands it to 80 K for CaC₆.
The FeSe estimate changes classification at the reporting threshold but
still underpredicts the measured temperature. CaC₆ remains high. The change
also affects replica spacing and mixing. These checks do not establish
convergence. Treat an unresolved endpoint as censored in future inference.

## Remaining limits and release checks

- **Parameter accounting.** The nine proposed changes omit empirical extraction
  rules, screening floors, magnetic and SOC multipliers, inner-layer weights,
  stiffness thresholds, London enhancements, gap estimates and the transition
  interpolation. The old code also rounds couplings before simulation. Use the
  archived snapshot for exact historical reproduction. Keep all of these choices
  outside new physical predictions.
- **Experimental independence.** Published labels, occupancy, moment and family
  rules have influenced development. Surrogate anchors use the YBCO scale even
  when cuprates are held out. The partial-prior experiment retains curated inputs.
  Record the source of each field and freeze a new external set before inspecting
  its labels. Separate pressure phases and group related compositions.
- **Uncertainty.** Legacy block intervals now delete the same block from helicity
  and interlayer coherence and use the jackknife scaling factor. Four blocks,
  possible autocorrelation, unequal block lengths and the grid floor limit
  coverage. Input scenario percentiles and normalized squared correlations
  depend on chosen priors. They cannot quantify experimental discovery odds.
- **Mechanism.** The angle scan co-varies spacing, dielectric response and band
  parameters. Residuals cannot identify a unique missing interaction. Verify
  pairing scales, dielectric dispersion, structural and magnetic stability,
  anisotropy and phase stiffness independently before ranking candidates.
- **Historical reporting.** The revised preprint reports statistics recomputed
  from its rounded table, counting combined control rows separately. The current
  paired run has a different grid. Keep these results separate. Regenerate old
  figures and candidate scenarios under a documented configuration before
  publishing new numerical claims.
