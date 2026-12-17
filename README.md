# WvdM superconductivity research

This project tests whether the Williamson–van der Mark electron hypothesis
can supply a measurable contribution to charge response, pairing and transport.
**There is currently no independently derived material transition temperature.**
The empirical predictor, material ranking and fitted fallback paths have been
removed. See the [audit decisions](docs/PHYSICS_AUDIT.md) for the failure cases
and the evidence needed to resume prediction.

## What can extend across a crystal?

An [explicit field reconstruction](docs/EXTENDED_FIELDS.md) produces strong lattice-scale energy modulation while the extra Gauss charge averages to zero. For a smooth linear scalar field, regular intraband transitions below the speed of light carry no such charge, even at reciprocal lattice transfers. A [two-direction test](evaluation/AXIAL_AUDIT.md) gives slow planar motion with an imposed axial scale. Canceling the mean axial flow still leaves local circulation in some coherent superpositions.

An extra charge assignment and fermionic antisymmetrization give a conditional exchange integral. The lowest angular harmonic moves from 2 to 4, 6 and 8 as the number of directions doubles from four to eight and then increases to twelve and sixteen. The four-direction result cannot establish d-wave selection.

The [profile comparison](docs/EXPANDED_SCREENING.md) retains [all 21 historical systems](evaluation/expanded_comparison.csv). Twelve have conditional crossings and nine lack inputs. The [upper bounds](evaluation/expansion_bounds.csv) exclude a crossing at 93 K for YBCO and 8.5 K for FeSe even without repulsion, under the specified single-band phonon assumptions. Changing only the shape of the static charge cannot repair these cases.

| Reference used for H₃S | Boosted point MAE (K) | Extended profile MAE (K) | No repulsion MAE (K) |
| --- | ---: | ---: | ---: |
| Historical 203 K | 17.66 | 15.07 | 17.33 |
| 200 GPa comparison at 172 K | 15.07 | 16.00 | 19.91 |
| 200 GPa comparison at 184 K | 16.07 | 15.00 | 18.91 |

Each row averages the same twelve primary cases, including Cu and Au. Only the H₃S comparison changes. The apparent improvement depends on the reference pressure. The ten positive historical cases alone give 21.19, 18.08 and 20.77 K respectively. These are post-solve diagnostics of conventional inputs and trial profiles. The WvdM material prediction count remains zero.

## What changes when the ring plane can rotate?

A [coherent orientation calculation](docs/ORIENTATION_EXCHANGE.md) gives a nonzero electric spin-flip amplitude if a quantum spinor is supplied. A complete first quartet fixes the antisymmetric to scalar spectral ratio at −1/2. The circulating field then supplies only a third of the assumed angular momentum. The vacuum term favors a triplet and is much too small to explain the observed temperature scales.

The [combined comparison](evaluation/all_controls.csv) now covers twelve of 21 systems. Two [elemental controls](docs/NOBLE_CONTROLS.md) give small positive crossings. No threshold turns them into zero. The [post-solve diagnostic](evaluation/operator_deficit.csv) quantifies how far the computed operators are from instability at the reference temperatures.

At the YBCO reference of 93 K the largest dimensionless eigenvalue in the nominal point model is 0.190. A crossing requires one. On the same finite grid, replacing a boosted point charge by a uniform ring changes the operator by only 0.00000854 in spectral norm. A [separate uniform-frequency bound](evaluation/check_deficit.py) on this size effect alone gives less than 0.000055, even with infinitely many frequencies. This comparison cannot establish the true infinite-grid crossing.

Regenerate the combined table with `python -m evaluation.all_controls > evaluation/all_controls.csv`. The two source PDFs are needed only to regenerate the upstream spectra.

## What the internal field can supply

The [guided-field calculation](docs/CHIRAL_RESPONSE.md) derives a directional electric spectrum from electric and magnetic modes under an explicit charge hypothesis. Every projection on two internal states has at most one spin axis. This rules out a nonzero isotropic exchange from these vertices at fixed centers. The [mobile comparison](evaluation/chiral_response.json) separates the splitting from added fermionic hopping.

A [common screening test](docs/DENSITY_CONTROL.md) now yields ten conditional pairing crossings with no fitted pseudopotential. The [ten-system calculation](evaluation/control_comparison.csv) excludes the separately digitized elemental curves. The finite ring size shifts the matched boosted gas results by less than 0.0003 K. The weak phonon channels still miss FeSe and YBCO by orders of magnitude.

For Nb₃Sn the [published spectrum and DOS test](docs/SOURCE_SPECTRUM.md) shifts the pairing crossing from 24.7 to 21.2 K when electronic energy dependence is restored at fixed phonons. The published inputs give materially different comparisons for MgB₂ as well.

## Exchange and multiband pairing

[Two stationary doublets](docs/VIRTUAL_EXCHANGE.md) acquire a spin coupling through virtual electric transitions under additional quantum assumptions. Its sign depends on the interaction tensor. The static vacuum term favors triplets in this model.

A [pair of explicit models](docs/VIRTUAL_EXCHANGE.md#what-can-one-electron-measurements-identify) has identical charge distributions, orbital moments and scalar electric dipole response at every frequency. Their second-order spin interactions differ by a factor of five. The distinguishing quantity is the spin-dependent part of the transition spectrum.

[Screened sheet calculations](docs/MULTIBAND.md) now cover CaC₆, MgB₂ and H₃S. See the [21-system comparison](evaluation/sheet_comparison.csv) for separate pressure references, missing inputs and necessary phonon scales.

The [16 individual cases](evaluation/sheet_cases.csv) separate input choices that give different results. The minimum and maximum in the summary are extrema of discrete runs. For MgB₂ no run gives 39 K. Each error column compares the screened midpoint with one endpoint of the reference. Regenerate the cases after the multiband run with `python -m evaluation.compare_sheets --details > evaluation/sheet_cases.csv`.

## Cross-material test

The [spectrum scan](docs/BROAD_SCAN.md) checks 1,219 JARVIS records.
494 have usable positive spectra. Four reach a conditional pairing
scale of 40 K on the original grid, three also do so in a single-pole
control, and none reach 77 K. Across ten matched experimental references,
eight pairs contradict a shared positive, nonincreasing frequency filter
as the sole correction. See the [per-record results](evaluation/spectrum_scan.csv)
and [separate comparison](evaluation/shared_response.json).

The [screened calculation](docs/SCREENED_ONSET.md) includes an independent
energy-dependent Coulomb matrix in two elemental controls. A separate
[static-window test](docs/STATIC_WINDOW.md) asks which instabilities
survive arbitrary repulsion under a flat frequency projection, with
integer witnesses for 15 structures at 10 K and two at 20 K across
both spectral representations.

An independent [phase and reference audit](evaluation/PHASE_AUDIT.md)
checks 250 MC3D entries. On 69 strictly positive experimental intervals,
a single phonon pole per material and a shared positive, nonincreasing
response alone imply R² ≤ 0.814057. This is a conditional upper bound.
The finite-band solver includes additional physics outside this test.

## Run the controls

Use Python 3.11 or later in a fresh virtual environment. From the checkout run

```sh
python -m pip install -e '.[dev]'
wvdm-sc materials
wvdm-sc extended-fields --period-a 3.82
wvdm-sc pair-scale
wvdm-sc direct-pair --distance-a 3.82 --temperature-k 295
wvdm-sc collective-pair --a-angstrom 3.82 --b-angstrom 3.89 --height-angstrom 0.26864
wvdm-sc finite-pair --t 1 --coupling 1 --phonon 400 --onsite 1 --neighbor 0.125
wvdm-sc slow-pair --lattice bond --t 1 --coupling 8 --phonon 0.03125 --onsite 1 --neighbor 0.125
wvdm-sc two-electrons --distance-a 3.82
wvdm-sc virtual-exchange --distance-a 3.82
OPENBLAS_NUM_THREADS=1 wvdm-sc multiband
OPENBLAS_NUM_THREADS=1 wvdm-sc exchange
OPENBLAS_NUM_THREADS=1 wvdm-sc loop-check
wvdm-sc physics-constrained examples/physical_inputs.json
wvdm-sc field-response examples/field_response.json
python -m pytest -q
```

| Command | What to inspect |
| --- | --- |
| `materials` | [Input coverage](docs/MATERIAL_INPUTS.md) for 21 systems. Twelve have partial evidence, three have references only and six lack records. All temperatures are null. |
| `extended-fields` | [Real fields, conditional vertices and angular checks](docs/EXTENDED_FIELDS.md). |
| `expanded-screening` | [Static profiles and a zero-repulsion comparison](docs/EXPANDED_SCREENING.md). The elemental PDF adds Cu and Au. |
| `pair-scale` | [Conditional pairing temperatures](docs/PAIR_SCALE.md) from independently computed phonon inputs, including an electromagnetic sensitivity test. |
| `direct-pair` | [Two-charge tests](docs/DIRECT_PAIR.md) of static induction, neutral exchange and the absence of a charge transfer term. |
| `collective-pair` | [Moving ions and internal response](docs/COLLECTIVE_PAIR.md) and an independent [square-lattice d-wave binding test](docs/STAR_PAIR.md). |
| `finite-pair` | [Two-carrier energy test](docs/FINITE_PAIR.md) with explicit phonons and repulsion. The example uses synthetic ratios. |
| `slow-pair` | [Slow phonons and repulsion](docs/SLOW_PAIR.md) using all phonon numbers in two trial states. The example uses synthetic ratios. |
| `two-electrons` | [Two-electron sources, phase and magnetic exchange](docs/TWO_ELECTRONS.md). Separate scripts test [dynamic screening](docs/ENVIRONMENT.md) and [finite doping](docs/DOPED.md). |
| `orientation-exchange` | [Quantum orientation, spectral rank and vacuum spin flips](docs/ORIENTATION_EXCHANGE.md). |
| `noble-control` | [Cu and Au cumulative spectra](docs/NOBLE_CONTROLS.md) requiring the reviewed PDF. |
| `chiral-response` | [Field reconstruction and the spin rank test](docs/CHIRAL_RESPONSE.md). |
| `density-control` | [Ten common gas controls with low-temperature checks](docs/DENSITY_CONTROL.md). |
| `source-spectrum` | [Independent RPA and vector spectrum checks](docs/SOURCE_SPECTRUM.md) requiring the reviewed PDF. |
| `virtual-exchange` | [Spin ordering and compact-charge bounds](docs/VIRTUAL_EXCHANGE.md) with and without an assumed gap floor. |
| `multiband` | [Screened sheet comparisons and necessary scales](docs/MULTIBAND.md). |
| `exchange` | [Spin exchange and singlet spectra](docs/EXCHANGE.md) on four and eight sites. The [Y/Ba calculation](docs/YBCO_CAGE.md) and ten-site check have separate replay scripts. |
| `screened-onset` | [Finite-band controls](docs/SCREENED_ONSET.md) with independent DOS, phonons and static W. |
| `spectrum-scan` | [Multi-frequency pairing intervals](docs/BROAD_SCAN.md) from two checksum-pinned archives, with explicit exclusions and temperature queries. |
| `loop-check` | [Matched pairing kernels](docs/LOOP_KERNEL.md) at four frequency cutoffs for nine systems. See the [80-bin YBCO check](docs/YBCO_SPECTRUM.md) for the separate s and d projections. |
| `physics-constrained` | Explicit quantities with units and provenance. The synthetic example includes a uniform XY simulation. Inspect every crossing report before interpreting the curves. |
| `field-response` | [Binding and twist response](docs/FIELD_RESPONSE.md) from supplied energies. The example tests conventions with synthetic inputs. |

## Batch structure analysis

[Process ordered CIF files and Materials Project snapshots](docs/STRUCTURE_PIPELINE.md)
with `wvdm-sc structures`. The pipeline reports periodic geometry, symmetry
ambiguities and missing evidence. It rechecks theory on every run and can
reuse geometry across theory revisions.

## Research record

- [Eight quantum La neighbors](docs/LANTHANUM_CAGE.md) change the sign of
  the local four-oxygen curvature in an embedded La₂CuO₄ calculation.
- [Collective electromagnetic response](docs/CORE_SHEET.md) tests electric
  dipoles across a layer and four magnetic moments with a moving oxygen cage.
- [Four-oxygen calculations](docs/FOUR_OXYGEN.md) test signs of bond derivatives,
  clamped curvature, field gradients and electronic screening in two geometries.
- [Low-frequency response](docs/LOW_FREQUENCY.md) separates propagation from
  an unknown internal dipole response.
- [Pairing and transport](docs/PAIRING_CHANNELS.md) tests binding and charged motion
  independently. [Oxygen bridge calculations](docs/BRIDGE_RESPONSE.md) distinguish
  magnetic exchange from hopping.
- [La₂CuO₄](docs/LCO_BRIDGE.md) provides a conventional embedded-cluster control.
  The restoring curvature changes sign when the quantum region changes.
- [Microscopic controls](docs/MICROSCOPIC_TESTS.md), [periodic calculations](docs/PERIODIC_CONTROL.md)
  and [copper PAW results](docs/CU_PAW.md) document normal-state checks and errors.

For reproducibility cite the exact commit. Research rules are in [agent.md](agent.md).
The project uses the [MIT license](LICENSE).

A1k1a initiated the project. Gemini 4 Carbon and Gemini 4 Neon assisted with
early development. ChatGPT (OpenAI) contributed physical checks, software,
validation and documentation.
