# Screened pairing and necessary phonon scales in the 21 systems

This comparison retains the original input subset. The newer [gas controls](DENSITY_CONTROL.md) include separate bismuthate calculations.

Three systems now have conditional finite-band comparisons with
independently supplied static repulsion. Nine have an unscreened
isotropic pole calculation. Eleven have total electron–phonon coupling
for a necessary-scale test. These groups overlap. There are **zero
independently derived WvdM transition temperatures**. No score on
21 predicted temperatures is available.

The [complete comparison](../evaluation/sheet_comparison.csv) joins
[frozen calculations](../evaluation/multiband.json) to old references
after solving. All reported temperatures are in K. Each range is over
specified input conventions, with no probability coverage. The numbers
are linearized pairing crossings, conditional on the electronic model.

| Inputs | Phonons alone | With screened repulsion | With repulsion and common low-frequency Φ | Reference |
| --- | ---: | ---: | ---: | ---: |
| CaC₆, one sheet, block width | 29.4 | 13.1–14.2 | same | 11.5 |
| CaC₆, three sheets, block width | 35.0 | 18.4–19.6 | 14.3–15.4 | 11.5 |
| MgB₂, Table 1 | 60.7–62.9 | 27.6–28.8 | 9.0–11.4 | 39 |
| MgB₂, alternate coupling matrix | 78.4 | 43.1–43.7 | 22.4–23.6 | 39 |
| H₃S at 200 GPa | 214.3–214.5 | 152.7–156.9 | same | 172–184 |

The MgB₂ comparison changes only the allowed electronic subspace within
each row. A common anomalous self-energy Φ costs substantial pairing strength.
Changing the upstream matrix also shifts the result substantially. Neither
matrix was selected for agreement. More electronic resolution alone does
not guarantee improvement in CaC₆. For H₃S a flat density of states
omits a peak near the Fermi level. At this resolution adding the
hypothetical [WP01 vertex](LOOP_KERNEL.md) does not improve any bracket.
There is no derivation connecting the [stationary exchange](VIRTUAL_EXCHANGE.md)
to the moving electrons in these inputs.

## Input audit

WB04–06 use the [label-free input registry](../data/independent_inputs.json).
The printed values have unknown physical uncertainties. No value of μ*
or electronic scale is fitted to a transition.

- [Pellegrini et al., published Table 1 and section 3](https://publikationen.bibliothek.kit.edu/1000145796/148723136#page=7)
  give the static μ from W at the Fermi surface. For MgB₂ the partial
  densities per eV, spin and cell are 0.145 and 0.191. Their order is
  σ, π. The diagonal λ are 0.812 and 0.267, both diagonal μ are 0.19.
  The cross entries are 0.199 and 0.07. The two diagonal energies are
  60.8 and 56.7 meV and the cross energy is 51.3 meV. The single cross
  row leaves the normalization ambiguous. Treat both entries as forward,
  already symmetrized or reverse, and impose reciprocity in each case.
  Use only the [undoped electronic half-width estimates](https://arxiv.org/pdf/cond-mat/0310284#page=3)
  of 0.5 and 3 eV from the separate bandwidth study.
- For CaC₆ the same Table 1 gives λ = 0.78, μ = 0.27 and 30 meV.
  Section 3.1 describes a 5 eV Coulomb block within a 20 eV valence
  bandwidth. Test each as full and half width in a symmetric rectangle.
  The wider valence comparison gives 15.06–15.91 K for one band and
  20.46–21.35 K for three. A flat band does not reconstruct the block
  matrix in that study.
- [Massidda et al., p. 9](https://arxiv.org/pdf/0811.2194#page=9)
  give separate densities and symmetric phonon potentials for three CaC₆
  sheets and two MgB₂ sheets. Multiply only within that source to form
  λᵢⱼ = Vᵢⱼ Nⱼ. For CaC₆ these products differ from the printed λ matrix
  by up to 0.00668. We preserve reciprocity using the potential products.
  The three-sheet sensitivity case assumes the same phonon energy and
  width for all sheets and a constant Coulomb potential, μᵢⱼ = μ pⱼ
  with normalized densities p. The alternative MgB₂ case replaces the
  phonon coupling and density weights, retaining the original symmetric
  Coulomb matrix, energies and widths. These are transfers between sources.
- For Im-3m H₃S use the [200 GPa anharmonic column](https://arxiv.org/abs/1502.02832)
  with λ = 1.84 and 92.86 meV. [IsoME, supplement Table II](https://arxiv.org/pdf/2503.03559#page=15)
  supplies μ = 0.29 and an approximate bandwidth of 20 eV. Again test
  full and half width. Do not import the paper's frequency cutoff.
  The historical 203 K value is associated with [155 GPa](https://www.nature.com/articles/nature17175).
  The [200 GPa comparison](https://arxiv.org/pdf/2503.03559#page=14)
  uses the 172–184 K range in supplemental Table I. This is a secondary
  reference, separate from solving. Other old references remain development
  labels without a general guarantee of matched samples or conditions.

## Multiband equations

WB01–03 specialize the [finite-band equations](SCREENED_ONSET.md) to
constant density on [−Bᵢ,Bᵢ] per sheet. Hold the chemical potential
fixed and omit the electronic band shift. For any reciprocal matrix
L define L̂ᵢⱼ = √(pᵢ/pⱼ) Lᵢⱼ so L̂ is symmetric. Set t = kBT,
ωₙ = πt(2n+1), and use meV throughout. On active positive frequencies

    Dᵢⱼₖ = λᵢⱼ / [1+(2πtk/Eᵢⱼ)²]
    D±ᵢⱼₙₘ = Dᵢⱼ|n−m| ± Dᵢⱼ,ₙ₊ₘ₊₁
    Aᵢₙ = ωₙ + 2t Σⱼₘ D⁻ᵢⱼₙₘ atan(Bⱼ/Aⱼₘ)
    gᵢₙ = 2t atan(Bᵢ/Aᵢₙ)/Aᵢₙ.

The loop control multiplies D by the squared WP01 filter before both
foldings. Start at A = ω, test relative residual below 10⁻¹¹ and stop
on failed convergence. WP03 applies the convolutions by odd and even
reflection respectively. The anomalous field variable is √(pg) Φ.
The symmetric instability kernel is √g (D̂⁺ − 2M) √g with M = μ̂
acting at every frequency. The factor two counts both signs.

Above active order N set A = ω and zero all phonon rows and columns.
Retain static M. The sum τᵢ of gᵢₙ for n ≥ N is the integral from 0
to Bᵢ of the digamma tail JW04. The high solution divided by √g is
constant in frequency within a sheet. For active weighted sums y it
satisfies h = −2M(y + diag(τ)h). Thus, at the crossing, replace M by

    M_eff = [I+2M diag(τ)]⁻¹ M.

This is a Schur complement of the static tail, valid for positive
semidefinite M. The reduced spectrum is used to detect the crossing
of one. Away from the crossing its eigenvalues need not equal the full
ones. At each active frequency constraining Φ to be common projects
onto the normalized vector √(pg), leaving the normal state unchanged.
The variational principle bounds this projected eigenvalue from above
by the unrestricted one at that temperature.

The [tests](../tests/test_multiband.py) compare against a dense
two-sheet matrix, a million-term electronic sum with a WB09 remainder
bound, and the [separate one-band solver](../wvdm_sc/screened.py).
Screened runs use N = 128, 256, 512, 1024 and bisection width ≤0.005 K.
The last doubling moves the midpoint by less than 0.01 K in these
16 cases. Other controls use 1024. These are numerical checks.
No uniqueness, input precision or phase-stiffness claim follows.

## A bound independent of the phonon line shape

WB07–11 apply to the flat Fermi-surface projection of [JV01](BROAD_SCAN.md)
with the full reflected mass subtraction, separate from the finite-band
model above. For each sheet let λ be the total positive normal weight
summed over destination sheets, E an upper bound on that row's weighted
rms phonon energy and X = E/(2πkBT). A necessary condition for an
instability is that at least one row satisfy

    1 ≤ λ Σⱼ≥1 [4j/(4j²−1)] X²/(X²+j²).

The condition also covers signed pairing if every transfer magnitude
is bounded by its corresponding positive normal transfer, including
at zero lag. A negative semidefinite extra term preserves the exclusion.
It does not apply to arbitrary additional attractive interactions.

**Proof.** Take absolute values of the trial amplitudes in the weighted
Rayleigh quotient. Use reciprocity and 2xy ≤ x²vⱼ/vᵢ + y²vᵢ/vⱼ
with positive weights vₙ = 1/√(2n+1) common to all sheets. The top
eigenvalue is bounded by the maximum weighted row ratio. For each
source sheet sum its outgoing spectra. Write the nonincreasing
sequence as a positive sum of boxes that equal one up to lag k.
Let qₙ = 2n+1 and extend wₘ = 1/|2m+1| to integer m. The row ratio
for a box is bounded by

    Σₘ₌ₙ₋ₖ…ₙ₊ₖ wₘ − min(qₙ,qₖ)/qₙ.

At n ≤ k the subtraction is one and the window at zero contains the
qₖ largest weights. At n > k replace the endpoint n+k by zero. The
gain 1−1/qₙ₊ₖ is at least 1−qₖ/qₙ and the new sum still cannot
exceed the centered sum. Thus row zero suffices. Collect the two
weights at each positive lag. The transfer fraction is concave in
energy squared, giving the stated bound by its tangent at the mean.
Finite blocks only omit positive entries. Take the supremum over
finite-support trials.

The [integer implementation](../wvdm_sc/weak.py) rounds each term up
to a multiple of 10⁻¹⁵, uses JV15's lower rational π, and adds the
upper tail 2λX²/(3m²) by integration. Compare m = 8192 and 32768.
The reported upper exclusion in K per THz is scaled by ordinary
frequency, with exact SI h and kB. It does not assume a frequency.

| System | λ | Excluded K per THz and above | Necessary rms energy for old positive reference |
| --- | ---: | ---: | ---: |
| Cu | 0.14 | 0.015826 | no positive target |
| Au | 0.21 | 0.171053 | no positive target |
| FeSe | 0.17 | 0.055814 | >629.82 meV at 8.5 K |
| YBa₂Cu₃O₇ | 0.246 | 0.342925 | >1121.57 meV at 93 K |

Only total calculated λ from [Giri et al., Table 1](https://doi.org/10.1016/j.mtphys.2019.100175)
enters here for Cu and Au. A [separate calculation](NOBLE_CONTROLS.md) adds the Fig. 3 moments.
The last two rows assume their averaged coupling applies isotropically.
If all relevant energies lie inside the plotted ranges of
[FeSe Fig. 4](https://arxiv.org/pdf/0807.4312#page=3) (400 cm⁻¹)
and [YBCO Fig. 5](https://arxiv.org/pdf/0908.4212#page=4) (80 meV),
the respective isotropic exclusions are 0.67 K and 6.64 K and above.
An anisotropic explanation in this class would require a maximum row
coupling of at least 0.29990 and 0.75216 respectively. These are
necessary conditions. An average does not determine the largest row,
and a plot boundary cannot establish true spectral support. See also
the [explicit signed projection](YBCO_SPECTRUM.md).

## Reproduction

Run from an installed checkout. Only the final step opens the labels.

```sh
export OPENBLAS_NUM_THREADS=1
wvdm-sc loop-check > evaluation/frozen.json
wvdm-sc multiband > evaluation/multiband.json
python -m evaluation.compare_sheets > evaluation/sheet_comparison.csv
```
