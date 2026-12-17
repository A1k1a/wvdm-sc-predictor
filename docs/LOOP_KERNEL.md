# Does a rest-frequency internal mode change phonon pairing?

This comparison retains the original input subset. The newer [gas controls](DENSITY_CONTROL.md) include separate bismuthate calculations.

**The two calculations agree to 0.01 K on all nine eligible systems.**
Twelve systems lack matched phonon inputs. The comparison supplies no
independent bulk transition, negative-control accuracy or discovery ranking.

## Matched experiment

Start from the [EP01–03 phonon calculation](PAIR_SCALE.md). Both arms use
the same dimensionless coupling, single energy E, temperature grid in
frequency space, zero Coulomb term and diagonal mass subtraction.
The candidate uses the hypothetical [loop frequency](PAIRING_CHANNELS.md)
Ω₀ = mₑc²/ℏ. The measured electron mass is an input. No coupling is adjusted
to a transition label.

WP01 assumes a linear internal coordinate after removing translation,
q″ + Ω₀²q = Ω₀²f. Inserting a harmonic drive and continuing to imaginary
frequency gives F(iν) = 1/(1 + ν²/Ω₀²). WP02 assigns this factor to **each**
of the two electron–phonon vertices. At transfer index j and
x = 2πkBT/E, replace D(j) = 1/(1 + j²x²) everywhere in EP02 by

    D_loop(j) = D(j) / [1 + (jx E / (mₑc²))²]².

Static coupling is unchanged by construction. The transfer function and its
unit static normalization are hypotheses. The original electron model does
not specify this vertex. We have neither a microscopic matching calculation
nor a proof of a positive spectral representation. There is no added
attraction or fitted electromagnetic scale. This experiment probes only
the frequency dependence of a preexisting ordinary phonon interaction.

WP03 applies the real symmetric matrix without storing it. Reflect the
weighted vector around index −1/2, embed the even convolution in length
4N, multiply Fourier coefficients and remove the diagonal self term.
Negative indices generate D(n+m+1). Tests compare against dense matrices
including a synthetic case where the internal energy equals the phonon
energy. The largest algebraic eigenvalue uses a fixed all-ones start and
Lanczos tolerance 1e−13. The root search uses 48 bisections and blocks
of 128, 512, 2048 and 8192 positive frequencies. Keep missing brackets null.
FeSe has no bracket at 128. Its last two temperatures differ by about
0.000005 K. The truncation change is a diagnostic, not an error bar.

## Why the difference is small

WP06 gives a finite-matrix check independent of solver rounding. With
r = E/(mₑc²) and y = jx, use 1 − (1+z)⁻² ≤ 2z for z ≥ 0.
Then 0 ≤ D − D_loop ≤ 2r². In absolute value the two nonlocal terms of
the matrix difference are bounded entrywise by 4r² wₙ wₘ, with
wₙ = 1/√(2n+1). The diagonal subtraction changes by at most
4nr²/(2n+1). Cauchy–Schwarz and the extremal Rayleigh quotient give

    |Δ largest eigenvalue of λH| ≤ λ r² (4 Σ wₙ² + 2).

The bound is below 1.8 × 10⁻¹² across these finite blocks at any temperature.
It bounds a dimensionless eigenvalue change. It gives no direct bound in
kelvin or for an infinite block. The computed temperature shifts are below
10⁻⁹ K. Interpreting their signs or ranking the two models at that precision
would be unjustified.

## Input checks

The [registry](../data/independent_inputs.json) records units and source
conditions. WP04 converts inverse centimetres with hc and kelvin with kB.
CaC6 and H3S retain the [previous inputs](PAIR_SCALE.md). The additions use

- [CsV3Sb5, Table S4](https://pure.mpg.de/rest/items/item_3652118_3/component/file_3666529/content), reconstructed π-TrH at 0 K.
- [LaO0.5F0.5BiS2, Fig. 3](https://arxiv.org/pdf/1210.1743), a method-sensitive spectrum. [Subsequent work](https://arxiv.org/pdf/1701.02909) found smaller coupling.
- [FeSe, p. 2](https://arxiv.org/pdf/0807.4312), bulk linear response.
- [MgB2, p. 3](https://arxiv.org/pdf/cond-mat/0102499), total coupling. The isotropic projection discards multiband information.
- [LaH10, Table 1](https://arxiv.org/pdf/1810.01113), cubic structure at 170 GPa.
- [Nb3Sn, supplementary section 7.6](https://journals.aps.org/prxenergy/supplemental/10.1103/sb28-fjc9/SI2_21082025033827.pdf), cubic A15 structure.
- [YBa₂Cu₃O₇, Table I and Fig. 5](https://arxiv.org/pdf/0908.4212#page=4), LDA s projection. The [spectrum check](YBCO_SPECTRUM.md) derives its logarithmic moment and treats d separately.

Only the two La3Ni2O7 systems remain reference-only. The
[29.5 GPa I4/mmm result](https://www.nature.com/articles/s41535-024-00689-5)
gives 0.14 and 37.53 meV. It cannot stand in for ambient or 15 GPa.
[A separate study, pp. 6–7 and Fig. 3](https://arxiv.org/pdf/2503.07929v1#page=7)
finds stable Amam phonons at zero pressure and imaginary modes in Amam
at 15 GPa. Its plotted coupling is for Fmmm at 29.5 GPa. Neither meets
the required combination of phase and pressure. Cu and Au now have total coupling alone. Eight systems have
no registered inputs. Missing coverage describes this dataset alone.

## Reproduce and score

From the checkout with the current package installed run

```sh
OPENBLAS_NUM_THREADS=1 wvdm-sc loop-check > frozen.json
python scripts/score_loop.py frozen.json > comparison.csv
```

The solver only reads the label-free registry. Scoring joins the frozen
rows by exact identifier to [historical labels](../evaluation/labels.csv)
from [the old 21-row table](https://github.com/A1k1a/wvdm-sc-predictor/blob/e33dd8a/data/kernel_comparison.json).
These previously seen labels have not been independently revalidated for
sample or pressure equivalence. Results are descriptive, with no blind split.

The [paired table](../evaluation/comparison.csv) and [raw blocks](../evaluation/frozen.json)
give a WP05 mean absolute discrepancy of 21.64 K for both arms on nine
positive cases. The [previous eight](https://github.com/A1k1a/wvdm-sc-predictor/blob/3ca27d1/evaluation/comparison.csv)
retain their 12.91 K discrepancy. Adding YBCO at 1.56 K against its
historical 93 K accounts for the increase. All six historical zero controls are uncovered. Empty cells
are unavailable. No full-set score is reported. In particular, neither
arm establishes binding, transport or thermodynamic stiffness. A useful
next test would require an independent low-energy vertex or a different
pairing channel with matched screened repulsion.

**Pressure correction.** The historical H₃S row pairs 203 K, associated
with [155 GPa](https://www.nature.com/articles/nature17175), with 200 GPa
inputs. Keep the old discrepancy for traceability only. The new
[screened comparison](MULTIBAND.md) separates these conditions.
