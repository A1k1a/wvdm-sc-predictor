# Conditional pairing scale

Run the default registry and a separate isotope and pressure example with

```sh
wvdm-sc pair-scale
wvdm-sc pair-scale --registry examples/hydride_phonons.json
```

Each `phonons` entry must supply a dimensionless electron–phonon coupling
and logarithmic phonon energy in meV from the same source and conditions.
Different records for one system stay separate. The default registry has
nine eligible systems. The table below shows the initial runs. For the larger frequency blocks needed by weak coupling, see [the matched comparison](LOOP_KERNEL.md). The example overlaps it at H3S, 200 GPa.

## Model and limits

EP01–03 use an isotropic single Einstein mode at the logarithmic energy.
This substitutes calculated interaction and energy scales for any fitted
global attraction and bandwidth. It changes the model. There is no
microscopic identification with the former coupling. Coulomb repulsion
is explicitly switched off in this control. No measured Tc enters.

Use [Kiessling, Altshuler and Yuzbashyan, Eq. 38](https://arxiv.org/pdf/2409.02121)
with x = 2π kB T / Ω, where Ω is the phonon energy. Define D(j) =
1/(1+j²x²). In the normalized positive-frequency basis the off-diagonal
matrix elements are [D(n−m)+D(n+m+1)]/√[(2n+1)(2m+1)].
Diagonal entries are [D(2n+1)−2Σ(j=1…n)D(j)]/(2n+1).
The sign change of the lowest quadratic coefficient occurs when the
largest eigenvalue times the coupling reaches one.

The solver doubles the initial upper x endpoint of one until bracketed,
then bisects 40 times at each of 32, 64 and 128 frequencies. A missing
bracket stays null. A small residual or last-step change only checks the
finite calculation. Neither bounds spectral errors nor proves a unique
bulk transition. At fixed coupling the scale is linear in Ω. No uncertainty
interval is available for the input couplings.

EP04 shifts the dimensionless coupling by ±α_EM at fixed energy as a
sensitivity test. No sign or normalization has been derived for a WvdM
vertex. The shifts are neither fitted corrections nor uncertainty bounds.

| Input | λ | Ω (meV) | Phonon only (K) | −α (K) | +α (K) |
|---|---:|---:|---:|---:|---:|
| CaC6 | 0.83 | 24.7 | 26.26 | 25.96 | 26.56 |
| H3S, 200 GPa | 1.84 | 92.86 | 214.46 | 213.81 | 215.10 |
| H3S, 250 GPa | 1.71 | 101.3 | 221.11 | 220.37 | 221.85 |
| D3S, 200 GPa | 1.87 | 73.3 | 171.36 | 170.86 | 171.86 |

Inputs come from [Calandra and Mauri](https://arxiv.org/abs/cond-mat/0506082)
and [Errea et al., Table I](https://arxiv.org/pdf/1502.02832).
The latter's full anharmonic calculation decreases from 194 to 190 K
as pressure increases. This simplified calculation increases. The spectral
approximation and omitted repulsion both matter to the comparison.
The difference cannot be attributed uniquely to either effect.

No mobile-pair, stiffness or WvdM response requirement is discharged by
this control. Structure-only batches cannot infer these inputs from a CIF.
The bulk material temperature stays null. The [YBCO spectrum](YBCO_SPECTRUM.md)
tests the frequency approximation independently. Its single-mode result still
moves by 0.034 K between 64 and 128 frequencies. Use the larger blocks for
comparisons. An independently screened Coulomb interaction remains missing.
