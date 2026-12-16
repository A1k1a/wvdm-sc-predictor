# Dynamic screening of a virtual charge transfer

This conventional control asks how quickly the electronic environment
can respond when one site momentarily carries two electrons. It uses
the [expanded Y/Ba cluster](YBCO_CAGE.md) at zero displacement. The
analysis retains the frequency dependence throughout the second-order
hopping calculation. It supplies no independent WvdM interaction.

## Keeping the target out of the polarization

YR01–04 repeat the YC05 zero-displacement reference with PySCF 2.15.1.
Keep the five active Cu orbitals and the 117 frozen doubly occupied
orbitals from YC02. In the overlap metric construct the remaining 197
orthogonal columns. Diagonalize the spin-averaged Fock matrix separately
in the frozen and empty blocks. Their minimum energy difference is
2.66124 eV. Only the 23,049 occupied-to-empty transitions per spin enter
the environment. Both members of each transition are orthogonal to
every active orbital. This excludes even mixed target-environment
transitions. The construction is more restrictive than the usual
[disentanglement approach to constrained RPA](https://arxiv.org/abs/0906.1344).

There is a cost to that separation. The discarded off-block Frobenius
norms are 3.09 eV for active–core, 7.46 eV for active–empty and
0.050 eV for core–empty. These are aggregate matrix norms. The
approximation of discarding hybridization is significant and lacks
an error bound. The largest changes relative to the archived restart
are 1.10 × 10⁻⁵ eV in the bare integrals and 1.90 × 10⁻⁶ eV in the
signed hoppings. The computation checks the magnetic branch, gradient,
orthogonality and all 25 active density pairs.

Let Δ be the positive diagonal matrix of environmental transition
energies. In the orthonormal density-fitting basis, b contains the
occupied-empty transition columns, L the active pair densities, and
B = 2b√Δ. With z the nonnegative imaginary-axis energy the projected
direct RPA matrix is

    A(z) = I + B(Δ²+z²I)⁻¹Bᵀ,         W(z) = LᵀA(z)⁻¹L.

The two spin blocks coincide. Each contributes 2Δ/(Δ²+z²) before the
sum. The calculation uses 3168 auxiliary functions in atomic units
and converts to eV. Write d = min Δ. Comparing every term and then
inverting positive matrices yields

    W(0) ≤ W(z) ≤ (1+z²/d²) W(0),       W(z) ↑ LᵀL.

These inequalities apply to quadratic forms. We check the matrix
differences including the bare limit. The smallest numerical margin
was −3.91 × 10⁻¹³ eV, consistent with floating-point roundoff in the
redundant pair basis. Relative solve residuals were below 10⁻¹⁵.

Define D = (Wᵢᵢᵢᵢ+Wⱼⱼⱼⱼ)/2 − Wᵢᵢⱼⱼ for each central bond.
The two direct integrals Kₑₓ = Wᵢⱼⱼᵢ are separate from this cost.

| z (eV) | Dₓ (eV) | Dᵧ (eV) | Kₑₓ,x (meV) | Kₑₓ,y (meV) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 16.66007 | 16.76044 | 1.71782 | 1.56147 |
| 0.03971 | 16.66009 | 16.76046 | 1.71782 | 1.56147 |
| 0.35916 | 16.66137 | 16.76190 | 1.71789 | 1.56156 |
| 2.66124 | 16.71761 | 16.82393 | 1.72089 | 1.56529 |
| 25.58683 | 18.26408 | 18.37990 | 1.81907 | 1.66290 |
| Bare | 25.52841 | 25.64524 | 2.26371 | 2.07731 |

The probes come from the earlier clamped oxygen energy, the current
mean hopping magnitude, the minimum environmental gap and the mean
bare charge cost. They are independent electronic probes. The first
does not establish a physical phonon. Screening changes little at
the hopping scale, but a virtual charge transfer samples much higher
energies too.

## Retaining the bath in second order

YR05 gives an exact finite-matrix identity. Use
ℓ = (Lᵢᵢ−Lⱼⱼ)/√2, p = Bᵀℓ, H = Δ² + BᵀB and D∞ = ℓᵀℓ. Multiplication
by A verifies the inverse formula

    D(z) = D∞ − pᵀ(H+z²I)⁻¹p = D∞ − Σ sₙ ωₙ²/(ωₙ²+z²).

The eigenvalues of H are ωₙ² ≥ d². In its eigenbasis sₙ = |pₙ|²/ωₙ²
is nonnegative and has units of energy. The static cost is
D₀ = D∞ − Σsₙ > 0.

YR06 and YR10–13 now make a separate physical approximation. Use two
equivalent sites with charge imbalance x = (n₁−n₂)/2, the corresponding
hopping magnitude |t| from the projected Fock matrix and just the
imbalance bath. With energy units for ω, take

    H₀ = D∞ x² + Σ [ωₙ aₙ†aₙ + x √(sₙωₙ)(aₙ+aₙ†)].

For a virtually doubly occupied site x = ±1, displacing the oscillators
lowers the energy to D₀. The squared overlaps with the undisplaced
vacuum are independent Poisson probabilities of mean sₙ/ωₙ. There
are two possible double occupancies, with squared hopping amplitude
2t² each. A triplet cannot hop into either one. Writing the inverse
excitation energy as a Laplace integral and summing the nonnegative
series gives the kinetic contribution at order t²

    J₂ = 4t² ∫₀^∞ exp[−D₀τ − Σ sₙ(1−exp(−ωₙτ))/ωₙ] dτ.

Here τ has units of inverse energy. See the related
[displaced-oscillator treatment of superexchange](https://arxiv.org/abs/cond-mat/9605164).
The modes in this calculation represent electronic screening. For
gapped fixed inputs the next hopping correction is of order t⁴.

The factor h(ω) = ∫₀^τ exp(−ωs) ds decreases with ω. Therefore
0 ≤ h(ωₙ) ≤ h(d) ≤ τ. The negative sign in the exponent makes
putting all the spectral weight at the minimum gap a **lower bound**.
YR10 supersedes the reversed intermediate inequality. A separate
single-mode Poisson sum checks both the value and ordering.

| Bond | Bare | Minimum-gap lower bound | Dynamic | Static upper bound |
| --- | ---: | ---: | ---: | ---: |
| x | 20.488 | 21.227 | 27.927 | 31.394 |
| y | 19.848 | 20.559 | 27.001 | 30.370 |

All entries are meV and refer to the same second-order term. The static
approximation overestimates that term. The table excludes direct
exchange, site imbalance, hopping changes and environmental self-energy.
It cannot be added to the previous active-space gap. The earlier gap
uses a different Hamiltonian with all bare integrals and inequivalent
sites. The screening calculation does not alter the input registry.

## Numerical checks and replay

YR11 applies d²H⁻¹ using the small positive matrix I+BΔ⁻²Bᵀ and
projects onto successive Krylov spaces starting with p for both axes.
Two orthogonalization passes precede each QR factorization. The
starting vectors lie in every subspace, so pᵀH⁻¹p is retained exactly
in exact arithmetic. Diagonalizing the projected inverse gives positive
modes. Compare the recovered D at all five energies to direct solves
and the integral at two quadrature tolerances, 10⁻⁹ and 10⁻¹², after
rescaling time by D₀.

| Dimension | Maximum sampled D error (eV) | J₂,x (meV) | J₂,y (meV) |
| ---: | ---: | ---: | ---: |
| 16 | 0.03789 | 28.0338 | 27.1002 |
| 32 | 0.000728 | 27.9555 | 27.0282 |
| 64 | 4.55 × 10⁻⁸ | 27.9302 | 27.0038 |
| 128 | <10⁻¹² | 27.9274 | 27.0013 |
| 256 | <10⁻¹² | 27.9272 | 27.0011 |

The change from 128 to 256 is below 0.00016 meV on each axis.
This is a convergence check, with no rigorous bound on omitted spectral
detail. The [archive](../data/two_electrons.json) stores the full
projected matrices and mode sequences. From the checkout run

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.check_two_electrons > replay.json
```

For a fresh calculation install PySCF 2.15.1 and allow several GB for
scratch files and memory. The archive used the saved cycle-49 checkpoint
from the earlier zero-displacement reference. Without a checkpoint the
driver reconstructs it before the same 24-vector restart. Expect some
dependence on the convergence path and numerical libraries.

```sh
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
python -m scripts.environment_scf run
python -m scripts.environment_rpa run
python -m scripts.environment_modes run
OPENBLAS_NUM_THREADS=1 python -m scripts.doped > run/doped.jsonl
python -m scripts.check_two_electrons run > regenerated.json
```
