# Conditional pairing with a static screened Coulomb matrix

The solver now uses a finite electronic density of states and an independent
matrix W(ξ,ξ′) in the linearized gap equation. The calculation includes
retardation through the signed frequency and energy dependence of the gap.
No fitted μ*, electronic energy scale or empirical cutoff enters the model.

## What changed

The following temperatures are approximate linear instability scales in K.
The last two columns use identical electronic inputs. Residual differences
between frequency and energy grids matter more than the bisection width.

| Input combination | Without W | With W | With W and WP01 |
| --- | ---: | ---: | ---: |
| Nb, IsoME column 15 with its companion DOS and W | 17.3 | 8.4 | 8.4 |
| Nb, JARVIS 934 spectrum with IsoME DOS and W | 18.5 | 7.5 | 7.5 |
| Al, JARVIS 816 spectrum with Mantel DOS and W | 6.6 | 1.0 | 1.0 |

The independent screening correction is large. No additional benefit of
the hypothetical [internal vertex](LOOP_KERNEL.md) is resolved at 0.01 K.
The [experimental comparison](https://arxiv.org/pdf/2205.00060#page=8)
quotes 9.3 K for Nb and 1.2 K for Al. Neither label enters the solver.
Only the first row uses electronic and phonon files from a common upstream
example. The other rows test transfer between sources, with no claim
of identical cells, broadening or electron structure. They are not blind
predictions. No calculation here supplies a WvdM-specific material Tc.

The two matrices give dimensionless N(0)W(0,0) of 0.3856 and 0.2569
for Nb and Al. These use the per-spin DOS and linear interpolation.
The independent [IsoME paper, Table II of the supplement](https://arxiv.org/pdf/2503.03559#page=15)
quotes static values of 0.38 and 0.26. We use neither its approximate
bandwidths nor its pseudopotentials. The projected
[static-window test](STATIC_WINDOW.md) gives a different constraint
under a flat Fermi-surface projection, including multiband patches.

## Input controls and uncertainties

- [IsoME Nb example](https://github.com/cheil/IsoME.jl/tree/2327b5c67d80fe0686fa7ec33ce8b7aefcec9689/test/Nb).
  JW01 and JW06 subtract each header's Fermi reference (17.850 eV in
  the total DOS and 17.862867078 eV in W). Divide the total DOS by two,
  as in the [upstream reader](https://github.com/cheil/IsoME.jl/blob/2327b5c67d80fe0686fa7ec33ce8b7aefcec9689/src/ReadIn.jl).
  Intersect the energy domains, giving −30 to +30 eV. The spectral axis
  in THz is ordinary frequency, so the energy is h times frequency.
  The supplied example selects column 15 counting only spectral columns.
  The broadened origin is nonzero, so a continuous extrapolation to zero
  would give a divergent coupling. Integrate the positive nodes only,
  with trapezoidal endpoint weights. An alternative gives the endpoints
  full spacing. The missing low-energy interval has unknown physical error.
- [Mantel Al tutorial](https://github.com/Kieran-Bozier/mantel/tree/928e08eef88b74dad757a45177b00b23495efdaa/examples/Tutorial02_Al).
  Both axes are relative to zero, the DOS is per spin, the domain is
  −15 to +15 eV and the electronic broadening is 0.8 eV. This is a
  tutorial calculation with limited convergence. The separate Nb tutorial
  explicitly tests a very small executable run and is excluded.
- [JARVIS grids](BROAD_SCAN.md) retain their original normalization,
  sample IDs and input checks. No label, fitted screening or measured
  superconducting observable is used in selecting the independent files.

[The breadth run](../evaluation/screened_breadth.json) covers all 20 Nb
columns at 128 active frequencies. They span about 8.45 to 16.78 K.
This dependence on the source broadening dominates the numerical root
width. No column is selected for agreement with experiment. The check
also changes tail integration and normal iteration tolerance. W is
symmetrized by averaging its transpose. The maximum source asymmetry
is about 108 meV for Nb and below 0.001 meV for Al. The
[refinement record](../evaluation/screened_refinement.json) separately
mirrors each triangle. Varying the active order from 128 to 2,048 at two
electronic subdivisions moves Al from 1.25 to about 1.01 K and Nb from
8.46 to about 8.45 K with the IsoME spectrum. The separate energy-grid
test uses two, four and eight subdivisions, with a joint check at 1,024
frequencies and eight subdivisions. A bracket is conditional on a chosen
discretization and does not bound source uncertainty.

## Equations and independent checks

JW02 uses a linearized isotropic specialization of
[IsoME equations 13a, 13c and 13d](https://arxiv.org/pdf/2503.03559#page=8).
We hold the chemical potential fixed and omit the band shift χ.
Magnetic fluctuations, dynamical screening, angular resolution and
the number equation are absent. The source calculations are ordinary
electronic structure inputs. Neither W nor the phonon spectrum has
been deduced from a WvdM solution.

Let t = kBT, ωₙ = πt(2n+1). Energies are in meV. Let Dⱼ be the
[positive transfer](BROAD_SCAN.md#mathematical-checks) with or without
the common filter, D±ₙₘ = D|n−m| ± Dₙ₊ₘ₊₁. Use cell centers for
DOS Nᵢ and linear hat weights L on the interaction axis, W = L W₀ Lᵀ.
On each cell integrate the Lorentzian exactly with an arctangent
difference. Positive frequencies then obey

    Gᵢₙ = 2t Nᵢ ∫cell i dξ / (Aₙ² + ξ²)
    Aₙ = ωₙ + Σₘ D⁻ₙₘ Aₘ (Σᵢ Gᵢₘ) / (2 N(0))
    Pₙₘ = D⁺ₙₘ / (2 N(0))
    Φᵢₙ = Σₖₘ (Pₙₘ − Wᵢₖ) Gₖₘ Φₖₘ.

The factor of two in G counts both frequency signs for static W.
For n ≥ M use Aₙ = ωₙ and zero phonon rows and columns. Keep the
static interaction at all frequencies. JW04 sums its high-frequency
tail pointwise using the digamma series,

    Σₙ≥M 2t/(ωₙ²+ξ²) = Im ψ(M+1/2+iξ/(2πt)) / (πξ).

At zero the value is ψ′(M+1/2)/(2π²t). Integrate this smooth tail
over each cell with Simpson weights and check the midpoint variant.
The approximation A = ω in the tail and the truncation of P both
require convergence tests. The normal fixed point starts at ω.
A failed convergence or positivity test stops the calculation.

JW03 gives an exact reduction for these discrete inputs. After weighting
by √G the full stability matrix is I + Z W₀ Zᵀ − X P Xᵀ, where
Zᵢₙ,ₐ = √Gᵢₙ Lᵢₐ and Xᵢₙ,ₘ = √Gᵢₙ δₙₘ on the active columns.
Compute S = Zᵀ Z from the integrated static weights including the tail,
Y = Zᵀ X and gₙ = Σᵢ Gᵢₙ. With S = CCᵀ, check positive definiteness
of I + Cᵀ W₀ C. Direct multiplication verifies

    B = W₀ − W₀ C (I + Cᵀ W₀ C)⁻¹ Cᵀ W₀
    U = Xᵀ (I + Z W₀ Zᵀ)⁻¹ X = diag(g) − Yᵀ B Y.

The inverse exists under the positivity check. Factoring U = RRᵀ
and interchanging the nonzero factors in the eigenproblem reduces
the onset condition to the largest eigenvalue of Rᵀ P R reaching
one. This avoids a dense matrix on all pairs of electronic energies
and Matsubara frequencies. The [tests](../tests/test_screened.py)
compare the full Hessian and its reduced form on both sides of a
synthetic crossing. JW05 and JW07 require two freshly computed
bracket signs even when reusing a numerical starting estimate.
A sign change does not establish uniqueness or phase coherence.

## Reproduction

Use the [pinned bulk archive](BROAD_SCAN.md#reproduce-the-scan) and
the following public files. The adapter verifies SHA-256 before parsing.

```sh
mkdir -p /tmp/screened
nb=https://raw.githubusercontent.com/cheil/IsoME.jl/2327b5c67d80fe0686fa7ec33ce8b7aefcec9689/test/Nb
al=https://raw.githubusercontent.com/Kieran-Bozier/mantel/928e08eef88b74dad757a45177b00b23495efdaa/examples/Tutorial02_Al/reference
for file in Nb.a2f Nb.dos Weep.dat; do curl -fL "$nb/$file" -o "/tmp/screened/$file"; done
for file in dos.dat W_ee.dat; do curl -fL "$al/$file" -o "/tmp/screened/02_Al-$file"; done
export OPENBLAS_NUM_THREADS=1
wvdm-sc screened-onset /tmp/screened --bulk /tmp/3d.zip --modes 128 --breadth > /tmp/breadth.json
python -m scripts.refine_screened /tmp/screened /tmp/3d.zip > /tmp/refined.json
```
