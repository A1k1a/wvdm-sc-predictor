# Can symmetric oxygen motion bind two carriers?

A mirror-symmetric Cu–O–Cu environment can forbid the linear change in a
scalar hopping while allowing a quadratic change. The latter has a distinct
frequency and isotope dependence. A solvable local model also bounds the
energy it can gain. These are conventional quantum controls. No WvdM charge
solution, Fermi energy input or transition calibration enters.

## What two parent compounds tell us

[Wagner and Abbamonte, Eq. 7 and Tables I–II](https://arxiv.org/pdf/1402.4680v2)
report fixed-node diffusion Monte Carlo estimates for undoped antiferromagnets.
Use their zone-center oxygen buckling coordinate and tetragonal B1g label.
Write w for the phonon **energy**. Their dimensionless exchange matrix element
gives ⟨0|J(u)|2⟩ = 2wγ in their oscillator convention. The sign depends on
the state phase. We recomputed this quantity from rounded published numbers.

| Parent | J (meV) | w (meV) | γ | Exchange 0→2 (meV) | Two-phonon response at imaginary energy J / static |
|---|---:|---:|---:|---:|---:|
| La₂CuO₄ | 160 ± 13 | 32 ± 1 | −0.12 ± 0.01 | −7.68 | 13.8% |
| CaCuO₂ | 140 ± 20 | 13 ± 1 | −1.8 ± 0.1 | −46.8 | 3.33% |

The last column evaluates a single harmonic pole at a specified transfer,
using J as a reference scale. At zero transfer both ratios equal one. Varying
inputs over the quoted error endpoints gives 11.4–16.8% and 2.2–5.2%.
Correlations are unknown. These ranges are sensitivity checks. They describe
neither the full spin spectrum nor a percentage reduction in superconductivity.
Higher powers in J(u) can also excite other even levels. In CaCuO₂ the large
|γ| warns against perturbation theory, the source uses a quartic energy fit,
and PBE and PBE0 even give an unstable mode. Never take its absolute frequency
to manufacture a stable harmonic oscillator.

J varies with charge transfer, repulsion and orbital overlap. Its derivative
cannot uniquely determine the hopping derivative. A single normalized Γ
coordinate also moves every cell coherently. For N identical cells the local
displacement per quantum scales as N^(-1/2). Assigning the same oscillator
independently to each bond changes the Hamiltonian. We therefore leave material
pair transfer and Tc unavailable.

## Independent harmonic bond at zero temperature

Let B be the spin-summed Hermitian hopping operator of the
[previous control](PAIRING_CHANNELS.md). Take a real fixed orbital gauge,
potential Ku²/2 and hopping term −(t + gu + hu²/2)B. Here h is curvature.
If a symmetry reverses u and preserves B and the reference state, g vanishes.
A flat drawing alone cannot establish that symmetry. A bent environment can
allow g. Site-energy differences and interorbital vertices obey their own rules.

With effective mass M, w = ℏ√(K/M) and s = ⟨u²⟩ = w/(2K).
The first-order hopping shift is hs/2. Acting on the vacuum, u connects to
level one with amplitude √s and u²−s to level two with amplitude √2 s.
Their connected cross correlation vanishes by parity. In the convention where
the static induced Hamiltonian is −λ B², the second-order imaginary-energy
kernel is

$$
R(D,z)=D^2/(D^2+z^2),\qquad
\lambda(z)=\frac{g^2}{2K}R(w,z)
 +\frac{(hs/2)^2}{w}R(2w,z).
$$

Only for slow electronic transfers and controlled weak coupling can the
static coefficient enter the earlier instantaneous chain test. At fixed
force constants and vertices, the linear static term is mass independent.
The quadratic static term scales as M^(-1/2). An ideal oxygen-only mass change
16 → 18 reduces it by 5.72%. This prediction concerns a kernel coefficient.
A mixed mode needs recalculated eigenvectors. No isotope exponent for Tc follows.

## Exact ceiling on isolated dimer binding

For one spinful bond with fixed B eigenvalue b, completing the square gives

$$
F(b)=-tb+\frac{w}{2}(\sqrt{1-bh/K}-1)
       -\frac{b^2g^2}{2(K-bh)}.
$$

The empty oscillator energy is subtracted. Stability in every sector requires
K > 2|h|. At equality a sector loses confinement. The expansion through second
order agrees with the static kernel. The exact expression applies to commuting
bond sectors. Adjacent lattice bonds generally fail to commute.

Set g = 0. Compare two carriers on one dimer with one on each of two identical
disconnected dimers. For zero repulsion, E₁ = min F(±1) and E₂ = min F(±2)
because concavity excludes a lower b = 0 state. Positive on-site or neighbor
density repulsion can only raise E₂ and leaves E₁ unchanged. Choose σ = ±1
that minimizes F(2σ) before repulsion. Then E₁ ≤ F(σ), so with x = 2σh/K

$$
2E_1-E_2 \le 2F(\sigma)-F(2\sigma)
=\frac w2[2\sqrt{1-x/2}-\sqrt{1-x}-1]
<\frac{\sqrt2-1}{2}w.
$$

The bracket decreases up to x = 0 and increases thereafter on (−1,1).
The larger endpoint is approached at x → 1 with aligned hopping. Thus the
strict supremum is **0.207107 phonon energies**, even allowing arbitrary bare
hopping. Numerical oscillator diagonalization at two basis sizes checks F.
Enumeration checks both signs and the soft limit. Repulsion can make the signed
margin negative. Disconnected dimers have no inter-dimer transport. This bound
does not extend to a shared lattice, linear vertices, anharmonic stabilization
or extra interactions. The Γ energies above cannot supply a local dimer w.

## How to test the missing vertex

1. Start with La₂CuO₄ as a method check given the agreement on mode stability.
   Specify structure, tilt domain, magnetic cell and displacement eigenvector.
   Verify the actual symmetry. Keep the same spin order and orbital phases
   across displacements. Record site energies and charge transfer separately.
2. Feed total energies per cell and signed localized hoppings at −2δ, −δ, 0,
   δ, 2δ to `displacement_scan`. It reports residual force, K, g and h at
   both steps without imposing parity. Repeat with tighter basis, momentum
   mesh, orbital window and smaller steps. A force at the origin requires
   checking equilibrium. Keep clamped and relaxed curvatures separate.
3. For u in Å and atomic shifts eᵢu use M = Σ Mᵢ|eᵢ|² for the same cell.
   `bond_kernel` takes K in eV/Å², M in atomic mass units, g in eV/Å,
   h in eV/Å² and imaginary transfer in eV. Reject unstable sectors for
   the exact dimer. Resolve dispersive shared modes and screened repulsion
   before testing lattice binding or mobility.
4. A WvdM comparison needs an independently derived change in a vertex or
   propagator at matched geometry and charge. Even parity, a two-phonon pole
   and isotope response already occur in this control.

Reproduce the [archive](../data/bridge_response.json) and check the
[implementation](../wvdm_sc/bridge_response.py) from the repository root.

```sh
PYTHONPATH=. python scripts/check_bridge_response.py > data/bridge_response.json
python -m pytest -q tests/test_bridge_response.py
```

The [independent oxygen displacement calculation](LCO_BRIDGE.md) evaluates
the hopping derivative in embedded tetragonal La₂CuO₄ geometry.
