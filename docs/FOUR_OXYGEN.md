# Four moving oxygens, field gradients and local electronic screening

**The hopping changes have the required opposite signs in the buckled
YBa₂Cu₃O₇ example.** The flat La₂CuO₄ reference cancels the linear term.
The clamped curvatures in these small point-charge embeddings fail the
stability check. No actual phonon energy, coupling Λ or material transition
is assigned to either cluster.

The [expanded La boundary](LANTHANUM_CAGE.md) changes the local
curvature sign in LCO. The [layer calculation](CORE_SHEET.md) includes
off-center electric dipoles. The [slow phonon calculation](SLOW_PAIR.md)
tests the compatibility of the trial displacement with these scans.

A separate [finite-frequency calculation](FINITE_PAIR.md) shows that the
instantaneous d-wave result also depends on retaining virtual double
occupation. This page tests what physical inputs the clusters can supply.
All calculations are conditional. They use no transition labels, fitted
couplings, supplied Fermi energy or adjustable screening factor.

## Signed displacements and force checks

FC01–05 take one Cu at the origin and neighbors along +x,+y,−x,−y.
The four bridging oxygens move vertically by u times
e = (1,−1,1,−1)/2 in this order. Its squared norm is one. Thus a
coordinate step of 0.04 Å moves each ion by 0.02 Å. No other site moves.
The sign of u and all orbital signs are fixed before comparing points.

| Geometry | a (Å) | b (Å) | Bridge height (Å) | Structure source |
|---|---:|---:|---:|---|
| La₂CuO₄ | 3.82 | 3.82 | 0 | [Tetragonal calculation, Table 1](https://arxiv.org/abs/2010.10553) |
| YBa₂Cu₃O₇ | 3.82 | 3.89 | 0.26864 | [Repository example cell](../examples/cifs/03_YBa2Cu3O7_bilayer_cuprate.cif) |

The YBCO cell is illustrative. Neither oxygen disorder nor a relaxed
structure is supplied. The LCO reference omits octahedral tilts.
The quantum region is Cu₅O₄ with net charge +2 and 175 electrons.
The embedding sums neutral units with formal Cu²⁺, O²⁻ and La³⁺ in
LCO. For YBCO it uses Y³⁺, Ba²⁺, planar Cu²⁺, chain Cu³⁺ and O²⁻.
This is one charge partition for the electrostatic test. It does not
establish ionic valences or the electronic distribution in a metal.
A shared boundary site contributes equal fractions to its adjacent cells.
An LCO shell index counts half-c layers with symmetric sharing of offset
layers. YBCO uses full cells along c. The nine quantum sites are removed
from the embedding, leaving external charge −2. The two geometries have
different boundary environments.

[PySCF unrestricted Hartree–Fock](https://pyscf.org/user/scf.html) uses
[fixed external charges](https://pyscf.org/user/qmmm.html), all-electron
def2-SVP and def2-universal-jkfit density fitting. The oxygen basis
check replaces only the O orbitals with def2-TZVP. The initial Cu holes
place the center antiparallel to the four neighbors, with 89 alpha and
86 beta electrons. The state breaks spin symmetry. The density begins
from isolated ion blocks. Eight EDIIS iterations at most precede CDIIS
with a 100-cycle limit. The energy convergence setting is 10⁻¹⁰ hartree.
The archive preserves the final orbital gradient, spin diagnostics and
energies. The standard scans give ⟨S²⟩ from 4.756 to 4.758 in units of ℏ².
This is a broken-symmetry solution with spin contamination.
SCF stationarity alone cannot establish the electronic ground state.

Let S be AO overlap and P the alpha-minus-beta density. In the symmetric
orthogonal basis form the spectral projector Π of S^(1/2) P S^(1/2)
using its largest four eigenvalues and smallest one. Let A select the
first 3d x²−y² function on each Cu in that basis. Define

    W = Π A (Aᵀ Π A)^(−1/2),       C = S^(−1/2) W,
    tᵢ = −[Cᵀ (Fα+Fβ) C / 2]₀ᵢ.

W has orthonormal columns and positive overlap with the ordered anchors.
This fixes signs and is invariant under rotations inside the selected
subspace. Orbitals follow the density at each displacement. The code checks
spin separation, positive anchor overlap and the local spin branch. It
retains the full five-by-five hopping convention. NU01–02 give centered
first and second differences, each with second-order step error on a
smooth branch. The force is −E′ and K = E″. The calculation uses
signed differences of total energies within the same scan.

### Results

LCO denotes La₂CuO₄ and YBCO denotes YBa₂Cu₃O₇.
The first two hopping columns are derivatives with respect to the same
collective coordinate u. The alternating component is g = Σ eᵢ tᵢ′.
The uniform component in the archive is the remaining projection on
(1,1,1,1)/2 for **this same displacement**.

| System | Shells | O basis | Step (Å) | t′₊ₓ (eV/Å) | t′₊ᵧ (eV/Å) | g (eV/Å) | Force (eV/Å) | K (eV/Å²) |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| LCO | 2 | SVP | 0.04 | +6.3e-13 | +7.2e-13 | +2.5e-13 | -1.2e-09 | -9.134 |
| LCO | 2 | SVP | 0.08 | -4.78e-6 | -4.78e-6 | -2.0e-14 | -8.0e-09 | -9.121 |
| LCO | 3 | SVP | 0.04 | -1.7e-12 | -2.3e-12 | +1.2e-12 | +7.4e-09 | -9.088 |
| LCO | 2 | TZVP | 0.04 | -3.5e-12 | -1.3e-12 | +1.6e-12 | +1.4e-08 | -11.002 |
| YBCO | 2 | SVP | 0.04 | -0.23976 | +0.20674 | -0.44650 | -0.32457 | -4.744 |
| YBCO | 2 | SVP | 0.08 | -0.23908 | +0.20609 | -0.44516 | -0.32457 | -4.735 |
| YBCO | 3 | SVP | 0.04 | -0.24036 | +0.20686 | -0.44722 | -0.33673 | -4.786 |
| YBCO | 2 | TZVP | 0.04 | -0.22524 | +0.19430 | -0.41954 | -0.41922 | -6.619 |

The last digits show numerical variation. Under the standard energy stop
the 0.08 Å LCO scan has a common residual of −4.78 × 10⁻⁶ eV/Å on each
bond. It cancels from the alternating projection to the displayed precision.
For FC26 we therefore repeat the full signed triplet for this case and
the baseline YBCO case. The additional CDIIS stage uses one common
normalization for all commutator residuals as in the
[single-bridge study](LCO_BRIDGE.md). We stop when the occupied–virtual
orbital gradient norm is below 10⁻¹⁰ hartree. The table below retains
the same def2-SVP basis and two outer shells.

| System | Step (Å) | t′₊ₓ (eV/Å) | t′₊ᵧ (eV/Å) | g (eV/Å) | Force (eV/Å) | K (eV/Å²) |
|---|---:|---:|---:|---:|---:|---:|
| LCO | 0.08 | -1.42e-09 | -1.42e-09 | +2.18e-13 | +8.04e-09 | -9.12113 |
| YBCO | 0.04 | -0.239810 | +0.206672 | -0.446483 | -0.324569 | -4.74364 |

Refinement reduces the LCO per-bond residual to 1.42 × 10⁻⁹ eV/Å.
The YBCO alternating component changes by about 2.15 × 10⁻⁵ eV/Å.
The curvature stays negative in both cases. The YBCO sign pattern
persists when changing the step, outer shells and oxygen basis. A mirror taking z to −z in the ideal flat reference
preserves the scalar hopping and reverses u. The corresponding linear
derivative vanishes. The buckled geometry allows it. A nonzero reference
force also means that the YBCO example is away from a stationary geometry.
The separate [single-bridge calculation](LCO_BRIDGE.md) changed the
curvature sign by including nearby La ions quantum mechanically. This
is a reason to check the quantum boundary before interpreting any
instability in the present cluster. Taking an absolute curvature would
create an unsupported stable mode.

## Can any positive spring reconcile the two scales?

There is a useful consistency test that does not replace a negative
curvature. Imagine an independent stable harmonic coordinate of pure
[¹⁶O mass](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=O)
M, retaining the example electronic derivative g. Use the mean of the four
absolute zero-displacement hoppings as an electronic scale t. For this
thought experiment alone keep the alternating component, and write w
for the hypothetical phonon energy. FC19 and FC22 give

    B = ℏ²g²/(2Mt³),
    Λ(z) = ℏ²g²/[2M(w²+z²)],
    Λ(t)/t ≤ B,           Λ(0)/t = B(t/w)².

If the [instantaneous square model](STAR_PAIR.md) were applicable at
zero neighbor repulsion, reaching its critical ratio r* ≈ 0.80844
would require w/t below √(B/r*). In the baseline YBCO example
t = 0.34513 eV, B ≈ 0.000634 and the required w/t is below 0.0280.
**Such an oscillator would be slow on the hopping scale.** The fast-mode
justification of the instantaneous model would then fail. Across step,
shell and basis checks the necessary upper limit lies between 0.0279
and 0.0296. This spread does not measure the error of the underlying
cluster approximation. Positive repulsion cannot relax the instantaneous
binding requirement.

This compares hypotheses with fixed electronic inputs. Changing the
environment to stabilize the mode could change both g and t. No claim
of absence of retarded binding follows. A single transfer at z = t
cannot replace an integral over frequencies. An orthorhombic lattice
also permits s and d mixing and shared oxygens across adjacent centers.

## Internal electric quadrupole

For the incremental external potential of the four point charges Q = −2e,
let H be its spatial Hessian at the center. Differentiating again in
the collective coordinate gives FC06, with Rᵢ the oxygen positions,
rᵢ their lengths, h the height and n the vertical unit vector,

    H′ = Q/(4πε₀) Σᵢ eᵢ [
           3(nRᵢᵀ + Rᵢnᵀ + hI)/rᵢ⁵ − 15 h RᵢRᵢᵀ/rᵢ⁷ ].

The electric field gradient has the opposite sign. Opposite neighbors
cancel the mixed components. The tensor is traceless at the empty
expansion point. For h = 0 it vanishes. With nonzero equal heights and
a = b, the alternating dipole drive cancels, but H′ₓₓ = −H′ᵧᵧ can survive.
The YBCO example gives operator norm 4.19 × 10³⁰ V/m³.

For an isolated rotationally invariant spin-half doublet, every
two-by-two operator is a scalar plus a Pauli vector. An irreducible
rank-two tensor has zero matrix elements within the doublet (FC07).
See [Berkeley Physics 221, notes 20, problem 2](https://bohr.physics.berkeley.edu/classes/221/notes/wigeck.pdf#page=20).
An induced quadrupole can still involve excited states. This argument
places no such restriction on crystal orbital quadrupoles.

For a separate one-charge control, assume a gap floor Δ = mₑc² and fourth
radial moment ⟨r⁴⟩ ≤ R⁴ with R set to the [matched radius](COLLECTIVE_PAIR.md).
That last assumption is additional. An energy-transport path cannot by
itself bound the charge distribution. Using X = −e xᵀ H′ x/2 as the sole
linear perturbation gives the static second-order reduction

    δK = 2 Σexc |⟨0|X|n⟩|²/(Eₙ−E₀) ≤ e² R⁴ ‖H′‖²/(2Δ).

The inequality uses completeness, the gap floor and the operator norm
(FC08). In the YBCO example this is at most 2.40 × 10⁻¹⁶ eV/Å².
This tests only the incremental quadrupole vertex under those assumptions.
It excludes neither low-energy modes nor large orbital responses of
extended states. No intrinsic WvdM quadrupole spectrum has been derived.

## Electronic screening at the same orbital centers

FC17–18 and FC25 independently compute the direct random phase approximation
on both central, zero-displacement clusters. Nuclei and embedding charges
are fixed. Use the same five localized orbitals C as for hopping. Let Bᴸ be
the three-center Coulomb integrals in an orthogonalized auxiliary metric.
Define dᴸₚ = ⟨Cₚ|Bᴸ|Cₚ⟩ and bᴸᵢₐσ = ⟨iσ|Bᴸ|aσ⟩ between occupied and empty
SCF orbitals of one spin with energy difference Δᵢₐσ > 0. In atomic units,

    v = dᵀd,
    A(z) = I + Σᵢₐσ [2Δᵢₐσ/(Δᵢₐσ²+z²)] bᵢₐσ bᵢₐσᵀ,
    W(z) = dᵀ A(z)⁻¹ d.

The two directions of each transition supply the factor two. Each spin
is included separately. Compare the [PySCF unrestricted implementation](https://pyscf.org/_modules/pyscf/gw/urpa.html).
The first calculation retains every transition. In a second calculation
multiply each summand by 1−pᵢσ pₐσ where pᵢσ is the total squared overlap
of orbital iσ with the five target orbitals. This adapts the weighting of
[Amadon et al., Eq. 6](https://arxiv.org/pdf/1403.5386#page=2) to the
finite cluster. It suppresses transitions within the target. It is a
projection approximation for entangled levels and can depend on the
chosen orbitals. Neither calculation includes dynamical polarization
of the environment.

| System | Interaction | Central U (eV) | V along x (eV) | V along y (eV) |
|---|---|---:|---:|---:|
| LCO | Bare | 28.5047 | 3.8752 | 3.8752 |
| LCO | Full static | 18.2393 | 4.0843 | 4.0843 |
| LCO | Weighted static | 18.2892 | 4.0813 | 4.0813 |
| YBCO | Bare | 28.4905 | 3.8700 | 3.7977 |
| YBCO | Full static | 18.1916 | 4.0801 | 4.0086 |
| YBCO | Weighted static | 18.2097 | 4.0779 | 4.0070 |

The matrix differences Wweighted−Wfull and v−Wweighted are positive
semidefinite because the polarizability weights decrease and inversion
reverses the order. This holds for quadratic forms. Individual off-diagonal
entries can increase under screening, as occurs for the nearest neighbors
here. The [archive](../data/four_oxygen.json) includes all five-by-five
matrices in eV, the auxiliary linear-solve residuals and a second imaginary
energy equal to the cluster hopping scale. The tests also check that both
matrix responses increase in this order at the higher imaginary energy.

The localized Cu orbitals, large unrestricted gaps, static point charges
and finite size limit transfer to a metal. Compare the LCO cluster with
the separate periodic one-band values U = 4.995 eV and V = 1.109 eV
in [Table VI of Hirayama et al.](https://arxiv.org/pdf/1708.07498#page=21).
The discrepancy matters. We retain both sets of inputs with separate
definitions. The cluster W matrices are excluded from the material
registry. They cannot provide a joint, double-counting-free crystal
phonon and electron model.

## Reproduction

Reanalyze the 22 standard and six refined samples with the regular package environment.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.check_four_oxygen > four-oxygen.json
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_finite_pair.py
```

Recomputing the electronic structure requires PySCF 2.15.1 and h5py.
Run from the checkout with a new output directory. Each displacement
starts from its own ionic guess. The command saves a separate JSON file
and log per calculation and runs serially.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m scripts.check_four_oxygen \
  --compute /path/to/new-folder > recalculated.json
```

The [driver](../scripts/cage_scf.py), [response calculation](../scripts/cage_screening.py)
and [analysis](../scripts/check_four_oxygen.py) include no target temperatures.
Check branch continuity and spin weights after changing numerical libraries.
The next physical input needed is a stable relaxed periodic or sufficiently
embedded force matrix with signed hopping changes and screening in the
same electronic space. Shared oxygen normal coordinates must be counted once.
