# The four-oxygen curvature with eight quantum La neighbors

The [original Cu₅O₄ cluster](FOUR_OXYGEN.md) gave a negative curvature
when the four bridge oxygens moved alternately up and down. Promoting
the eight nearest La ions from point charges to quantum sites changes
the sign in the flat tetragonal La₂CuO₄ example. This identifies a large
boundary effect. It establishes stability along just one clamped direction
of this particular electronic branch.

## Matched calculation

LC01 takes the same Cu and O geometry, formal charges and two outer
shells as FC01. The eight La at (±a/2, ±a/2, ±0.139c) move from the
embedding into the quantum region. The outer charge becomes −26 and
the quantum charge +26. The combined system stays neutral. Other nuclei
and external charges remain fixed. With the 46-electron def2 effective
core potential on each La, 121 spin-up and 118 spin-down electrons
remain explicit. The ionic guess uses eight closed-shell La³⁺ densities
from isolated restricted Hartree–Fock calculations initialized with the
one-electron Hamiltonian. The central Cu spin is opposite to the others.

PySCF 2.15.1 uses unrestricted Hartree–Fock, def2-SVP on Cu and O, and
**only the s and p shells of def2-SVP on La**. This computational choice
omits La d and f polarization. The def2-universal-jkfit auxiliary basis,
initial eight EDIIS steps, CDIIS limit of 100, 10⁻¹⁰ hartree energy
setting, orbital phase convention and signed displacement match the
[earlier protocol](FOUR_OXYGEN.md#signed-displacements-and-force-checks).
The calculation has 331 basis functions and 1066 external point charges.
It uses no measured phonon, transition label or adjusted spring.

The mode vector e = (1,−1,1,−1)/2 has unit norm. Each oxygen moves
half the magnitude of u. For h = 0.04 Å calculate E(−h), E(0) and E(h)
independently. For h = 0.08 Å calculate E(h) independently and use the
mirror identity explicitly. No negative large-step sample is recorded.
Use differences only within the same quantum region.

    K(h) = [E(h)−2E(0)+E(−h)]/h²,
    Kmirror(h) = 2[E(h)−E(0)]/h²,
    w = ℏ√(K/M)  for K > 0.

M is the oxygen-16 mass approximation. The last expression describes
the normalized coordinate with every other ion fixed. The centered
second derivatives have second-order step error on a smooth branch.
Numerical energy and orbital errors are amplified by the inverse squared
step. An unresolved magnetic branch or inequivalent mirror branch would
invalidate the comparison.

## Results

| Quantum region | Step (Å) | K (eV/Å²) | Local w (meV) | Uniform hopping curvature H (eV/Å²) |
|---|---:|---:|---:|---:|
| Cu₅O₄ | 0.04 | −9.134 | unavailable | — |
| Cu₅O₄ | 0.08 | −9.121 | unavailable | — |
| Cu₅O₄La₈ (signed) | 0.04 | +6.419 | 40.96 | -1.162 |
| Cu₅O₄La₈ (mirror) | 0.08 | +6.426 | 40.98 | -1.159 |

The two K values differ by about 0.007 eV/Å². This step comparison
does not bound the error of the quantum region or basis. Across the four
electronic calculations the final orbital gradient norm is below
2.4 × 10⁻⁶ hartree and ⟨S²⟩ is about 4.756 in units of ℏ².

At 0.04 Å the force residual is −4.21 × 10⁻⁸ eV/Å. The four individual
hopping slopes have a common numerical residual of approximately
1.21 × 10⁻⁵ eV/Å. Their alternating projection is about −3.1 × 10⁻¹³
eV/Å. The archive preserves the residuals. The mirror maps every signed
displacement to its negative, and every anchored x²−y² orbital is even
under that mirror. Thus tᵢ(u) = tᵢ(−u) on a symmetry-preserving branch,
and tᵢ′(0) = 0 (LC02). We use the symmetry result for the linear vertex.
The separate spin determinants break spin symmetry, and stationarity
does not demonstrate a global minimum.

For comparison the periodic antiferromagnetic zone-center calculation
of [Wagner and Abbamonte, Table I](https://arxiv.org/pdf/1402.4680#page=4)
reports 32 ± 1 meV. A local displacement and an extended zone-center
eigenvector are different coordinates. The difference cannot be treated
as a prediction error. The larger quantum region changes electrostatics,
exchange, polarization and the orbital space together. This does not
isolate which change accounts for the sign reversal. The La basis,
quantum boundary, lattice relaxation and electronic correlation still
require convergence checks. No change to the YBCO curvature follows.

## The remaining even vertex

Under a quarter turn the mode changes sign and the bridge axes exchange.
The Cu anchors change sign together, preserving their hopping convention.
Combining this with the mirror identity makes all four tᵢ″ equal in the
ideal tetragonal geometry. Define H = Σᵢ tᵢ″/2 and Dₛ = Σᵢ Bᵢ/2. The
second-order term is −H u² Dₛ/2. Its weights have the same sign.
The one-electron hop exchanges the center and the uniform neighbor
combination. It annihilates the alternating neighbor orbital, so the
connected two-hop term on a center and that neighbor orbital vanishes
in this local projection (LC05–07).

For a separate scale diagnostic, hold the eigenvalue b of Dₛ fixed.
The single-electron eigenvalues are 0 and ±1. Two carriers permit
b = 0, ±1, ±2. All oscillator sectors are stable if K > 2|H|. For that
case take the even part of the zero-point energy shift and divide by
−b² for each nonzero magnitude. With x = bH/K this yields

    L_b = w [2 − √(1−x) − √(1+x)] / (4b²)
        = w (H/K)² / [2(1+√(1−x²))(2+√(1−x)+√(1+x))].

The second form avoids cancellation. The leading term w(H/K)²/16
agrees with the [two-phonon expansion](BRIDGE_RESPONSE.md).
At h = 0.04 Å the leading coefficient is about 0.084 meV and the
two frozen-sector checks give about 0.085 and 0.088 meV. This diagnostic
omits noncommuting electronic motion. The calculated curvature already
contains electronic relaxation. Reusing it as a bare spring in a second
electronic calculation risks double counting. The material coupling,
bulk phonon and transition fields remain null.

## Reproduction

From the checkout, replay the [archive](../data/slow_pair.json) with

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.check_slow_pair > slow.json
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_lanthanum_cage.py
```

To recompute the electronic points install PySCF 2.15.1 with h5py, use
a new output folder, and allow space for temporary density-fitting files.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir la-scan
for u in -0.04 0 0.04 0.08
do
    python -m scripts.lanthanum_cage "$u" "la-scan/sp_${u}.json" > "la-scan/sp_${u}.log" 2>&1 || exit 1
done
python -m scripts.check_slow_pair la-scan > recalculated.json
```
