# YBCO oxygen motion, exchange and five active copper orbitals

The sign of a local oxygen curvature changes when the four closest Y
and four closest Ba ions are treated quantum mechanically. A substantial
force remains. The new calculation also resolves a positive
singlet–triplet splitting on each restricted bond and opposite signs
for its two axial derivatives. All of these estimates use conventional
orbital physics. See the [exchange analysis](EXCHANGE.md) for what
can be inferred from the WvdM premise alone.

## Which calculations are matched?

YC01 starts from the same [example coordinates](../examples/cifs/03_YBa2Cu3O7_bilayer_cuprate.cif),
Cu₅O₄ core and two embedding shells as [FC01–04](FOUR_OXYGEN.md).
The eight sites at (±a/2, ±b/2, (z−0.355)c) move from the classical
embedding to the quantum region. Y³⁺ has z = 0.500 and Ba²⁺ has
z = 0.184. The quantum charge is +22 and the remaining 1953 external
charges sum to −22. Use all-electron def2-SVP on Cu and O, def2
effective core potentials removing 28 and 46 electrons on Y and Ba,
and just the s,p shells of def2-SVP on those eight sites. This leaves
319 functions, 121 up and 118 down electrons. Use def2-universal-jkfit
with 3168 auxiliary functions and PySCF 2.15.1. No empirical exchange,
dielectric constant, oxygen frequency or transition label is supplied.

The initial state combines the earlier Cu and O ion guesses with
isolated closed-shell Y³⁺ and Ba²⁺ densities. Keep the branch with the
central spin opposite its neighbors. Follow eight energy-DIIS cycles
by up to 100 commutator-DIIS cycles of unrestricted Hartree–Fock, with
an energy tolerance of 10⁻¹⁰ hartree. At u = −0.04, 0 and +0.04 Å the
latter took 39, 61 and 44 cycles before the extra check. Final orbital
gradient norms were below 7.3 × 10⁻⁶ in atomic units. The unrestricted
determinants have ⟨S²⟩ ≈ 4.759, above 3.75 for a pure spin 3/2.
This broken-symmetry input has spin contamination. The subsequent
finite five-orbital diagonalization resolves total spin separately.

The signed coordinate moves O by u(1,−1,1,−1)/2 along z, with edges
ordered +x,+y,−x,−y. Each oxygen moves at most 0.02 Å. FC03 uses
the same projected Cu anchors on all three geometries. FC04 uses
a central difference in u with step 0.04 Å. All three points are
independent. Absolute energies from different quantum regions are
never subtracted.

| Quantum region | Force (eV/Å) | Curvature (eV/Å²) | Alternating hopping derivative (eV/Å) |
| --- | ---: | ---: | ---: |
| Cu₅O₄ | −0.32457 | −4.74364 | −0.44650 |
| Cu₅O₄Y₄Ba₄ | +0.12108 | +6.03353 | −0.43270 |

At u = 0 the signed hoppings on x and y are 0.36159 and 0.35673 eV.
Their slopes are −0.22900 and +0.20370 eV/Å. Opposite bonds agree to
1.1 × 10⁻¹¹ eV/Å. A separate YC05 restart from the zero-displacement
checkpoint at cycle 49 used 24 history vectors and the same convergence
settings. The energy changed by 3.84 × 10⁻¹⁰ hartree, the largest
hopping change was 8.63 × 10⁻⁶ eV or less and the largest restricted
exchange change was below 5.22 × 10⁻⁷ eV. These checks do not bound
basis error, boundary error, alternative spin states or the second-order
step error with just one step. In particular the force is nonzero.
Only under an external compensating force does FC19 give a clamped
harmonic energy of 39.71 meV. This curvature includes electronic
relaxation. Feeding it back as a bare spring for those same electrons
would count some response twice.

## Three different electronic tests

**Frozen-core projection, YC02–03.** In the symmetric orthogonal basis,
form the five FC03 spin-density orbitals W. Project the spin-summed
density onto the complement of W and freeze the 117 most occupied
orbitals as doubly occupied. The occupations across the cut are near
1.999 and 0.001. Write A and C for active and frozen columns in the
original basis and D = 2CCᵀ. The [closed-shell core convention](https://pyscf.org/_modules/pyscf/mcscf/casci.html)
gives h = Aᵀ(h₀ + J[D] − K[D]/2)A. The external electrostatic field
is included in h₀. The same density fitting blocks Bᴸ give

    Lᴸ = Aᵀ Bᴸ A,    (ij|kl) = Σᴸ Lᴸᵢⱼ Lᴸₖₗ.

The Gram structure ensures positive semidefiniteness in pair-density
space. Keep the same h and all 625 integrals for five, four and three
electrons at each fixed geometry. Use the spin-averaged Fock hopping
only for a separate comparison. The five-orbital calculation would
otherwise count interactions among active electrons twice.

**Two orbitals, EX04 and YC04.** Empty the three spectator orbitals.
Define V = (ii|jj), Kₑₓ = (ij|ji), Uᵢ = (ii|ii),
a = hᵢᵢ + hⱼⱼ + V + Kₑₓ, bₖ = √2[hᵢⱼ + (ij|kk)].
The triplet energy is a − 2Kₑₓ. In the order single-occupancy singlet,
double occupancy i, double occupancy j the singlet Hamiltonian is

    [ a     bᵢ          bⱼ       ]
    [ bᵢ    2hᵢᵢ + Uᵢ   Kₑₓ      ]
    [ bⱼ    Kₑₓ         2hⱼⱼ + Uⱼ ].

The exchange gap is J = a − Eₛ − 2Kₑₓ with Eₛ the lowest eigenvalue.
The following numbers use meV and u = 0.

| Central bond | Direct −2Kₑₓ | Lowering a − Eₛ | J |
| --- | ---: | ---: | ---: |
| x | −4.527 | 15.625 | +11.097 |
| y | −4.155 | 15.147 | +10.992 |

The mean electrostatic costs D of EX10 are 25.53 and 25.65 **eV**.
The large unscreened costs and empty spectators limit the meaning of
these small gaps. Neither is an experimental exchange constant.

**All five orbitals, EX03 and EX07.** With Eᵢⱼ = Σσ c†ᵢσ cⱼσ,
normal ordering gives

    H = Σ hᵢⱼ Eᵢⱼ + Σ (ij|kl) (Eᵢⱼ Eₖₗ − δⱼₖ Eᵢₗ)/2.

The fixed core energy cancels in Δ = 2E₄ − E₅ − E₃. The three
minimum-|Sz| sectors have dimensions 100, 100 and 50. An independent
PySCF full configuration interaction solver checked all nine ground
energies to within 10⁻⁹ eV. At u = 0 the mean center-neighbor spin
correlation is −0.37444 and the mean double occupancy is 0.000299.
The first singlet removal peak lies 0.5343 eV above the three-electron
ground level in both bond probes, with d weight 0.2962 and extended
s weight 0.00000155. Their integrated weights are 0.6241 and 0.6251.
The order depends on the energy window. The three-electron ground spin
changes from 3/2 at zero displacement to 1/2 at positive displacement.
The first gap at zero is just 0.224 meV. No derivative across a putative
level crossing is extracted.

**Repeated density model, YC04.** As a separate test repeat the axial
FC03 hoppings over the [eight-site torus](EXCHANGE.md), averaging opposite
bonds. Use U averaged over the five sites and V over the four central
bonds, with other interactions dropped. Sum the pair probe over all
16 bonds, allowing carriers to move over the entire cell. This tests
a spatially extended pair at fixed distortion. The imposed periodicity,
restricted relative form, missing screening, and use of cluster
hoppings prevent a bulk interpretation. In orthorhombic symmetry d and
extended s denote projections which can mix.

| u (Å) | Five-orbital Δ (eV) | Eight-site Δ (eV) | Eight-site ground d weight | Ground extended s weight |
| ---: | ---: | ---: | ---: | ---: |
| −0.04 | −4.3821 | −1.9681 | 9.05 × 10⁻⁵ | 2.19 × 10⁻⁸ |
| 0 | −4.3995 | −1.9692 | 4.54 × 10⁻⁶ | 5.23 × 10⁻¹¹ |
| +0.04 | −4.4133 | −1.9661 | 2.93 × 10⁻⁵ | 2.22 × 10⁻⁹ |

Every difference disfavors concentrating both holes in one copy of the
finite system. Charging a frozen cluster changes its net charge. Its
unscreened charging energy remains in Δ. The eight-site result also
has large shell effects. Neither is a measurement of bulk binding.

## How much can the exchange vibration contribute?

YC06 differentiates the *restricted dimer gaps* using the two end
points of the scan. Averaging opposite bonds gives J′ₓ = −16.99 and
J′ᵧ = +14.71 meV/Å. Per bond the uniform slope is (J′ₓ+J′ᵧ)/2 =
−1.14 meV/Å. The alternating slope j = (J′ₓ−J′ᵧ)/2 is −15.85 meV/Å.
The factor of two corresponds to the difference between a single
bond coefficient and a projection onto the unit four-bond vector.

For a scale check only, transfer j to the tetragonal square of
[EX22–24](EXCHANGE.md#can-a-sign-changing-exchange-vibration-create-the-preference).
Use the positive curvature with an assumed compensating force, a
single harmonic coordinate and only the alternating slope. This
keeps the local coordinate amplitude on each bond and discards
orthorhombic mixing. The resulting upper bound on the energy lowering
of the square singlets, 3j²/(2K), is **0.0625 meV**. It is conditional
on that independent oscillator model. It is neither an additional
material interaction nor a bound on all spin and lattice effects.
The zero-displacement gaps already include ordinary electronic
mixing. They must not be added to the full active-space Hamiltonian.

## Reproduction

Use the checkout with the project dependencies. The archived replay
requires no PySCF. Full regeneration needs PySCF 2.15.1, scratch space
for density fitting and substantial CPU time. Run in a fresh directory
for output, from the repository root.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p run/checkpoints
for u in -0.04 0 0.04
do
  python -m scripts.ybco_cage "$u" "run/yb_$u.json"
done
python -m scripts.ybco_cage 0 run/checkpoints/zero.json --restart-after 49
python -m scripts.check_ten_sites > run/ten.jsonl
python -m scripts.check_exchange run --verify-fci > regenerated.json
python -m scripts.check_exchange > replay.json
```

The archived restart read the saved cycle-49 density and reused the
unchanged density-fitting blocks. The restart option regenerates that
density in memory. Convergence paths depend on the numerical libraries.
Inspect the spin, gradients, occupations, projection residuals and
signed differences before comparing results. The
[archive](../data/exchange.json) includes the three original points,
the separate restart, one- and two-body integrals and source hashes.
