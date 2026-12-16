# Can a d-wave pair survive finite phonon energy and repulsion?

The answer depends on which intermediate charge states the hopping operator
can reach. **If every hop excludes double occupancy, the attractive singlet
term of the instantaneous star model cancels exactly.** With finite onsite
repulsion and an explicit phonon, a separate variational calculation proves
binding in a high-frequency region. The three-state proof leaves slow modes unresolved.
A [coherent phonon calculation](SLOW_PAIR.md) gives a separate sufficient
condition that reaches the slow limit and checks its displacement scale.
The [four-oxygen calculation](FOUR_OXYGEN.md) checks why the distinction
matters for the illustrative cuprate geometries.

## First check the projection order

Use the [square lattice and conventions of KV12–17](STAR_PAIR.md). Let P
exclude double occupation, R = I−P, and N project onto neighboring pairs.
Let Dₚ hop either electron between the central site p and its four neighbors
with horizontal weights +1/2 and vertical weights −1/2. Let vₚ be the
unit vector of those signed weights on the four incident singlet edges.

In the singlet sector FC10 gives the positive operator

    S = Σₚ P Dₚ R Dₚ P = N + 2 Σₚ |vₚ⟩⟨vₚ|.

Only an adjacent pair can reach double occupancy in one hop. For a given
center the amplitude to double-occupy that center is √2 times the signed
sum of edge amplitudes. The four ways to double-occupy an outer site end
at distinct sites. Each adds twice the squared edge weight. Both ends
of an edge together contribute 2 × 2 × (1/2)² = 1 to its diagonal.
This proves the identity for general singlet amplitudes.

The earlier Hamiltonian used −ΛΣₚ P Dₚ² P. When double occupation is
forbidden even at intermediate steps the operator becomes

    −Λ Σₚ (P Dₚ P)² = −Λ Σₚ P Dₚ² P + Λ S.

The outer-product part of Λ S cancels the entire connected attraction
of KV14. The restricted sum of two dressed one-body Hamiltonians remains,
plus **(V+Λ)N**. For V ≥ 0 this cannot fall below the separated threshold
by the variational principle. FC11 concerns this instantaneous Hamiltonian
only. The previous 0.80844 threshold continues to describe the other
ordering at V = 0. A finite Hubbard cost requires treating intermediate
states explicitly.

## Explicit quantum oscillators

Take a common optical energy w = ℏω > 0. Use positive Λ, nonnegative bare
hopping t, onsite cost U and nearest-neighbor cost V in one energy unit.
In a two-electron sector the independent model FC09 is

    H = Hhop + U R + V N
        + Σₚ [w aₚ†aₚ − √(Λ w) (aₚ+aₚ†) Dₚ].

Each center has a separate harmonic coordinate. Its vacuum energy is
subtracted. With a physical linear hopping derivative g this normalization
would give Λ = g²/(2K). No assumption about a specific material value is
needed in the proof. No instantaneous interaction is added on top of the
explicit oscillators.

The d symmetry here refers to the **combined electron and phonon state**
(FC27). For a square point-group operation g let χ be −1 if g exchanges
the two axes and +1 otherwise. The alternating weights give Dₚ → χ D_{gp}.
The local normal coordinate must transform with the same sign, so
aₚ → χ a_{gp}. The two factors cancel in the vertex. The vacuum is
invariant, and creating a phonon together with Dₚ and summing over p
preserves the initial pair symmetry. P and R commute with these operations.

### Lower bound on two separated carriers

Complete a square for each oscillator separately,

    w (aₚ† − √(Λ/w) Dₚ)(aₚ − √(Λ/w) Dₚ) ≥ 0.

The omitted term is −Λ Dₚ². The single-carrier dispersion from KV13
therefore bounds the dressed one-carrier minimum below. Doubling gives
the lower bound E* = −2 max(Λ+4t,5Λ) on two separated carriers (FC12).
The argument does not assume simultaneous saturation of different squares.
At finite w the actual separation threshold can be higher.

### Upper bound for a pair

Take the normalized zero-momentum d trial pair ψ from KV15 with no phonons.
On a periodic even square of side at least six, ψ has opposite signs on
horizontal and vertical edges. The same calculation holds in the infinite
zero-momentum fiber. By KV15, Σₚ ‖Dₚψ‖² = 21/2. The expectation of S
is 1 + 2 × 2 = 5, so 11/2 remains in the sector with distinct sites.

Use the vacuum trial state and the separately normalized one-phonon states

    Σₚ P Dₚ ψ ⊗ |1ₚ⟩,      Σₚ R Dₚ ψ ⊗ |1ₚ⟩.

Every one-hop image has both carriers on the same sublattice. A bare
nearest-neighbor hop changes this parity. Thus hopping has zero matrix
elements inside the one-phonon block. The phonon vertex changes the
phonon number by one. Orthogonality of the local phonon labels then gives
the following projected matrix (FC13).

    [ V                 −√(11Λw/2)   −√(5Λw) ]
    [ −√(11Λw/2)          w           0       ]
    [ −√(5Λw)             0           w+U     ]

Its lowest eigenvalue is an upper bound for the full d-sector minimum.
Taking the Schur complement after subtracting E* gives a sufficient
condition for a strict energy gain below two separated polarons,

    V − E* < Λw [ (11/2)/(w−E*) + 5/(w+U−E*) ].             (FC14)

There is no phonon-number truncation error in the direction of this
inequality. The chosen subspace can miss a lower state. Failure of the
test leaves binding unresolved. The comparison establishes neither the
global symmetry of the lowest state nor a finite-frequency pair mass,
many-body stability, phase stiffness or Tc.

### Boundary and counterexample checks

When U = V = 0 and t = Λ, the inequality reduces to w > 200Λ. Exactly at
equality the result is unresolved. For Λ ≥ t and V < Λ/2, replacing both
denominators by the larger one gives a sufficient finite upper threshold

    w > (10Λ+V)(U+10Λ)/(Λ/2−V).                              (FC15)

In particular a region survives finite U and positive V (FC23). For regression
we use ratios in units of Λ. With t = U = Λ, V = Λ/8 and w = 400Λ the
test succeeds. Increasing U to 100Λ at the same V and w makes this trial
inconclusive. Those are synthetic tests. FC21 compares the inequality
using exact rational arithmetic on the decimal representations of the
inputs to the function. Floating-point diagonalization checks the
energy scale. The CLI reads floating-point values.

The test itself has a severe limitation. Its right side cannot exceed
10.5Λw/(w+10Λ). The left side is at least V+10Λ. Success therefore
requires both Λ > 2V and w > 200Λ, hence w > 400V (FC20). The separate
lower bound w > (V+8t)/1.05 follows by using −E* ≥ 10Λ in both
denominators. **These are limitations of the three-state proof.**
They do not set a physical minimum phonon energy.

[Hirayama et al., Table VI](https://arxiv.org/pdf/1708.07498#page=21)
give |t| = 0.482 eV, U = 4.995 eV and nearest-neighbor V = 1.109 eV for a
one-band La₂CuO₄ calculation. Their notation uses Vn for the nearest
neighbor. The static values omit frequency dependence. The much smaller
[32 ± 1 meV zone-center energy](https://arxiv.org/pdf/1402.4680#page=4)
comes from a different antiferromagnetic calculation. Inserting the former
V into the limitation of this proof would demand w > 443.6 eV.
This mismatch demonstrates why the proof cannot settle the cuprate case.
It would be invalid to assign the zone-center mode independently to each
Cu, mix the one-band values into the cluster, or infer a zero transition.
See [bond phonons and bipolarons](https://arxiv.org/abs/2203.07380) for
a related mechanism with different oscillator coordinates.

## Reproduction

```sh
wvdm-sc finite-pair --t 1 --coupling 1 --phonon 400 --onsite 1 --neighbor 0.125
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_finite_pair.py
```

All five inputs are required in common energy units. The CLI returns
`below_two_separated_carriers` or `unresolved` and keeps material fields
null. FC24 tests the three-state matrix by explicit action on ordered
up/down coordinates and all one-phonon labels on a 6×6 torus. A second
test uses a general symmetric spatial state to verify cancellation when
each hop is projected. See the [code](../wvdm_sc/retarded_pair.py) and
[boundary checks](../data/four_oxygen.json).
