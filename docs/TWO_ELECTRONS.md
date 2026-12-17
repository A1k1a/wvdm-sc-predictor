# What can be derived about exchange from two WvdM electrons?

The published equations examined here leave the two-electron interaction
underdetermined. We can identify a missing source, derive an exact magnetic
interaction **conditional on a prescribed current and a quantum doublet**,
and construct two such currents that agree on several single-particle
quantities but give opposite signs of the isotropic term. No exchange
coefficient is fitted or inferred from a transition temperature.

The [previous analysis](EXCHANGE.md) showed why two collinear energy
expectations do not determine spin exchange. Here the question is whether
the field equations or extra single-particle information close that gap.

## 1. The dual field and its missing source

[Benn and Williamson, §§4.3–4.4](https://quicycle.com/wp-content/uploads/2023/02/ThePhotonicTopologyofQuantumSpin_021223.pdf#page=12)
discuss oppositely rotating flows, phase coherence and a paired state.
Their discussion distinguishes coincident and adjacent configurations.
Equation 1 in §4.4 specifies free evolution. Equation 3 identifies a spin
sector and allows a nonzero right-hand side for an external interaction.
To determine what can drive that sector, retain the dual divergence
equation in [Williamson, Eq. 8](https://quicycle.com/wp-content/uploads/2020/05/LmIOP3-copy.pdf#page=6)
along with the curl equation. The signs below define C on the positive
curl side of the latter. Like the [electric calculation](LOW_FREQUENCY.md)
we take E = √ε₀ E_SI, B = B_SI/√μ₀ and ∂₀ = ∂/(c∂t).

    div B + ∂₀Q = Rₘ,            curl E + ∂₀B + grad Q = C,
    div E + ∂₀P = R,             curl B − ∂₀E − grad P = J.

SX01–02 introduce placeholders Rₘ and C for independent sources. R and
J are ordinary charge and current in these units. Taking the divergence
of the first curl equation and differentiating the first divergence
equation eliminates B exactly.

    (∂₀² − Δ)Q = ∂₀Rₘ − div C.

Grant two ordinary conserved electric currents at arbitrary separations.
If neither supplies an extra dual source, there is zero **induced** Q
in the whole-space linear problem with zero initial data and no incoming
wave. The result follows by conservation of the homogeneous wave energy.
Even a curl source for C by itself has zero divergence. A pre-existing
homogeneous solution could remain. An internal boundary with independent
matching data, a nonlinear source or a new constitutive law would change
the problem. The ordinary magnetic field can still respond.

The energy balance makes the additional requirement explicit. Writing
u = (E²+B²+P²+Q²)/2 and contracting the four equations gives

    ∂₀u + div(E×B + PE + QB) = PR − E·J + QRₘ + B·C.

All terms have units of energy density per length. A proposed spin
source has to account for its work. Prescribing an energy benefit for
opposite winding without specifying the source would leave that balance
open. The equations above are a test of one coupling prescription.
They do not exclude every interacting extension of the model.

## 2. What if relative phase provides the selection?

[SX06 and SX14](../wvdm_sc/two_electrons.py) test the quadratic Maxwell
part of the [overlap hypothesis](https://quicycle.com/wp-content/uploads/2020/05/mendel_JGW-copy.pdf#page=2).
Write the single-harmonic cross energy as Re[eⁱᵟ(A + sB)], with complex
overlap energies A and B even and odd under a relative orientation
reversal s = ±1. This covers any two prescribed values of the complex
overlap. A uniform average over the relative phase δ vanishes. If the
phase can relax freely, the minimum is −|A+sB|. The difference of the
two minima is

    −4 Re(A* B) / (|A+B| + |A−B|),

with zero difference if both vanish. A purely odd overlap can always
absorb the reversal in a phase shift of π. A sign preference requires
more information about both overlaps or a separate constraint on phase.

There is a sharper result for coincident profiles. Take physical fields
to be real parts of harmonic amplitudes and put F = (√ε₀ E, B/√μ₀).
For identical profiles the least cross energy is −‖F‖²/2. For a
time-reversed partner (√ε₀ E*, −B*/√μ₀), it is

    −|∫ (ε₀ E·E − B·B/μ₀) d³r|/2 ≥ −‖F‖²/2.

The inequality is Cauchy–Schwarz since reversal preserves the norm.
This freely sliding harmonic cannot give the reversed pair a lower
minimum. It excludes DC charge, source work, changes of the profiles,
higher harmonics and any independent phase locking. A locked relative
phase would require an explanation of its value and energy cost.

## 3. Deriving the static magnetic tensor

SX03 grants a local two-state quantum space with time reversal iσᵧ
followed by complex conjugation. A Hermitian local operator has an I
part and a Pauli-vector part. Time reversal makes charge proportional
to I and current linear in σ. With full rotational covariance at one
center the tensor mapping spin to current can contain I, nnᵀ and n×,
where n is the radial unit vector. Inversion forbids the first two
because current is polar and spin is axial. Radial integration of the
last term gives

    j = curl M,    M = −μ f(r) σ,    ∫ f d³r = 1.

Here μ is the moment magnitude and f is a decaying radial profile in
inverse cubic metres. Integration by parts gives ∫r×j/2 = −μσ. This
is the general stationary current under the stated restrictions. A
magnetization profile may have either sign. Crystal anisotropy, orbital
transfer and the derivation of the doublet itself remain outside this
argument.

Define C_f(R) = ∫f(r)f(r−R)d³r and Φ = (1/4πr) ∗ C_f. For prescribed
permanent moments in vacuum, solve the static Maxwell equations with
decaying boundary conditions. The transverse field is
B₁ = μ₀[I + grad div (−Δ)⁻¹]M₁. The source-inclusive mechanical
interaction −∫M₂·B₁ has the form σ₁ᵀAσ₂ with

    A = −μ₀ μ² [C_f I + Hess Φ],      −ΔΦ = C_f.
    J_iso = 4 tr A / 3 = −(8/3) μ₀ μ² C_f(R).

The mechanical energy assumes permanent moments. Simply integrating
the positive magnetic field cross term alone would miss source work.
The coefficient J_iso multiplies S₁·S₂ with S = σ/2. The remaining
tensor is traceless. The factor two in tr A comes from retaining the
contact term in the projection. This is magnetic coupling of fixed
centers. Antisymmetrized orbital exchange and virtual hopping are
separate mechanisms.

SX04–05 and SX11 give three useful checks.

* For C_f ≥ 0, in particular for f ≥ 0, the scalar part favors the
  triplet centroid or gives zero. This statement does not order all
  individual triplets in an anisotropic tensor.
* Let T = R⁻³ ∫₀ᴿ C_f(r) r² dr. The transverse and longitudinal
  eigenvalues are μ₀μ²(T−C_f) and −2μ₀μ²T. Outside nonoverlapping
  spherical supports T = 1/(4πR³) by normalization, so J_iso = 0
  exactly. This also follows from the trace without assuming a small
  ratio of sizes to separation.
* With common spin phases and quantization axis n the matrix element
  ⟨↓↑|H|↑↓⟩ is tr A − nᵀA n. Its average over three orthogonal axes
  is J_iso/2. The triplet centroid minus singlet energy is J_iso.
  A nonzero flip on one axis therefore need not favor a singlet.

For a numerical comparison only, take the
[1997 moment matching, Eqs. 6–12](https://www.thesimpleuniverse.com/Articles/article-1997IsTheElectronAPhotonWithToroidalTopology.pdf#page=14)
of KV01 and assume its radius is also an upper limit on magnetic
support. This last condition is extra. The current need not be a
literal thin loop. SX13 at 3.82 Å gives the following energies in μeV.

| Moment | Flip along bond | Flip perpendicular | J_iso |
| --- | ---: | ---: | ---: |
| Bohr | +1.92604 | −0.96302 | 0 |
| (1+α/2π) times Bohr | +1.93051 | −0.96526 | 0 |

## 4. Two equal-moment profiles with opposite signs

SX07–10 provide a counterexample to inferring J_iso from single-center
data even if the profiles overlap. Let a be any positive length, y = a²k²
and F(k) the Fourier transform of f with negative exponential convention.
Choose two smooth localized test currents with

    F± = exp(−y/2) P±(y),       P± = 1 ± D/√V,
    D = y²(y−7/2),             V = ⟨D²⟩ = 17955/32.

Brackets average with the normalized measure exp(−y)d³k. Its moments
are M₀ = 1 and Mₙ₊₁ = (n+3/2)Mₙ, by integration by parts. We choose
the y² factor to preserve the slope at zero. Orthogonality to the
constant fixes 7/2 = M₃/M₂. The two branches have identical F(0),
derivative in y at zero, ⟨P⟩ = 1 and ⟨P²⟩ = 2. Thus they agree on
net moment and its second spatial moment. Their magnetic self energies
are equal to μ₀μ² C_f(0)/3 by the transverse projection and angular
average. The profiles allow reversing local currents.

Both can also have identical static field angular momentum. Supply the
same spherical charge q g_a with g_a a normalized Gaussian of variance
a² per axis. In Coulomb gauge write the vector potential as
h(r) m×r for a classical fixed moment m. Integrating the angular
dependence gives

    ε₀ ∫ r×(E×B) d³r = −(8π/3) ε₀ m ∫ r² E_r (r²h)′ dr
                     = ∫ ρ r×A_vector d³r.

The surface term vanishes at both ends, and Gauss's law gives the
second equality. With A_vector(k) = iμ₀ k×m F(k)/k² and the Gaussian
charge transform, the result is (2/3) μ₀ q a² m G(0) ⟨P⟩, where
G(R) = exp(−x)/(8π³ᐟ²a³) and x = R²/(4a²). This fixes equality
across the examples. It makes no claim of attaining ℏ/2.

For the overlap, inverse transform F² term by term. Multiplication by
y applies −a²Δ to G. Starting at L₀ = 1 the successive ratios to G obey

    Lₙ₊₁ = (3/2−x)Lₙ + (2x−3/2)Lₙ′ − x Lₙ″.

At x = 4 the values from n = 2 to 6 are −1/4, 97/8, 721/16,
947/32 and −65105/64. Substitution gives an exact sign witness

    C±(4a)/G(4a) = −3562/17955 ± 26/√(17955/32)
                 ≈ +0.89924430, −1.29601400.

The calculation uses rational arithmetic before the final square root.
Independent radial Fourier quadrature at two tolerances checks the
values. The two signs of J_iso are therefore opposite. No material
distance was used to set a. These are prescribed static sources, with
no proposed confinement, stability, charge transport or WvdM field
solution. The example tests sufficiency of the matched data.

## 5. What is still missing?

SX12 separates a rotation result from a two-particle rule. At the
level of a labeled tensor product, both signs of the swap operator
square to I and carry U⊗V to V⊗U by conjugation. The single-particle
rotation law does not distinguish the signs. Nor does it fix an
interaction. For example a hypothetical scalar energy b(R) times
Swap = (I + σ₁·σ₂)/2 respects common rotations and label exchange,
alters a flip by b and changes the singlet–triplet splitting by 2b.
One can choose support away from both coincidence and infinity.
This demonstrates missing information only. No b is put into the solver.
It does not challenge spin statistics in relativistic quantum theory.

An independent prediction would need interacting boundary or source
equations, their energy including work, two normalized states with a
specified exchange law, and a calculation of both diagonal and transition
currents at finite separation. The [recent mathematical work on the
quantum Heisenberg ferromagnet](https://github.com/openai/math/tree/main/preprints/Spontaneous-magnetization-in-the-quantum-Heisenberg-ferromagnet-September-24-2026)
starts with a spin interaction. That premise cannot supply the missing
microscopic coefficient here. The [screening](ENVIRONMENT.md) and
[doping](DOPED.md) controls use additional conventional physics.

Run `wvdm-sc two-electrons --distance-a 3.82`. The magnetic controls
and the dimensionless counterexample are separate JSON objects.
Both the independent WvdM exchange and the material temperature stay null.

The [virtual-transition calculation](VIRTUAL_EXCHANGE.md) now tests
whether electric internal excitations can supply a spin flip, including
a bound on the complete static Coulomb interaction for separated cores.
