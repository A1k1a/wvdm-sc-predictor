# Can the internal response become collective?

Two calculations check different ways to generate a low-energy response.
A hypothetical high-gap electric dipole on every Cu site has too little
mutual feedback to develop a soft electric mode in the tested frequency
range. Four interacting magnetic moments do give low energies. The same
levels occur with an ordinary Bohr moment, and the velocity coupling to
oxygen is weak. Neither calculation derives a microscopic WvdM current.

## Electric response of a layer

Assume one fixed center per Cu on a rectangular layer. Remove translation
from the internal response. The [DP04 budget](DIRECT_PAIR.md) assumes
positive spectral weights totaling at most e²/mₑ per direction and
all internal frequencies at least Ω₀ = mₑc²/ℏ. These are hypotheses.
The local isotropic polarizability on the imaginary axis is then at most

    A(iν) = e²/[mₑ(Ω₀²+ν²)].

For real frequencies below the assumed gap replace +ν² by −ω². The
response must already include any local self-field corrections and obey
the same bound. No self block is added. See [coupled dipole oscillators](https://arxiv.org/abs/1210.8343)
for a related treatment of collective polarization.

For a distinct source at distance r let n point towards the receiver and
x = ωr/c. With the exp(−iωt) convention the [vacuum electric dipole field](https://webhome.phy.duke.edu/~rgb/Class/Electrodynamics/Electrodynamics/node129.html)
per dipole is (PL01–02)

    G = exp(ix) [(3nnᵀ−I)(1−ix) + (I−nnᵀ)x²] / (4πε₀ r³).

This follows by applying ∇∇ᵀ + (ω/c)²I to the outgoing scalar Green
function divided by ε₀. For y = νr/c ≥ 0 the longitudinal and transverse
magnitudes after removing the prefactor are 2(1+y)exp(−y) and
(1+y+y²)exp(−y). Both are bounded by two. At real frequency use
2+2|x|+x² instead.

Let a be the smaller spacing. A square shell of index m contains at
most 8m sites at distance at least ma. For the full imaginary-axis
layer the sum of block norms in each row or column is at most

    Gmax = 16 [Σ(m=1…n) m⁻² + 1/n] / (4πε₀ a³).

The tail uses the integral of x⁻². The same bound holds in the Euclidean
operator norm by weighted Cauchy–Schwarz on each row followed by the
column sum. For a finite patch of width 2n+1 sites the largest shell
relative to any site is 2n. At real frequency with κ = |ω|a/c use

    Gmax = 8 Σ(m=1…2n) (2/m² + 2κ/m + κ²) / (4πε₀ a³).

This second estimate cannot be taken to infinite area. In particular it
does not rule out propagating electromagnetic modes of an infinite layer.

Let α be the block diagonal local response. For p = α(E+Gp) define
η = A Gmax. If η < 1, a convergent geometric series gives

    ‖p−αE‖ ≤ η ‖αE‖/(1−η).

There is no nonzero solution with E = 0 within this bound (PL03–04).
On the imaginary axis write C = α^(1/2) G α^(1/2), which is real
symmetric. For a displacement u supplying field Lu, the softening is

    δK = Lᵀ α^(1/2) (I−C)⁻¹ α^(1/2) L ≤ A ‖L‖²/(1−η).

It is nonnegative. Its difference from the sum of local softenings is
at most η/(1−η) times that sum (PL05). The calculation excludes
ordinary conduction, exchange, other layers and crystal polarization.

## A local alternating displacement

Move just four oxygens with the [signed normalization](FOUR_OXYGEN.md).
For each Cu site i the electrostatic derivative is

    Lᵢ = Σⱼ eⱼ Q (3nᵢⱼ nᵢⱼᵀ−I) ẑ / (4πε₀ rᵢⱼ³).

Q = −2e, and n points from oxygen to Cu. The field can vanish at the
center and remain finite elsewhere. The distance in shell m is at least
(m−1/2)a. Using Σ|eⱼ| = 2, tensor norm two and the integral tail of
m⁻⁵ bounds the omitted squared field outside shell n by (PL06)

    32 [Q/(4πε₀ a³)]² / [n⁴ (1−1/(2(n+1)))⁶].

By contrast, the **uniform repetition** of the alternating pattern in
a tetragonal plane changes sign under a quarter turn about each Cu.
A three-dimensional vector has no eigenvalue −1 under that rotation.
The complete field derivative therefore vanishes on every Cu in this
special extended mode (PL08). The local source breaks that translation
symmetry. See the [shared oxygen metric](SLOW_PAIR.md#which-oscillator-moves).

The [archive](../data/slow_pair.json) checks n = 8, 16, 32, 64 and 128.
For the two illustrative geometries the whole-layer imaginary-axis
feedback is below 1.99 × 10⁻¹⁰ at n = 128. The finite 257×257 patch
real-frequency bound is below 1.99 × 10⁻¹⁰ from zero through 33 meV.
This window uses the upper end of the separate
[32 ± 1 meV calculation, Table I](https://arxiv.org/pdf/1402.4680#page=4)
as a probe. It does not assign a YBCO phonon energy.

| Geometry | Isolated center ceiling | Whole layer ceiling |
|---|---:|---:|
| Tetragonal La₂CuO₄ | 0 | 3.68 × 10⁻¹⁰ |
| YBa₂Cu₃O₇ example | 1.05 × 10⁻¹² | 3.53 × 10⁻¹⁰ |

Static ceilings are in eV/Å², rounded up. The omitted uncoupled tail is
below 9.51 × 10⁻¹⁹ eV/Å². The increase over the center comes mainly from
driving more sites directly. Mutual amplification is tiny. A low-energy
internal spectrum outside the assumed budget would require a new analysis.

## Four magnetic moments

Use a different geometry, the [four corners and edge oxygens of KV07](COLLECTIVE_PAIR.md).
Place a Pauli moment −μσ on every corner. Include all six vacuum magnetic
dipole pairs and omit exchange and contact terms. The calculation compares
μB with the [WvdM matched value](COLLECTIVE_PAIR.md#1-currents-and-magnetic-orientations)
μ = (1+α_EM/(2π))μB. The latter prescription supplies a moment only.
The Hamiltonian and coefficient B of the alternating oxygen velocity are

    H = Σᵢ<ⱼ Cᵢⱼ σᵢᵀ(I−3nnᵀ)σⱼ,     Cᵢⱼ = μ₀ μ²/(4πr³),
    B = Σᵢ bᵢ·σᵢ,                  bᵢ = Σⱼ eⱼ bᵢⱼ.

Here bᵢⱼ is the signed momentum in KV03. Its convention uses the vector
from the Cu to the oxygen. Diagonalize the 16-dimensional spin Hamiltonian.
Each pair has norm at most 4Cᵢⱼ by its three principal values. The full
width W is at most 8Σ Cᵢⱼ. Since spins at different sites commute,
‖B‖ = Σ|bᵢ| (PL09–10).

For imaginary energy z = ℏν > 0 at zero temperature, insert the excited
states of gaps Δ into the connected correlation function. Integrating
both imaginary-time directions gives (PL11–12)

    χ_B(iν) = Σₙ 2Δₙ |⟨n|B|0⟩|²/(Δₙ²+z²),
    χ_B/M ≤ (‖B‖²/M) min(1/z, 2W/z²).

The first bound uses 2Δz ≤ Δ²+z² and completeness. It survives changing
the spin spectrum at fixed B. The second uses the specific bandwidth.
The momentum square (P−B)²/(2M) retains its contact term. Integrating P
leaves the imaginary-time vertex −iB ∂τu. The second cumulant contributes
+ν²χ_B to the inverse displacement propagator, a mass term. This contribution
vanishes in the static limit. Direct displacement dependence of exchange
would be a different interaction.

| Geometry | Moment | Lowest gap (μeV) | Width (μeV) | χ_B/M at z = 32 meV |
|---|---|---:|---:|---:|
| La₂CuO₄ | Bohr | 0.21118 | 17.605 | 1.85 × 10⁻¹⁶ |
| La₂CuO₄ | Matched | 0.21167 | 17.646 | 1.86 × 10⁻¹⁶ |
| YBCO | Bohr | 0.20491 | 17.144 | 1.63 × 10⁻¹⁶ |
| YBCO | Matched | 0.20539 | 17.184 | 1.64 × 10⁻¹⁶ |

M is the neutral oxygen-16 mass approximation for this normalized motion.
The spectral residuals are below 2 × 10⁻¹⁴ μeV. Even the spectrum-independent
bound is below 3.25 × 10⁻¹² at this transfer. The low levels belong to
collective orientations of fixed spins. They supply no evidence for a
phase oscillation of internal light or for charged pair transport.

Reproduce with the [analysis driver](../scripts/check_slow_pair.py) and
[tests](../tests/test_core_sheet.py), including a direct finite-patch
retarded matrix and an independent static field difference.
