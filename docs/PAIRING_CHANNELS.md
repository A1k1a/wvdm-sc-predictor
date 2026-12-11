# Can internal motion produce a mobile charged pair?

Copper neck refinement is paused. The [PAW result](CU_PAW.md) remains an
independent normal-state control. This study tests charge stability, transfer
of energy between two objects, lattice relaxation and the phase carried by a
moving pair. It uses no supplied material Fermi energy, fitted superconducting
parameter or transition label. No material binding energy, stiffness or
transition has been derived. The archive records all three as null.

## 1. A charge and localization test for a specific published equation

Take the first four components of Eq. (8) and the scalar-only choice in
§7 of [Williamson, *A new linear theory of light and matter*](https://quicycle.com/wp-content/uploads/2020/05/LmIOP3-copy.pdf).
Set the magnetic scalar to zero. Write ∂₀ = ∂/(c∂t) in a fixed rest frame.
Normalize the electric field as E = √ε₀ E_SI. In these conventions

$$\nabla\cdot E=-\partial_0 P,\qquad
\partial_0 E=\nabla\times B-\nabla P,\qquad
\partial_0 B=-\nabla\times E,\qquad \nabla\cdot B=0.$$

Two consequences follow if these equations hold throughout ordinary space,
including the core, with single-valued smooth fields and no extra sources.

* **Localization.** Taking a divergence and a time derivative gives
  (∂₀²−∇²)P = 0. The curl equations give the same wave equation for E and B.
  For a periodic finite-energy solution on all of R³, each temporal Fourier
  harmonic is spatially square integrable. Its spatial Fourier transform can
  have support only on |k| = |ω|/c, a set of zero volume even at ω = 0.
  Every such harmonic vanishes. A toroidal drawing does not by itself change
  the domain of this differential operator.
* **Charge.** In any fixed finite volume V the ordinary Gauss charge obeys
  Q(t) = −(√ε₀/c) d(∫P dV)/dt. A periodic P gives exactly zero mean signed
  charge over a period, regardless of shape or winding. Even without
  periodicity assume ∫P²/2 ≤ U at all times, consistent with the positive
  density in [Williamson 2015, Eq. (8)](https://quicycle.com/wp-content/uploads/2020/05/957015-copy.pdf).
  Integrating in time and applying Cauchy–Schwarz at both endpoints gives

$$|\overline Q|\leq \frac{2\sqrt{2\epsilon_0 U V}}{c\,\Delta t}.$$

With U = mₑc², a sphere of radius 1 Å can maintain a signed mean of magnitude
e for at most 1.03 × 10⁻¹⁶ s under these assumptions. This is a consistency
bound, **not an electron lifetime prediction**. For a periodic field the
stronger exact cancellation applies immediately. An RMS field or outward
magnitude cannot replace signed flux in Gauss's law.

This tests one source-free linear subset. The author also discusses topology
and additional interactions. An excluded core, nontrivial boundary flux,
modified source equation or alternative observable charge could change the
test. Specify the corresponding term, recover a stationary exterior Coulomb
flux, and check conserved stress and energy before normalizing a two-electron
field. Adding more constraints while retaining the same globally valid
homogeneous equations cannot rescue a nonzero periodic solution.

## 2. Direct dynamic interactions at atomic separation

Use the measured rest energy to define a **hypothetical** internal angular
frequency Ω = mₑc²/ħ. At the example 3.82 Å spacing, x = Ωr/c = 989.23.
A static near-field approximation at this frequency is inappropriate.
The following are separate benchmarks with explicitly added assumptions.

**Real resonant radiation.** Model two identical weak electric dipole
transitions in unbounded vacuum. Use the [two-emitter Green function](https://doi.org/10.1103/PhysRevA.2.889).
For transverse dipoles the exchange rate divided by the isolated radiative
decay rate is 0.000706. For longitudinal dipoles it is −0.00000056.
Even the slower collective transverse mode decays at 0.99945 of the isolated
rate. Absolute rates require a transition matrix element. These phase-sensitive
numbers depend on x and the illustrative spacing. Their small envelopes at
large x follow from the inverse powers of x. They are neither a ground-state
pair energy nor a description of a source that emits no dipole radiation.

**Virtual high-frequency dispersion.** As a separate conditional bound,
assign at most one unit of nonnegative electric oscillator strength to
internal modes above or at Ω per object. Extend the ordinary nonrelativistic
sum budget to these modes as a hypothesis. With C = e²/(4πε₀), their volume
polarizability at imaginary frequency is bounded by C/[mₑ(Ω²+ξ²)].
Insert that bound into the zero-temperature isotropic vacuum
[Casimir–Polder dipole term](https://doi.org/10.1103/PhysRev.73.360).
Writing t = ξr/c and α₀ = C/(mₑΩ²),

$$|U_{hh}|\leq\frac{\hbar c\,\alpha_0^2}{\pi r^7}
\int_0^\infty\frac{e^{-2t}(3+6t+5t^2+2t^3+t^4)}
{[1+(t/x)^2]^2}\,dt.$$

The integral is 5.74997, near the asymptotic 23/4. At 3.82 Å the magnitude
is at most 5.37 × 10⁻²⁰ eV versus 3.77 eV bare monopole repulsion. This
bounds only the high–high dispersion channel in the specified oscillator
model. Charged objects also have other interactions. Low-energy spectral
weight, mixed terms, altered sum rules and medium response remain open.
Do not add this hypothetical term to a Hamiltonian already containing it.

## 3. What can the lattice follow?

For a lossless harmonic mode ω, the real drive response relative to its
static value is ω²/(ω²−Ω²). On the imaginary axis replace the minus by plus.
For scale only use the five reported c-axis optical centers for
YBa₂Cu₃O₆.₉₅ at 295 K from [Homes et al., Table 2](https://infrared.phy.bnl.gov/pdf/homes/cphonons.pdf).
These are independent spectroscopic line centers, excluded from prediction.
No measured oscillator strength, line shape, damping or fitted charge is used.

| Center (cm⁻¹) | Energy (meV) | Magnitude at Ω relative to static |
|---:|---:|---:|
| 153 | 18.97 | 1.38 × 10⁻¹⁵ |
| 195 | 24.18 | 2.24 × 10⁻¹⁵ |
| 287 | 35.58 | 4.85 × 10⁻¹⁵ |
| 315 | 39.06 | 5.84 × 10⁻¹⁵ |
| 568 | 70.42 | 1.90 × 10⁻¹⁴ |

This extrapolates only a mechanical oscillator. It does not describe the
full dielectric function at 511 keV. Ordinary slow forces can still act.
If the force is quadratic in two real fields, their product contains a
difference frequency and a sum frequency. The difference would reach these
phonon scales for relative detunings 3.71 × 10⁻⁸ to 1.38 × 10⁻⁷.
Equal frequencies give a static cross term. No detuning is inserted.
The nonlinear force, spatial overlap and lifetime must be derived. A linear
time-invariant lattice cannot generate frequency mixing by itself.

### A shared oxygen can attract or repel

For a stable harmonic displacement vector u, write the energy as
uᵀKu/2 − (f₁+f₂)ᵀu. Relax and subtract both independent self energies.
The induced cross energy is −f₁ᵀK⁻¹f₂. Opposite forces cost energy relative
to independent relaxation. Parallel forces gain energy. Remove translations
and treat unstable modes explicitly. The imaginary-frequency version uses
K + ξ²M in place of K. A negative cross term still competes with direct
repulsion and kinetic energy.

Use only the [illustrative YBCO geometry](../examples/cifs/03_YBa2Cu3O7_bilayer_cuprate.cif).
For equal radial forces on one midpoint oxygen displaced by height h from
the Cu plane, the bond-parallel force components oppose, and the vertical
components agree. With diagonal force constants, attraction requires

$$K_\parallel/K_\perp > (d/2h)^2.$$

Here h = 0.26864 Å. The required ratios are 50.55 along a and 52.42 along b.
Equal stiffness gives repulsion. These are geometric sign conditions for one
coordinate model. They are not measured stiffnesses, adjustable thresholds
or a conclusion about YBCO pairing. Collective modes, charge transfer and
nonradial forces can change the sign. The optical centers above cannot be
identified with these two local force constants.

## 4. Which phase carries charge?

A mechanical angle or phase of E and B is invariant under electromagnetic
gauge changes. Two neutral internal phases can have a cosine energy and a
positive curvature without coupling to magnetic flux. Even for two charged
amplitudes, a local product ψ₁*ψ₂ is neutral while ψ₁ψ₂ transforms with
twice the charge. A nonlocal comparison requires the corresponding gauge
link. This distinction survives time averaging and difference-frequency mixing.

### Counterexample with repulsion only

Put one up and one down electron on a periodic N-site polygon of bond length
a = 3.82 Å. Use t = ħ²/(2mₑa²), nonnegative discrete kinetic energy, bare
Coulomb repulsion at the chord distance, and exclude coincident sites. This
last projection prevents passing in one dimension. Let f = Φ/(h/e).
At total translation index m the relative coordinate d runs from 1 to N−1
on an open chain. Its diagonal is 4t + C sin(π/N)/[a sin(πd/N)].
Its hopping is −2t cos[π(m+2f)/N]. Reflection parity times (−1)^m
sets the exchange symmetry. Independent tests diagonalize the full complex
two-coordinate Hamiltonian in both spin sectors.

Advancing f by 1/2 relabels m by one and interchanges the spin minima.
The lower envelope has period h/(2e) when both sectors are accessible.
The fixed singlet energy generally has period h/e. For six sites the
singlet minimum rises from 2.2770 to 2.3849 eV at half flux while the
triplet takes its place. At zero flux mean separation grows from 7.13 Å
to 28.07 Å between 6 and 24 sites. Positive kinetic and interaction terms
exclude a state below the infinite separated threshold. The half period is
therefore insufficient evidence for binding in a mesoscopic ring. Finite
on-site passage or spin conservation can alter this example. See also
[flux periodicity in interacting rings](https://doi.org/10.1103/PhysRevB.45.5486).

## 5. A positive control with mobile pairs

A useful low-energy candidate is modulation of electron hopping by an ionic
displacement. This is known [bond electron–phonon physics](https://arxiv.org/abs/2203.07380).
It supplies a comparison for a future WvdM derivation. Assume ordinary
fermions, independent harmonic bond displacements u, stiffness K, and
a hopping derivative g = ∂t/∂u in a fixed orbital convention. Define

$$B_{ij}=\sum_\sigma(e^{i\phi_{ij}}c^\dagger_{j\sigma}c_{i\sigma}
+\mathrm{h.c.}),\qquad \phi_{ij}=-e\int_i^j A\cdot dl/\hbar.$$

In the fast-oscillator limit, eliminating the linear coupling −guB gives
the leading instantaneous operator −λB² with λ = g²/(2K), an **energy**.
This requires the oscillator quantum to exceed the relevant electronic
scales and a controlled expansion. No such hierarchy is assumed for cuprates.

Two successive forward hops of opposite spins give an on-site pair transfer
matrix element −2λ exp(2iφ). The doubled phase follows from two charged hops.
No identification with an internal optical angle was needed. Independently
squaring the one- and two-particle matrices on a ring gives the following
results with only the induced term retained and zero flux.

| State | Energy in units of λ |
|---|---:|
| One electron | −2 |
| Two separated electrons | −4 |
| Lowest state restricted to distinct sites | −6 |
| Mobile on-site pair at band minimum | −8 |

The on-site pair dispersion is −4λ−4λ cos(Kcm+2φ) for uniform link phase,
up to momentum sign convention. The distinct-site neighbor singlet is
bound yet immobile in this limit. These idealized energies set no scale
in eV. In particular, forbidding double occupancy **before** squaring
changes the result.

![Two ring controls with the same period](pairing_rings.png)

The left curve changes spin sector. The right curve follows a mobile bound
pair. The two vertical axes use different units. Regenerate the figure with
`python scripts/plot_pairing_channels.py` using Matplotlib.

### Exact dilute binding test including repulsion

Within this instantaneous model add bare nearest-neighbor hopping t ≥ 0,
on-site repulsion U and neighbor repulsion V, each specified independently.
For a zero-total-momentum singlet on an infinite chain subtract the common
−4λ shift. At separations zero and one the diagonal entries are U−4λ and
V−2λ. The first relative hop is −√8 t and all subsequent hops are −2t.
The continuum starts at −4t. Eliminating the semi-infinite tail at its edge
leaves the matrix

$$M=\begin{pmatrix}
U-4\lambda+4t & -\sqrt8\,t\\
-\sqrt8\,t & V-2\lambda+2t
\end{pmatrix}.$$

There is a level strictly below the continuum exactly when the smallest
eigenvalue is negative. At binding energy b > 0 the two diagonal entries
increase by b and [b + √(b(8t+b))]/2 respectively, so the lowest eigenvalue
increases monotonically. The first zero gives the deepest binding energy.
At t = 0 compare the two diagonal levels directly. The implementation
`chain_binding_ev` is checked against long-chain diagonalization. A zero
means no bound level in this specified sector. Missing material inputs
remain unavailable. Never infer a bulk transition from this two-body test.

## Next independent calculation

See the [oxygen bridge follow-up](BRIDGE_RESPONSE.md) for the quadratic channel, its isolated dimer bound and two exchange checks.

1. Resolve the signed charge and confinement conditions above. Derive the
   electronic current and a low-frequency force or hopping derivative from
   the same field solution. State which term changes relative to a conventional
   calculation. A common phase shift of physical fields alone carries no charge.
2. For an actual Cu–O–Cu unit, compute relaxed force constants and displacement
   derivatives in a consistent localized orbital basis. For equivalent endpoints
   a displacement odd under their interchange cannot change scalar hopping
   linearly at the symmetric configuration. Test this cancellation before
   assigning a coupling. Include site energies and charge transfer. Compare
   centered differences at shrinking displacements with matched orbital gauges.
3. Obtain screened repulsions without counting the retained lattice relaxation
   twice. For slow or shared modes retain frequency dependence and cross-bond
   terms. Check binding, mobility, pair symmetry and thermodynamic transverse
   response separately, including a normal Cu control. Compare isotope or
   pressure changes before inspecting transition temperatures.

Run from the repository root with the project environment.

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=. python scripts/check_pairing_channels.py > checks.json
python -m pytest -q tests/test_pairing_channels.py
```

See [implementation](../wvdm_sc/pairing_checks.py), [archived checks](../data/pairing_channels.json)
and the [gauge and stiffness conventions](FIELD_RESPONSE.md).
