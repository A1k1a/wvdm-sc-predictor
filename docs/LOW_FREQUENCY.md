# What can drive a WvdM electron at a lattice frequency?

There are three separate questions. Can a conserved external lattice current
excite the extra scalar field? If a core supplies an oscillating boundary
field, how does it propagate across one bond? What fixes that boundary
amplitude? The first two admit conditional calculations. The last still
needs a model of the core.

## A conserved drive in the linear theory

Use the electric scalar subset of
[Williamson, Eq. 8 and §7](https://quicycle.com/wp-content/uploads/2020/05/LmIOP3-copy.pdf)
with the [previous normalization](PAIRING_CHANNELS.md). Write
E = √ε₀ E_SI, B = B_SI/√μ₀ and ∂₀ = ∂/(c∂t).
As an explicit test assumption, add ordinary Maxwell sources to Gauss and
Ampère only. With R = ρ_ext/√ε₀ and J = j_ext/(c√ε₀),

$$
\nabla\cdot E=R-\partial_0P,\qquad
\partial_0E=\nabla\times B-\nabla P-J,\qquad
\partial_0 B=-\nabla\times E.
$$

Taking the divergence gives the driven scalar equation

$$
(\partial_0^2-\nabla^2)P=\partial_0R+\nabla\cdot J.
$$

A moving ion changes charge density and carries current. Keeping only the
density variation creates a spurious drive. For a conserved source, zero
incoming and initial scalar field, and no internal boundary, the retarded
solution is exactly **δP = 0** at every frequency. An existing homogeneous
solution superposes unchanged. Linearity cannot mix a fast internal carrier
down to the lattice frequency. Ordinary electromagnetic fields still respond.
This conclusion tests the specified coupling and domain. The 1997 toroidal
picture alone does not prescribe this driven equation.

The effective Maxwell sources are ρ_P = −√ε₀ ∂₀P and
j_P = c√ε₀ ∇P. Their continuity equation follows in the homogeneous exterior.
The energy density (E²+B²+P²)/2 has flux c(E×B+PE) there, by direct contraction
of the equations. A nonzero static Coulomb integration constant can be
supported by an excluded charged core. The exterior leaves its sign,
magnitude and stability undetermined.

## If an internal boundary is allowed

Excise a sphere of radius a. Prescribe the radial field of a single angular
multipole there. Take the outgoing longitudinal branch in vacuum with
exp(−iωt), k = ω/c > 0, B = 0 and E = ∇P/(ik).
For angular dependence Yℓm the exterior radial scalar is proportional to
the outgoing spherical Hankel function hℓ⁽¹⁾(kr). Differentiating for ℓ = 0,1
gives the exact radial transfer between a and r ≥ a,

$$
\frac{E_{r,\ell m}(r)}{E_{r,\ell m}(a)}
=\left(\frac{a}{r}\right)^{\ell+2}\frac{D_\ell(kr)}{D_\ell(ka)},
\qquad
D_0(x)=e^{ix}(1-ix),\quad D_1(x)=e^{ix}(1-ix-x^2/2).
$$

The static limit follows continuously for prescribed radial E. The scalar
amplitude itself scales with k in the near zone. Relative to static transfer
the leading corrections are k²(r²−a²)/2 for the monopole and
−ik³(r³−a³)/6 for the radial dipole. These are longitudinal vacuum
solutions. Transverse Maxwell radiation and a crystal dielectric require
different Green functions. Angular averages of a dipole carry zero net flux.

For an oscillating monopole let Qₐ be the **peak complex** ordinary Gauss
flux charge at a. With P = A exp(ikr)/r, the radial derivative fixes
|A|² = k²|Qₐ|²/[16π²ε₀(1+k²a²)]. Integrating the cycle average of cPE gives

$$
\langle W_{\rm out}\rangle =
\frac{\omega^2 |Q_a|^2}{8\pi\epsilon_0 c(1+k^2a^2)}.
$$

An isolated fixed-charge particle cannot simply modulate its net charge.
Such a monopole requires compensating current and supplied power. A
permanently outgoing harmonic wave also has infinite total energy on
unbounded space. This is a driven transfer calculation with a radiation
condition. It supplies no localized stationary electron solution.

## Numerical scale and the missing matching condition

Use a = ℏ/(2mₑc) = 193 fm only as an illustrative matching surface, and
r = 1.91 Å from the tetragonal Cu–O geometry. The mass is independently
known. No claim about a measured electron radius is involved. At 32 meV,
a reference oxygen energy from [Wagner and Abbamonte](https://arxiv.org/pdf/1402.4680v2),
kr is about 3.10 × 10⁻⁵. The monopole transfer differs from its static
value by about 4.80 × 10⁻¹⁰ and the radial dipole by 4.95 × 10⁻¹⁵ in
complex magnitude of the **difference**. The latter is mostly phase.
These small numbers constrain propagation only. A large static boundary
response would still propagate almost quasistatically. The
[archive](../data/lco_response.json) also evaluates 64 and 160 meV as
comparison scales. To avoid cancellation the [code](../wvdm_sc/scalar_response.py)
integrates D′ between ka and kr. Tests compare with independent Hankel derivatives.

For a charge-preserving deformation, work in the center-of-mass frame.
Uniform translation of a charge already gives a lab dipole QδR. Subtract
this motion before defining an internal polarizability. A possible matching
calculation, conditional on a stable core with quadratic energy Hessian K,
inertia M and dipole derivative vector d, would give

$$
\alpha_{\rm int}(\omega)=
d^T[K-(\omega+i0^+)^2M]^{-1}d.
$$

This follows by solving Mq̈+Kq=dF for internal coordinates q with coupling
−F dᵀq, after removing translation and other zero modes. A circulating
background can require velocity-dependent terms and radiation reaction.
Neither K, M nor d has been derived here. The loop radius alone fixes none
of them. Matching also needs normal flux, tangential fields, conserved
current and stress at the core. A polarizability pole or a new coupling
cannot be inserted by choosing an oscillator frequency.

## A direct comparison with the oxygen scan

In the [cluster control](LCO_BRIDGE.md) a uniform physical electric field
F along z contributes +eFz to an electron Hamiltonian. At fixed orbitals
and density, in eV and V/Å, δt = −F z_LR with t = −H_LR. Mirror symmetry
makes z_LR odd in bridge displacement u. It allows a mixed uF term even
when the zero-field linear hopping derivative vanishes. For sinusoidal
drives at the same frequency its cycle mean is

$$
\overline{\delta t}=-\tfrac12 z'_{LR}(0)
\operatorname{Re}(u_\omega F_\omega^*).
$$

This ordinary matrix element is an explicit background for any proposed
rectification. A nonuniform core field needs the full spatial matrix
element, with a consistent electromagnetic gauge and current coupling.
A material comparison also requires orbital relaxation, screening and
phase information. The homogeneous conserved-drive test predicts zero
additional scalar excitation under its assumptions. The more general
core contribution remains unknown and is stored as null.
