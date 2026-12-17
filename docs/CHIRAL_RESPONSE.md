# Can an internal electromagnetic field generate spin exchange?

**A direction-dependent spectrum can be derived in a specific guided field model. The spin identification fails a rank test.** Opposite propagation changes the electric response. Flipping only the transverse polarization at fixed propagation leaves it unchanged. Even allowing any two orthogonal states in the ground space gives at most one spin axis at every frequency.

This is a constraint on one possible superconducting interaction. The [Williamson field proposal](https://quicycle.com/wp-content/uploads/2020/05/LmIOP3-copy.pdf), [Benn and Williamson on spin](https://quicycle.com/wp-content/uploads/2023/02/ThePhotonicTopologyofQuantumSpin_021223.pdf#page=16) and [Quicycle terminology](https://quicycle.com/glossary/) motivate testing propagation and polarization separately. They do not supply the full quantum charge operator used here. In particular, an antiperiodic phase alone gives neither fermion statistics nor a Kramers doublet.

## Separate a response from its change under reversal

WF01 takes a linear field equation with a fixed domain, background-independent coefficients, identical driving and unique incremental initial and boundary conditions. Subtract the two perturbed equations from their respective unperturbed equations. The increments are identical. Any linear readout therefore has zero background contrast. The common response can be nonzero. The same test in a quadratic oscillator model with dipole linear in mode amplitudes gives a commutator proportional to the identity by the canonical oscillator relations. A background-dependent coupling, nonlinear readout or a different domain could evade this test.

## A selection rule without the mode functions

WF02–05 take a fixed closed path X(θ), |X′| = R, length 2πR. Work in a positive-energy model with a complete discrete basis. Assume a positive particle measure F per radian, signed tangential number current J in m/s per radian and charge −e times each. Require these weak identities for every interval

    ∫ F dθ = I,       F ± J/c ≥ 0,       i[H,F]/ℏ + ∂θ J/R = 0.

The normalization integral covers the full path. Choose a ground vector g with ∫⟨J⟩ dθ = sc, s = ±1. Only this state must saturate the speed bound. Positivity makes every interval of F − sJ/c annihilate g. The transition amplitude to an eigenvector a then solves a first-order periodic equation. Up to a constant it is

    ⟨a|F(θ)|g⟩ ∝ exp(−iskθ),       k = (Eₐ−E₀)R/(ℏc).

A nonzero transition requires a nonnegative integer k. At k = 0 normalization leaves only g. For positive integer k let Bₖ = ∫exp(iskθ)F dθ. Then Bₖ†g = 0 and ηₖ = ‖Bₖg‖² ≤ 1 by Cauchy–Schwarz for the positive measure. If the interval operators commute, ηₖ = ⟨[Bₖ†,Bₖ]⟩ = 0. Fourier uniqueness leaves a uniform density acting on g. It has no electric dipole transitions.

Two stronger tests help distinguish the assumptions.

* **Near saturation, WF16.** Allow δ = 1 − s∫⟨J⟩ dθ/c. Write B₊ = Bₖ and B₋ = Bₖ†. The positive measure G = F − sJ/c has total operator at most 2I. Applying Cauchy–Schwarz to its Fourier coefficient on g bounds the squared norm by 2δ. Substitution of continuity gives

      Σₐ [1 ∓ (Eₐ−E₀)R/(kℏc)]² |⟨a|B±|g⟩|² ≤ 2δ.

  Thus the total reverse weight is at most 2δ. The forward weight below a fraction ρ < 1 of the selected energy is at most 2δ/(1−ρ)². This does not bound an inverse gap if excitations soften.

* **Sharp angular position, WF17.** Drop saturation altogether. If F is projection valued, 0 ≤ F(A) ± J(A)/c ≤ 2F(A) on each interval A implies J(A) is supported in F(A). Add the complement to obtain J(A) = F(A)J₀ with J₀ the total current. The angular Fourier operator Uₖ of F at integer k is unitary. Continuity gives

      Σₐ (Eₐ−E₀)|⟨a|Uₖ|g⟩|² = (kℏ/R) ⟨J₀⟩.

  The sum converges because J₀ is bounded. Both signs of k have nonnegative left sides. The mean current and all positive-gap weights must vanish. A nonlocal current, a signed density or projection to positive energies with unsharp position changes the premises.

For real X let Xₖ be the mean of X exp(−ikθ). At gap Dₖ = kℏc/R the electric transition Gram is Mᵢⱼ = e²ηₖ X*ₛₖ,ᵢ Xₛₖ,ⱼ. Let v be the imaginary parts in yz, zx, xy order. Then

    vₖ = e²ηₖ Re Xₛₖ × Im Xₛₖ,      Σₖ₊ k²|vₖ| ≤ e²R²/4.

Use |Re X × Im X| ≤ |X|²/2 and Parseval on X′. The sum covers positive k.

## An explicit electromagnetic construction

WF06–09 specialize to an ideal one-dimensional dispersionless guide. Impose an antiperiodic transverse field, a transported transverse frame and no further geometric phase. For n ≥ 0 take electric modes proportional to

    √Eₙ eλ exp[is(n+1/2)θ]/√(2π),      Eₙ = ℏc(n+1/2)/R.

Here eλ is one of two orthonormal transverse polarization vectors. The corresponding cB is s times the tangent crossed into the electric field. The radius follows by assigning E₀ = mₑc². Use the single-photon energy matrix u from equal parts electric and magnetic inner products and the Hermitian tangential Poynting matrix S. Following the energy normalization in [Terno](https://arxiv.org/abs/quant-ph/0209034) and [its later treatment](https://arxiv.org/abs/1308.0479), test F = H⁻¹ᐟ²uH⁻¹ᐟ² and J = H⁻¹ᐟ²SH⁻¹ᐟ². Assigning electric charge to this measure is an additional hypothesis. This is a one-photon mode calculation with an imposed guide. There is no classical intense background, self-confinement solution, nonlinear vacuum correction or external gauge completion.

The two directions have overlap factors (1+ss′)/2 for energy and c(s+s′)/2 for flux. Direct multiplication gives

    Fₘₙ = δₛₛ′ δλλ′ exp[is(n−m)θ]/(2π),       Jₘₙ = sc Fₘₙ.

Both positive measures and continuity follow. Within a direction, the raising Fourier operator acts as a unilateral shift, so ηₖ = 1. Its ground-state commutator is one. The code forms the two electromagnetic products first, using the angular mean instead of the integral. It verifies the bottom edge, independent of the spurious top edge in finite matrices.

For A = ∮ X × dX/2 the Fourier expansion gives A = −4π Σₖ₊ k Re Xₖ × Im Xₖ. Hence the physical current prescription and the dipole sum obey

    μcurrent = −esc A/(2πR),      Σₖ₊ Dₖvₖ/(eℏ) = μcurrent/2.

For a circle only k = 1 contributes, v₁ = −s(eR)² ẑ/4. With R = ℏ/(2mₑc) the gap is 1.022 MeV. The current gives only **half a Bohr magneton**. The area inequality |A| ≤ πR² follows from the preceding weighted sum. Changing the path at fixed length cannot repair this deficit. The dipole sum in a compressed Hilbert space cannot replace the full current.

## A doublet test independent of the chosen basis

WF15 and WF18 allow **any** isometry U from a two-state system into the four ground modes. At a complete excitation shell the symmetric part of the transition Gram is scalar in that space. Its antisymmetric part is vₖ times the same diagonal direction operator S = diag(+1,+1,−1,−1) at every k, with vₖ taken for forward motion. Subtract the trace of U†SU and write the remainder as b·σ. The spatial to spin tensor is then vₖ bᵀ. All linear combinations retain the same right factor, even for a nonplanar curve. Rank is at most one. The rotationally covariant form in [WE01](VIRTUAL_EXCHANGE.md) requires a multiple of the identity in three dimensions. The only common case is zero.

A second-order two-center spin tensor has the same outer-product restriction. More generally, all products of these fixed-center electric vertices preserve direction and polarization. The exact ground block can only depend on I and S at each center. A single projected bilinear with no local fields gives two doubly degenerate levels. A change of spin basis cannot select a unique singlet. The arbitrary projection tests an algebraic identification. A physical separation of the other two ground states would require extra dynamics. Dynamical orientations, charge transfer or independent noncommuting vertices would require a new calculation.

## Directional energy and mobile exchange

WF10–12 take parallel circles and a real static dipole tensor with planar block T. Put a = eR/2 and D = ℏc/R. Contracting the transition vectors −a(1,−is) gives second-order energy

    −a⁴ (‖T‖² − 2s₁s₂ det T)/(2D).

For the vacuum propagation hypothesis WE05, at imaginary energy z each diagonal polarizability is 2Da²/(D²+z²), and αxy = −αyx = 2sza²/(D²+z²). Write h = R/r, x = zr/(ℏc), p = 1+x+x², q = 2(1+x), K = 1/(4πε₀r³). With n the separation unit vector, the coefficient of s₁s₂ becomes

    j = 4a⁴K²h³/(πD) ∫₀∞ exp(−2x)x² p[nz² p − (1−nz²)q]/(1+h²x²)² dx.

For arbitrary shapes of the same length the antisymmetric response has magnitude at most 2za²/D². The propagator has principal factors p,p,−q. Its cofactor norm is bounded by p(p+q) times K² exp(−2x). Replace the rational polynomial factor in the integral by p(p+q) for an absolute bound. Numerical quadrature is checked using the exponential moments and 1−2y ≤ (1+y)⁻² ≤ 1 for y ≥ 0.

At 3.82 Å the [calculation](../evaluation/chiral_response.json) gives +1.18 × 10⁻²⁸ eV axially and −8.16 × 10⁻²⁹ eV in plane. The bound is 2.00 × 10⁻²⁸ eV rounded up. This applies only to this retarded electric dipole term. Magnetic moments, higher multipoles, overlap, low-lying modes outside the guide and the medium are excluded.

WF13–14 separately introduce mobile fermions, equivalent sites, hopping −t, onsite U > neighbor V and a diagonal j times the product of the two occupation differences. The antiparallel triplet has energy V−j and the parallel pair V+j. The singlet block has diagonal entries V−j and U with off-diagonal −2t. The remaining singlet has energy U. Therefore

    J = E(T₀) − E(S) = [√((U−V+j)²+16t²) − (U−V+j)]/2.

For t ≠ 0 the singlet is strictly lowest if J+2j > 0. For negative j this means 2t² > |j|(U−V+|j|). Differentiating J bounds the changes of both splittings by 2|j|. With the independent [FC16 energy scales](FOUR_OXYGEN.md) J(0) is 0.226 eV and the conditional directional correction is bounded by 4.00 × 10⁻²⁸ eV. The test builds all six occupation states separately. The large splitting requires externally supplied hopping and statistics. It supplies no derivation of d-wave preference or a bulk transition.

Reproduce with `wvdm-sc chiral-response --distance-a 3.82`. See [tests](../tests/test_chiral.py) for polarization, basis mixing, area, continuity, energy and occupation checks.
