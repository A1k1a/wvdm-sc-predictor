# Can a movable ring plane give a spin-flip interaction?

**Yes, if one adds a spinor orientation space.** A minimal four-state first excitation fixes the antisymmetric transition weight and gives a nonzero electric spin flip. The same construction fails its own angular momentum check if the circulating electromagnetic field must carry the entire spin. Its retarded vacuum electric interaction favors the axial zero-projection triplet. It cannot explain singlet selection in this form.

The [fixed-plane calculation](CHIRAL_RESPONSE.md) starts with normalized electromagnetic energy and flux in one ideal guide. For any choice of two states within its ground space the response has rank at most one in spin axes. Here the **orientation itself** is a coherent quantum variable, while the two centers remain stationary. This changes the Hilbert space. No lattice fit, measured spin-exchange constant or temperature input enters.

## What a rotating doublet would require

WR01–02 assume a ground doublet transforming by the fundamental representation of SU(2). Let n be the directed unit normal of a circular orbit with propagation along the corresponding positive tangent. For the orientation probability measure write M(n) dΩ/(4π). Positivity, normalization and covariance imply

    M(n) = I + η n·σ,       −1 ≤ η ≤ 1.

At the north pole invariance under rotations about z forces a diagonal matrix. Rotate it to n. Normalization fixes the identity coefficient and positivity bounds the other. We do not use η as a fitting parameter.

Take the radius R = ℏ/(2mₑc) and rest energy mₑc² as in WF06. In a fixed direction the tangential electromagnetic momentum density is the Poynting vector divided by c². The integrated angular momentum is R mₑc n = ℏn/2. The charge map in WF08 assigns magnetic moment −ecR n/2. The first moment of M is ησ/3 by spherical symmetry. In the doublet this gives

    P Lflow P = η ℏσ/6,      P μcurrent P = −η μB σ/6.

Even the extremal orientation carries **only one third** of the assigned doublet angular momentum. Mechanical support or extra fields could change the total. No such term is provided here. The assumed spinor action cannot be justified just by counting the guided energy flow.

## A constraint on the first excited space

WR03 and WR09 keep the first gap D = ℏc/R and assume all electric images from the ground states at each orientation lie in the complete shell at D with their inner products preserved. Set a = eR/2. Use the WF09 transition vector −a ε* in the oriented plane, where

    εᵢ εⱼ* = δᵢⱼ − nᵢ nⱼ − i εᵢⱼₖ nₖ.

The last ε with three indices is the alternating tensor. Integrating against M gives the six-dimensional transition Gram

    P dᵢ Q dⱼ P = u δᵢⱼ I + i v εᵢⱼₖ σₖ,
    u = 2a²/3,          v = −η a²/3.

As in [WE01](VIRTUAL_EXCHANGE.md), write the block matrix as (u−v)I + v[σᵢσⱼ]. The bracket squares to three times itself and has trace six. The eigenvalues are u+2v twice and u−v four times. The last four are strictly positive. **A four-dimensional excited space forces η = 1 and v/u = −1/2.** Conversely, extra states or redistribution among gaps remove this inference. Multiplicity and the preservation of the full electric images are physical assumptions.

## Explicit realization and its price

WR04–05 give a construction in the spirit of [spin coherent states](https://arxiv.org/pdf/1611.03377#page=6). Here are all the functions needed to verify it. Use a unit spinor z = (√(1−t), exp(iφ)√t) with t uniform on [0,1] and φ uniform on [0,2π). The directed normal is z†σz. Attach a copy of the forward WF06 modes to each n. Restrict the orientation functions at mode l to the degree N = 2l+1 polynomials

    √((N+1) binomial(N,b)) (z₀*)^(N−b) (z₁*)^b,     0 ≤ b ≤ N.

Integrating the phase leaves only equal powers. Repeated integration by parts gives the squared monomial norm 1/[(N+1) binomial(N,b)]. The two ground functions give M = 2zz†, so η = 1. The first shell has four functions. Under a spinor rotation U the inverse pullback of the two ground functions acts by U. The choice of odd degrees, coherent rotations and absence of a separate rotational energy are added assumptions.

Choose the transverse vector

    ε = zᵀ iσ_y σ z = (z₀²−z₁², i(z₀²+z₁²), −2z₀z₁).

Direct multiplication checks the dyad above. The identity Uᵀ iσ_y U = iσ_y makes ε transform as a vector. Multiplication by ε* maps degree one exactly to degree three. A change z → exp(iχ)z changes the transverse frame. The phases cancel in the transition integral. Positive energy, normalization and continuity of the compressed measure survive since each retained subspace has a fixed mode energy. However, within the ground states the commutator of dᵢ and dⱼ is −2ia² εᵢⱼₖσₖ/3. A theory requiring commuting positions must supply other contributions whose signed weights cancel this one.

## Spin exchange and a more general sign result

WR06–08 use the [WE05](VIRTUAL_EXCHANGE.md) electric interaction between identical centers. With the separation along z, write the spin part as

    A(σ₁ₓσ₂ₓ + σ₁ᵧσ₂ᵧ) + B σ₁_zσ₂_z.

Each antisymmetric vertex is one third of its corresponding directed circle value. Thus A and B are the transverse and axial coefficients of WF10 or WF11 divided by nine. The flip matrix element is 2A. Relative to the singlet, the axial m = 0 triplet has energy 4A and the parallel states have energy 2(A+B).

There is a stronger sign constraint on the **isotropic component** (2A+B)/3. Let z now denote imaginary frequency in energy units and let

    b(z) = 2 Σₖ z vₖ/(Dₖ² + z²),       f(z) = [b(z)/z]².

Suppose f is bounded, nonnegative, nonincreasing and positive on a set of positive measure. This includes same-sign weights. It also includes the ordered, balanced two-sign spectra of WE09 since each difference of reciprocal denominators is a positive constant divided by two increasing factors after choosing the overall sign. With x = zr/(ℏc), p = 1+x+x² and q = 2(1+x), the trace 2A+B has the sign of

    ∫₀∞ x² exp(−2x) p(p−2q) f(ℏcx/r) dx.

The factor p−2q = x²−3x−3 changes sign once, from negative to positive. Replacing f by its value at the root increases the integral or leaves it unchanged. The remaining polynomial integral is exactly −39/8 by exponential moments. If f vanishes at the root its positive support still lies in the negative region. Thus **2A+B < 0**. Also A < 0 from the negative transverse cofactor. Arbitrarily alternating weights and material propagators require separate tests.

At 3.82 Å, the [retarded calculation](../evaluation/orientation_exchange.json) gives a flip of −1.81 × 10⁻²⁹ eV and a zero-projection triplet below the singlet by 3.63 × 10⁻²⁹ eV. The two parallel triplets lie above the singlet by 8.03 × 10⁻³⁰ eV. A negative trace does not put every triplet below the singlet. The instantaneous calculation gives the wrong ordering for the parallel pair at this separation. These results exclude magnetic terms, material response and motion of the centers. No conversion of this energy to a material temperature is justified.

Run `wvdm-sc orientation-exchange --distance-a 3.82`. The [implementation](../wvdm_sc/orientation.py) constructs the three 4 × 2 transitions by spherical quadrature at two resolutions and forms the 16 × 4 pair transition independently of the spin formula. The [tests](../tests/test_orientation.py) check the Gram spectrum, frame invariance, static elimination and retarded signs.
