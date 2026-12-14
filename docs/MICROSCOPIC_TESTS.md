# Can a double-loop electron predict a material energy?

Two routes are implemented in [microscopic.py](../wvdm_sc/microscopic.py).
Neither reads transition labels or fits parameters. The results are conditional
on the equations below. A missing material transition is recorded as null.
No material temperature follows from these tests.

## 1. What the single electron fixes

Use the leading double loop of [Williamson and van der Mark (1997)](https://www.thesimpleuniverse.com/Articles/article-1997IsTheElectronAPhotonWithToroidalTopology.pdf).
With measured electron mass as input, the internal wavelength is h/(mc),
the loop radius R is ħ/(2mc) = 193.08 fm and Rmc = ħ/2 by construction.
R describes the path in this picture. It cannot be interpreted as a measured
charge radius. Their field estimate (Eq. 5) gives |q|/e = 0.9103 and hence
α = 0.006047 versus 0.007297 observed. Further calculations use the observed
charge and mass explicitly.

There is a useful conditional stability test. Suppose the allowed fields
admit the dilation F_s(x,t) = F(x/s,t/s)/s² and energy and momentum densities
are quadratic in the fields. Electric flux and integrated angular momentum
are invariant, while U_s = U/s. Doubling the size halves the energy. Under
these hypotheses topology, flux and spin alone cannot select a finite minimum.
A self-confined solution must explain which constraint or dynamics invalidates
that variation. Ordinary globally regular source-free Maxwell fields also have
zero net closed electric flux. Specify sources, topology and boundary conditions
before computing a core. This argument has limited scope for generalized theories.
See [Williamson's later discussion of field minimization](https://quicycle.com/wp-content/uploads/2020/05/957015-copy.pdf).

## 2. Fermi energy as an output

Assume the localized object has rest energy E₀ = ħc/(2R), transforms as a
massive particle and has translational momentum ħk. The boost gives

$$T(k)=E_0[\sqrt{1+(2Rk)^2}-1].$$

The internal wavelength and the translational wavelength are distinct.
For an independent, homogeneous, isotropic 3D gas at zero temperature, assume
one particle per spin orbital and two spin states. Counting periodic modes gives

$$n=2\frac{4\pi k_F^3}{3(2\pi)^3},\qquad
E_F=T((3\pi^2n)^{1/3}).$$

This is energy above the free band bottom. Substituting R recovers the usual
relativistic free gas identically. At small kR the result is ħ²k²/(2m).
No distinct material correction follows from rewriting the mass as a radius.
Without exclusion, independent objects could all occupy k = 0 at the same
density. [Williamson's overlap argument](https://quicycle.com/wp-content/uploads/2020/05/mendel_JGW-copy.pdf)
motivates investigating exclusion. A finite energy penalty for identical
overlapping fields still requires a derivation of exchange and state counting.

**Cu check.** The example FCC cell and one itinerant electron per atom give
n = 0.084671 Å⁻³, kF = 1.35848 Å⁻¹ and 7.031112 eV. The nonrelativistic
answer differs by only 0.0484 meV. Independently enumerate integer momenta
in periodic cubes. At each volume compute E(N+1)−E(N) and E(N)−E(N−1),
subtracting rest energy per particle. Both coincide for these open shells.

| N | 32 | 256 | 2048 | 16384 | 131072 |
|---|---:|---:|---:|---:|---:|
| Addition (eV) | 5.755 | 7.194 | 7.194 | 6.969 | 7.036 |

This tests state counting. The valence and lack of a crystal potential are assumptions.

**FeSe test.** Use only measured oscillation frequency F as input for each
orbit. For a circular section k² = 2eF/ħ. The bare dispersion predicts the
cyclotron mass magnitude ħ²|∂A/∂E|/(2π) = m + T/c², essentially m for all
four orbits. Compare against [Terashima et al., Table I](https://arxiv.org/abs/1405.7749)
for field parallel to c.

| Orbit | F (T) | Bare depth (meV) | Reported depth (meV) | Measured mass / m |
|---|---:|---:|---:|---:|
| α | 60 | 6.95 | 3.6 | 1.9 ± 0.2 |
| β | 200 | 23.15 | 5.4 | 4.3 ± 0.1 |
| γ | 570 | 65.99 | 9.1 | 7.2 ± 0.2 |
| δ | 680 | 78.72 | 18 | 4.2 ± 0.2 |

The masses reject this bare dispersion for these orbits. The published depths
use masses and a parabolic approximation, so counting them again would duplicate
evidence. Pocket depths refer to individual band edges. A common equilibrium
chemical potential can coexist with different depths. No measured mass was
inserted to repair the test. These data do not isolate a unique missing mechanism.

### What a crystal calculation must predict

For a smoothly tracked extremal orbit shrinking monotonically to zero area at
a band edge, the Onsager relation and the cyclotron mass definition imply

$$|E_F-E_{edge}|=\int_0^{F_*}\frac{e\hbar}{|m_c(F)|}\,dF.$$

Here F labels orbit area as energy varies at fixed Hamiltonian. Sweeping the
laboratory magnetic field does not by itself supply that function. A single
measured frequency and mass constrain only the endpoint area and slope.
Replacing the entire integrand by its endpoint gives the parabolic estimate.
For example, multiplying the inverse mass by
$1+b(1-F/F_*)$ preserves the endpoint but changes the integral by a factor
$1+b/2$ for any $b>-1$. This mathematical counterexample introduces no
parameter into the predictor. A periodic field calculation can be tested
against the endpoint slope even before it reproduces the full depth.

## 3. Direct energy without a supplied Fermi energy

Take the leading vacuum monopole and classical magnetic dipoles of magnitude
μB. Even independently choosing the most attractive orientation at every
separation gives

$$V_{min}=\frac{e^2}{4\pi\epsilon_0 r}-\frac{2\mu_0\mu_B^2}{4\pi r^3},
\qquad |V_m|/V_e=2(R/r)^2.$$

At the example YBCO a spacing (3.82 Å), repulsion is 3.770 eV and attraction
at most 1.926 μeV. The b spacing gives a similar ratio. Only lengths come
from the example crystal. The calculation omits ions, dynamic screening,
exchange forces, internal field deformation and higher multipoles.

As a deliberately favorable control, solve the relative motion of two mobile
charges at total momentum zero on a periodic auxiliary cube with spacing a.
Use minimum-image r, omit coincidence where the expansion fails, and take the
finite-difference kinetic energy with t = ħ²/(2ma²). The relative operator
has diagonal 12t + V and hopping −2t along each axis. Its projected kinetic
quadratic form is nonnegative. V is positive everywhere retained, so **no
state below the infinite free threshold** exists for this operator. This
proof does not depend on the grid sizes below. It leaves core binding and
medium-induced pairing open.

| Sites per side | Lowest energy above threshold (eV) | Mean separation (Å) |
|---:|---:|---:|
| 6 | 1.181 | 14.22 |
| 10 | 0.688 | 24.14 |
| 14 | 0.477 | 34.63 |
| 18 | 0.362 | 45.45 |
| 24 | 0.264 | 62.04 |

Residual norms are below 3 × 10⁻¹⁵ eV in the archived run. This checks the
eigensolver at fixed spacing. It gives no continuum core extrapolation.

Impose the same electron phase h per x hop on each particle. In the fixed
total momentum sector the two paths give −2t cos(h) for relative x hopping.
Evenness is imposed analytically. Evaluate h = 0.01, 0.005 and 0.0025 radians.
At the smallest step the positive curvature per x link falls from 0.00464 to
0.0000749 eV as the two particles are diluted. This is a counterexample to
identifying positive charge curvature alone with superconductivity. See
[Scalapino, White and Zhang](https://doi.org/10.1103/PhysRevLett.68.2830).

## 4. Independent phase-ordering check

The archived calculation used the isotropic classical cubic XY model with periodic boundaries. J sets
the energy unit. No quantity from section 3 enters J. It used parallel tempering
with four seeds per size, 500 equilibration and 1200 measurement sweeps.
The table reports interpolated crossings of the mean LΥ/(kBT) curves in kBT/J.

| Sizes | Crossings |
|---|---|
| 6, 8 | 2.220 |
| 8, 12 | 2.199 |
| 12, 16 | 2.211, 2.342, 2.389 |

The cluster near 2.20 is consistent with the [3D XY reference](https://arxiv.org/abs/cond-mat/9305020).
Small helicities at high temperature give ambiguous crossings. Keep every
root and inspect independent runs. No precision estimate or unique transition
is claimed. Longer chains, autocorrelation checks and size scaling are needed.

## What would advance the calculation?

Specify a conserved field energy, admissible sources, exchange law and
electron–ion boundary conditions. First verify a stable single object and
compute its translation in a periodic potential. Predict orbit areas and
their energy derivatives before comparing to FeSe. At fixed ionic environment
compute relaxed many-body energies E(N), E(N±1), with a common energy reference
and controlled electrostatic finite-size corrections. This yields chemical
potentials directly. Separately compare paired and separated configurations
at fixed charge, then test flux periodicity and transverse response as in
[field response](FIELD_RESPONSE.md). A material phase action and its energy
scale remain undetermined. No empirical coefficient closes this gap.

## Reproduce from the repository root

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=. python scripts/run_microscopic_checks.py > micro.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=. python scripts/check_xy_limit.py > xy.json
python -m pytest -q tests/test_microscopic.py
```

Compare with [microscopic results and input hashes](../data/microscopic_checks.json)
and [archived XY curves](../data/xy_limit_control.json). The current NumPy
sampler uses full-circle proposals and alternating replica swaps each sweep.
Its trajectories differ from the archived run. The tests independently
recompute crossings from those archived curves. Check mixing and convergence
again before comparing new estimates.
