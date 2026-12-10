# From a localized electron to a periodic crystal

The [previous calculation](MICROSCOPIC_TESTS.md) recovered a free dispersion
conditional on a massive boost and exclusion. Here we test what adding a
periodic potential can explain. No transition labels or fitted potentials enter.

## A necessary confinement condition

Assume a localized periodic object at rest, a conserved total stress-energy
tensor, and vanishing surface terms at infinity and any internal boundaries.
Multiply momentum conservation by position, integrate and average over a
cycle. In units c = 1 the derivative of ∫xᵢT⁰ʲ vanishes on average, so
∫⟨Tⁱʲ⟩ vanishes for each spatial component. Ordinary Maxwell stress-energy
is traceless in spacetime, so the spatial trace integrates to the positive
field energy U. A nonzero isolated periodic object needs a compensating
integrated spatial trace −U, a boundary contribution or a change in these
hypotheses. Merely bending a ray into a loop leaves this condition unexplained.
This supplements the dilation test and applies even at fixed size. A generalized
field theory must supply its own conserved tensor and boundary terms.
See the [original model](https://www.thesimpleuniverse.com/Articles/article-1997IsTheElectronAPhotonWithToroidalTopology.pdf)
and [later field proposal](https://quicycle.com/wp-content/uploads/2020/05/957015-copy.pdf).
No self-consistent localized field solution is assumed to have been demonstrated.

## Conditional crystal calculation

Use the example Cu FCC cell (a = 3.615 Å), one mobile electron and a residual
+e ion per site. Take the free boosted dispersion T from the previous test.
Use conventional Bloch waves, two spin states, zero temperature and a static
external potential. In a plane-wave basis

$$H_{GG'}(k)=T(|k+G|)\delta_{GG'}+V_{G-G'},\qquad
V_Q=-\frac{4\pi C n F(Q)}{Q^2+q_{TF}^2},\quad
q_{TF}^2=\frac{4(3\pi^2 n)^{1/3}}{\pi a_0}.$$

Here C = e²/(4πε₀), n = 4/a³ and a₀ is the Bohr radius. Set the cell
average to zero by neutrality and energy convention. This is a deliberately
simple Thomas–Fermi screening approximation from free-gas compressibility.
Extrapolating long-wavelength screening to reciprocal lattice vectors is
uncontrolled. The free density sets a screening wave number. The occupied
energy is obtained by filling the computed levels. There is no supplied
material Fermi energy. Core scattering, d orbitals, nonlocal screening,
exchange and self-consistent changes of density are missing.

Keep zero, one ({111}) or two (+{200}) Fourier stars explicitly. This changes
the physical potential. It is separate from increasing plane-wave resolution.
For point coupling F = 1 the two amplitudes are −1.24246 and −0.99798 eV.
No choice was optimized against experiment. These few stars do not establish
convergence to an all-electron Cu Hamiltonian.

The conventional cubic reciprocal cell folds four FCC sectors, distinguished
by the parity differences of the three reciprocal indices. Count two occupied
spin-degenerate levels per conventional cell on average across all sectors.
Use symmetry-weighted midpoint grids. Archived occupied and empty energies
are discrete order statistics. Their separation gives no continuum error bar.
At Γ evaluate ħ² divided by the band curvature along x. Freeze the plane-wave
set there while differentiating to prevent cutoff jumps. Cubic symmetry makes
the Γ tensor isotropic. This local curvature differs from an orbit mass at
the Fermi surface. L denotes (½,½,½) in units 2π/a.

| Potential | Γ mass / m | L splitting (eV) | Filled depth from Γ (eV) | L bottom from Γ (eV) |
|---|---:|---:|---:|---:|
| Free | 1.00000 | 0 | 7.027 | 8.632 |
| {111} | 1.01427 | 2.521 | 6.800 | 7.407 |
| Both | 1.02638 | 3.207 | 6.606 | 7.050 |

Table uses cutoff 4 in reciprocal units, curvature step 0.005 and a 48³
grid. Cutoffs 3, 4, 5 and three steps are archived. For both stars the two
largest cutoffs agree in mass within 0.000002. Depth moves from 6.597 to
6.606 eV between grids 32 and 48. The free continuum answer is 7.031 eV.
The dominant uncertainty is the physical potential.

**Independent failure.** Both samplings of the full hexagonal (111) face
(127 and 469 points before symmetry reduction) place its minimum at L.
Even with two stars it lies about 0.44 eV above filling. There is no neck
in this sampled model. [Copper oscillations](https://doi.org/10.1103/PhysRev.161.556)
resolve a neck along ⟨111⟩. A finite grid alone cannot exclude an arbitrarily
narrow feature between points. The result motivates treating core and d states
before attempting FeSe, pairing or a material transition.

## A falsifiable extra assumption about the loop

As a stress test only, put an **additional static charge distribution** on a
thin shell of radius R = ħ/(2mc). This also gives the orientationally averaged
form factor of a uniformly charged circular path. It does not follow from
the WvdM internal photon trajectory. Apply F = sin(QR)/(QR) once to the
electron coupling, holding the screened ionic source fixed.

The two-star L splitting changes by −23.8 μeV. The paired grid depth changes
by about +7 μeV, below the absolute grid drift. A stronger bound follows
without resolving a tiny filling shift. The absolute row sum of the
perturbation is at most 8|ΔV₁₁₁| + 6|ΔV₂₀₀| < 0.101 meV. Every ordered
eigenvalue at fixed k changes by at most that amount, and a difference of
two levels by at most twice that. This static shell cannot close the neck
discrepancy in the two-star model.

**Atomic cross-check.** In ordinary hydrogen the same extra static form factor
softens the electron–proton Coulomb interaction. At leading order it adds
(2π/3) C R² δ³(r). The nonrelativistic 2P contact vanishes. For 2S use
|ψ(0)|² = 1/(8π aᵣ³) with the reduced-mass Bohr radius. The additional
2S−2P splitting is about **+7.29 GHz**. It would contribute R² to the apparent
proton mean-square radius under the usual extraction. Compare the
[electronic hydrogen radius](https://pubmed.ncbi.nlm.nih.gov/31488684/)
of 0.833 ± 0.010 fm and the independent
[muonic hydrogen measurement](https://pubmed.ncbi.nlm.nih.gov/23349284/).
An extra 193 fm static radius is incompatible with that comparison if the
other interactions stay unchanged. Standard relativistic and radiative terms
are already in the spectroscopy analysis. Do not add them twice or identify
a kinematic path radius with a new observable charge radius.

## Next discriminating calculation

Derive the conserved charge and current response of a localized solution,
including its low-Q slope, frequency dependence and spin response. Match
ordinary atomic observables before inserting any new term into a separately
validated crystal Hamiltonian. Compare identical ionic inputs with and without
that term. Require the Cu neck and independent orbit masses before using
a computed density response in a pairing calculation.

Run from the repository root with the project dependencies installed.

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=. python scripts/check_periodic.py > periodic.json
python -m pytest -q tests/test_periodic_and_helium.py
```

See the [solver](../wvdm_sc/periodic.py) and [archived results](../data/periodic_control.json).

## Follow-up on the missing Cu neck

We varied two assumptions independently. First, replace the constant
Thomas–Fermi response with the static wave-vector dependence of a 3D
nonrelativistic free gas at zero temperature
([Lindhard](https://gymarkiv.sdu.dk/MFM/kdvs/mfm%2020-29/mfm-28-8.pdf)).
In the denominator above replace qTF² by qTF² times

$$f(x)=\frac12+\frac{1-x^2}{4x}\ln\left|\frac{1+x}{1-x}\right|,
\qquad x=Q/(2k_F).$$

The limits are f(0) = 1 and f(1) = 1/2. The density of one mobile electron
per atom fixes kF. Second, compare the two original stars to retaining
every allowed momentum transfer within each finite plane-wave basis.
Keep point coupling, ionic charge, filling, dispersion and cell unchanged.
The response remains an external free-gas approximation. It does not update
self-consistently with the occupied Bloch states. Neither modification is
specific to WvdM. Copper is a normal-state test before studying pairing.

At the same cutoff 4 and 32³ mesh the results are

| Response | Transfers | Γ mass / m | Depth (eV) | E(L) − μ (eV) |
|---|---|---:|---:|---:|
| Thomas–Fermi | Two stars | 1.0264 | 6.597 | +0.4530 |
| Thomas–Fermi | All in basis | 1.0450 | 6.325 | +0.2574 |
| Lindhard | Two stars | 1.0417 | 6.380 | +0.2674 |
| Lindhard | All in basis | 1.0751 | 5.911 | +0.0860 |

Each row uses its own filled chemical potential μ. The last column compares
the bottom at L with that chemical potential. In all 30 runs the minimum
sampled (111) face energy occurs at L above μ. The measured Cu neck
therefore remains missing. The all-transfer Lindhard separation is +0.0662 eV
at cutoff 5 with 32³ filling and +0.0668 eV at cutoff 6 with 24³ filling.
These two settings change both resolution parameters. Their agreement alone
cannot establish convergence. At fixed 12³ filling, increasing the cutoff
from 6 to 8 changes the separation from +0.0889 to +0.0771 eV. At fixed
cutoff 4, changing the mesh from 12³ to 32³ changes it by −0.0193 eV.
No strict continuum bound follows from these scans.

The improvement cannot identify a pairing mechanism. It shows that ordinary
screening and omitted reciprocal components both matter on the scale of the
earlier discrepancy. Keep the remaining mismatch visible. Next compare with
an independently specified Cu core and explicit 3d states, checking the
neck area and orbit mass without tuning to either. Do not transfer this
monovalent potential to multiband superconductors as a material input.

[Implementation](../wvdm_sc/dielectric_screening.py) and
[all numerical results](../data/cu_screening.json) are available.

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=. python scripts/check_cu_screening.py > cu.json
python -m pytest -q tests/test_cu_screening.py
```

See the [nuclear size bound and knot test](PARTICLE_SCALES.md) for the scale of direct nuclear corrections in this basis.

The [self-consistent Cu 3d PAW follow-up](CU_PAW.md) recovers the neck and tests its area against oscillation data.
