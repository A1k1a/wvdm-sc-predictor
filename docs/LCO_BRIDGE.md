# Oxygen displacement and Cu–Cu hopping in tetragonal La₂CuO₄ geometry

We independently evaluated the change in a local Cu–Cu matrix element as a
single bridge oxygen moves perpendicular to the plane. Crystal coordinates
come from Table 1 of the tetragonal phonon calculation by Jabusch, Dayal
and Kemper. Their cell has a = 3.82 Å, c = 13.22 Å, apical O at z/c = 0.186
and La at 0.361. The calculation holds all other ions fixed. Taking this
high-symmetry reference and local antiparallel spins defines a computational
control. Low-temperature octahedral tilts and collective phonon eigenvectors
require separate structures. [Structure source](https://arxiv.org/abs/2010.10553)

## Electronic calculation

The inner bridge contains two Cu and one O. In the larger quantum region,
four La neighbors sit at (0, ±a/2, ±0.139c) relative to the bridge. Remaining
ions carry formal charges Cu²⁺, La³⁺ and O²⁻. The embedding is a finite sum
of neutral formula units. Each unit assigns half the charge of each shared
planar oxygen to each adjacent Cu. The region grows symmetrically about the
Cu pair. The quantum regions have formal charges +2 and +14, respectively.
Their surrounding point charges make the total charge zero. Electrostatic
point centers omit finite ion cores, exchange and polarization. Promoting the
nearest La ions to the quantum region tests the combined effect of those
approximations.

PySCF solves unrestricted Hartree–Fock at fixed nuclei using Gaussian
orbitals and density fitting with the def2-universal-jkfit auxiliary basis.
Cu and O have all-electron bases. Each quantum La uses the def2 effective
core potential and an eight-electron La³⁺ initial density. The Cu guess removes
one electron from each Cu⁺ closed shell in a projected 3d orbital. Opposite
spins occupy neighboring sites. The resulting determinant has broken spin
symmetry. Its energy includes the quantum nuclei and interactions with the
fixed embedding. Embedding self-energy is constant during each scan.
Only energy differences within a scan enter the force constants.
[PySCF embedding implementation](https://pyscf.org/user/qmmm.html)

For each self-consistent density, diagonalize the spin-density difference
in the symmetric Löwdin basis. Its largest positive and negative eigenvectors
define the two local orbitals. Anchor their signs to the first Cu
dₓ²₋ᵧ² basis function on the corresponding site. Archive the two dominant and
next spin eigenvalues, Cu and bridge populations, ⟨S²⟩, and both projected
spin Fock matrices. In this convention

$$
t=-\tfrac12\langle L|(F_\uparrow+F_\downarrow)|R\rangle .
$$

The number depends on the orbital definition and mean-field approximation.
A periodic correlated Wannier Hamiltonian may give a different response.
The ionic configuration and independently specified basis sets supply all
electronic inputs. No transition temperature, experimental hopping, fitted
Hubbard U or supplied Fermi energy enters.

## Displacement and field checks

The five signed displacements are −0.08, −0.04, 0, +0.04 and +0.08 Å.
Independent electronic solutions at each point give central differences
at two resolutions. Write h = ∂²t/∂u² and K = ∂²E/∂u². K describes a
clamped local coordinate on the computed electronic surface. A phonon
dispersion or a relaxed bare spring for a pairing Hamiltonian needs further
inputs. At a symmetric bridge, the electronic energy and hopping are even
in u. The position matrix element z_LR is odd. Each signed sample remains
in the [numerical archive](../data/lco_response.json).

| Quantum region | Embedding size | Orbital basis | t(0) (meV) | Δt at 0.04 Å (meV) | h (eV/Å²) | K (eV/Å²) |
|---|---:|---|---:|---:|---:|---:|
| Cu₂OLa₄ | 2 | def2-svp | 314.48 | -0.901 | -1.126 | 6.734 |
| Cu₂O | 2 | def2-svp | 324.30 | -0.952 | -1.190 | -4.504 |
| Cu₂OLa₄ | 3 | def2-svp | 315.46 | -0.903 | -1.129 | 6.834 |
| Cu₂OLa₄ | 2 | oxygen-tzvp | 312.53 | -0.888 | -1.110 | 7.031 |
| Cu₂O | 3 | def2-svp | 324.90 | -0.950 | -1.188 | -4.291 |
| Cu₂O | 2 | def2-tzvp | 290.82 | -0.873 | -1.092 | -6.253 |

Embedding size counts the integer shells defined in the geometry generator. The table uses centered differences at 0.04 Å. The 0.08 Å calculation for Cu₂OLa₄ with two shells and def2-svp gives h = −1.125 and K = 6.752 eV/Å². Its two magnetic orbitals each carry about 98% same-site Cu dₓ²₋ᵧ² weight. The strong localization reflects this mean-field cluster. Promoting the four nearest La ions changes the sign of the clamped curvature in the tested geometry.

![Calculated energy and Cu–Cu hopping changes for both signed oxygen displacements](lco_bridge.png)

The orbital gauge moves with the converged spin density in a finite electric
field. Solving at all four corners (±u, ±F) measures the ordinary static
mixed derivative in that gauge. At frozen density and orbitals the explicit
electronic field potential contributes −∂z_LR/∂u to ∂²t/(∂u∂F). The difference
includes density response and basis rotation. The applied field is uniform
and the outer embedding charges remain fixed.


| Orbital convergence | Field magnitude (V/Å) | Mixed derivative (eV/V) | Mirror mismatch (eV) |
|---|---:|---:|---:|
| Standard | 0.020 | 0.01496 | 7.36e-09 |
| Standard | 0.010 | 0.02269 | 3.87e-07 |
| Gradient below 10⁻⁹ Ha | 0.020 | 0.01757 | 9.32e-11 |
| Gradient below 10⁻⁹ Ha | 0.010 | 0.01757 | 6.24e-10 |

Both refined estimates round to +0.01757 eV/V. The displacement amplitude is 0.04 Å. Halving the field in the initial scan
exposed sensitivity to orbital convergence. The refined scan starts from each
of those stationary determinants, normalizes all DIIS residuals by the same
initial norm and stops when the occupied–virtual orbital gradient norm is
below 10⁻⁹ Ha. The archive retains both scans and each refined gradient norm.
The explicit frozen-orbital field term is +0.01084 eV/V. A finite-frequency
material response also depends on electronic screening and lattice dynamics.

Initial high-spin restricted calculations exhibited occupation switching.
Attempts with a larger Cu₂O₁₁ quantum region and point-charge La had slow
or irregular self-consistency. The archive contains only converged branches
of the specified Cu₂O and Cu₂OLa₄ models. The quantitative bulk limit still
requires a larger quantum region or a periodic calculation with a matched
orbital convention. Mean-field spin localization, missing dynamic correlation
and the structural idealization limit the transferability of these numbers.

## Reproduction

Run in the project environment with PySCF 2.15.1 and h5py available. The
driver uses one BLAS/OpenMP thread per child process. Each sample has its
own log and JSON and can be recalculated directly with the electronic
driver. Reuse a case directory only with the same driver and library version.

```sh
python scripts/run_lco_scan.py lco-runs --jobs 2
PYTHONPATH=. python scripts/check_lco_response.py lco-runs > lco-response.json
python -m pytest -q tests/test_lco_response.py
```

Regenerate the figure with `python scripts/plot_lco_bridge.py`.

The [low-frequency derivation](LOW_FREQUENCY.md) gives the ordinary external
drive and the additional matching data needed for a WvdM contribution.
