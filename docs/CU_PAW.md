# Copper neck with an explicit 3d valence shell

The self-consistent calculation recovers the neck at L. Its orbit is too
large. This is a conventional normal-state reference for the superconductivity
project. No WvdM correction, measured Fermi energy, fitted orbit parameter or
transition label enters the calculation. No material transition follows.

![Copper dispersion, atomic projections and orbit frequency](cu_neck.png)

## What changed

The [point-ion control](PERIODIC_CONTROL.md) left the lowest L state above
the filling energy. Here one Cu atom occupies an FCC primitive cell. Use
nonmagnetic, scalar-relativistic PBE with the [PSlibrary Cu PAW file](https://pseudopotentials.quantum-espresso.org/upf_files/Cu.pbe-dn-kjpaw_psl.1.0.0.UPF).
The frozen core contains 18 electrons. Eleven valence electrons include the
3d shell. The PAW data supply s, p and d channels and a nonlinear core
correction. The potential and density are iterated to self-consistency with
[Quantum ESPRESSO](https://www.quantum-espresso.org/Doc/INPUT_PW.html) 6.7.
The PAW reference configuration and construction radii are external
electronic-structure approximations. No Hubbard U, energy shift fitted to
experiment or spin-orbit splitting is added. Several assumptions change at
once, so the comparison cannot isolate the causal effect of 3d alone.

## Measurement and geometry

For field parallel to [111], the [precision oscillation measurements](https://doi.org/10.1088/0305-4608/2/4/009)
give a neck area tabulated as 0.03555 times the free sphere cross section
in [Bross, Table 2](https://doi.org/10.5402/2012/975897). Use the same
low-temperature conventional lattice constant 3.6030 Å. With one reference
conduction electron per atom, the normalization is π(3π²·4/a³)^(2/3).
This converts the measured ratio to 0.20748 Å⁻² and 2.174 kT. The single
electron here defines the published units only. Filling uses all 11 valence
electrons. The independent all-electron PBE result in that table is 0.04143,
also larger than experiment.

Track sorted band six. In the sampled window bands five and seven stay on
opposite sides of the SCF chemical potential. At L the sixth band is occupied.
Its energy increases radially in the (111) plane up to a closed crossing and
decreases initially along the sampled normal. The section displaced by
0.04 Å⁻¹ is larger. Inversion gives the opposite section. These observations
support a local neck. Only these sections were sampled, so the calculation
does not map the entire Fermi surface.

Use 21 radial points out to 0.5 Å⁻¹ at seven angles from 0° to 60°. Threefold
rotation and reflection complete the circle. Find the unique outward root
of each shape-preserving cubic energy interpolant. With r the radial wave
number, integrate A = ∫r² dθ/2 and ∂A/∂E = ∫r/(∂E/∂r) dθ. Report
F = ħA/(2πe) and the band mass ħ²(∂A/∂E)/(2π). This mass excludes additional
many-body dressing. The first radial ray is parallel to [11−2].

## Numerical checks

The [archive](../data/cu_paw) includes the raw sampled sixth-band energies,
SCF chemical potential, crossings and coarsened interpolation for each run.
All energies in a run share one zero. Never compare absolute chemical
potentials between different potentials. The example cell has a = 3.615 Å.
Widths are Marzari–Vanderbilt numerical smearing in Ry. Density cutoffs are
six times wavefunction cutoffs. Each grid is Γ centered.

| Archive | a (Å) | Grid | Cutoff (Ry) | Width | E(L) − μ (eV) | F (kT) |
|---|---:|---:|---:|---:|---:|---:|
| mesh12 | 3.615 | 12³ | 45 | .02 | −0.991 | 2.153 |
| mesh18 | 3.615 | 18³ | 45 | .02 | −1.038 | 2.297 |
| width | 3.615 | 18³ | 45 | .01 | −1.023 | 2.245 |
| cutoff | 3.615 | 18³ | 60 | .01 | −1.021 | 2.241 |
| example24 | 3.615 | 24³ | 60 | .01 | −1.057 | 2.367 |
| cold20 | 3.603 | 20³ | 60 | .01 | −1.042 | 2.269 |
| cold24 | 3.603 | 24³ | 60 | .01 | −1.089 | 2.425 |

The coarse example happens to be closest to the experimental frequency.
Selecting it by agreement would bias the test. We also refill the fixed
cold20 potential on denser grids with standard tetrahedra. This changes μ
without updating the charge density. The archived shifts refer to cold20.
Both even grids independently reproduce the cold20 band-six energy at a
symmetry-equivalent L point to within 0.00001 eV. This checks the common
energy reference before transferring the filling shift.
Do not interpret mesh differences as independent statistical uncertainties.

| Tetrahedron mesh | μ shift (meV) | L relative to μ (eV) | Area (Å⁻²) | F (kT) | Band mass / m |
|---|---:|---:|---:|---:|---:|
| 28³ | +75.41 | −1.118 | 0.24067 | 2.521 | 0.395 |
| 36³ | +67.97 | −1.110 | 0.23825 | 2.496 | 0.393 |

The 36³ area exceeds experiment by 14.8%. Its ratio to the free cross
section is 0.04082, close to the independent all-electron PBE ratio 0.04143.
The section 0.04 Å⁻¹ away grows to 0.24970 Å⁻². The last two filling grids
differ by about 1% in area. Neither a fully converged density nor a unique
origin for the remaining error has been established.

[Atomic projections](../data/cu_paw/cold20_projection.json) use the orthogonalized
atomic functions of the same PAW data through projwfc.x. At L, band six
projects almost entirely onto p symmetry. Along the cold20 smeared Fermi
contour the d weight rises to about 28%. The weights depend on the projection
basis and need not sum to unity. The figure uses the same sampled projections
and marks the refilled orbit. Orbital character alone cannot demonstrate
pairing or establish a unique cause for the remaining area error.

## Reproduction

Install the repository dependencies and supply serial pw.x and projwfc.x.
The external PAW file is pinned by SHA-256 in the script. Run in new scratch
directories. The inputs, logs and XML remain there. The Python driver rejects
eigenvalue convergence warnings. Some default Davidson runs had such warnings
and were repeated with a larger workspace. Only clean runs are archived.

```sh
curl -fLsS https://pseudopotentials.quantum-espresso.org/upf_files/Cu.pbe-dn-kjpaw_psl.1.0.0.UPF -o Cu.UPF
python scripts/cu_paw.py cold20 Cu.UPF --mesh 20 --cutoff 60 --width .01 --lattice-a 3.603 --david 4 > cold20.json
python scripts/cu_orbit_check.py cold20 cold20.json > cold20_projection.json
python scripts/cu_tetra.py t28 cold20 cold20.json --mesh 28 > tetra28.json
python scripts/cu_tetra.py t36 cold20 cold20.json --mesh 36 > tetra36.json
python scripts/plot_cu_neck.py
python -m pytest -q tests/test_cu_paw.py
```

The plot reads the checked-in archive. To repeat other rows, use their
mesh, cutoff, width, lattice constant and Davidson workspace from the JSON.
The tests re-integrate saved contours without requiring Quantum ESPRESSO.

Next compare a second independently generated core treatment including
semicore states at matched lattice constant and filling resolution. Check
spin-orbit effects and a denser self-consistent density separately. Keep
experimental areas out of the Hamiltonian. A proposed WvdM correction must
improve independent observables against this baseline without retuning.
