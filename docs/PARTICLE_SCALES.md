# Does the missing Cu neck require a microscopic model of the nucleus?

Run `PYTHONPATH=. python scripts/check_nuclear_scale.py` from the repository
root. The two tests below introduce no fitted parameters.

## Bound in the existing Cu basis

Hold the electronic core, screening and lattice fixed. Resolve the bare
nuclear charge +29e inside the effective +e ion while keeping the compensating
core unchanged. Assume a nonnegative, spherically averaged nuclear charge
distribution with the [evaluated copper-63 rms radius](https://www.nndc.bnl.gov/ensnds/63/Cu/adopted.pdf)
3.8823(15) fm. Use its central value. Since the form factor is the average
of cos(q·r), 1−F ≤ q²⟨r²⟩/6. At the first reciprocal vector this is
2.28 × 10⁻⁹. The zero transfer cancels by equal total charge.

For every nonzero transfer, screening in our static controls only reduces
the bare direct potential. The q² cancels its Coulomb denominator, giving

$$|\delta V_G| \le D = 4\pi C n_{ion} Z\langle r^2\rangle/6,$$

where C = e²/(4πε₀) and nᵢₒₙ = 4/a³. At cutoff 5 each sector has at most
286 basis vectors, including a conservative allowance for all sampled k.
The row sum bounds each eigenvalue shift by 285D. The same bound holds for
the sorted filling energies even if they reorder. The L-minus-filling change
is therefore at most 570D = 0.06362 meV, compared with the
[remaining 66.236 meV separation](PERIODIC_CONTROL.md) on the 32³ grid.

This finite-basis estimate addresses direct static nuclear size only. It
does not bound core relaxation, isotope-dependent vibrations, hyperfine
effects, new long-range interactions or the all-electron continuum limit.
Ordinary core electrons and d states still need explicit treatment.

## Can a knot carry half a unit of angular momentum?

[Van der Mark, 2015, section 5.3 and Fig. 4](https://quicycle.com/wp-content/uploads/2020/05/95701G.pdf)
speculates about three loops with possible internal twists. Here we test our
own simple torus embedding. The conclusion depends on the geometry and on
neglecting transverse fields and internal angular momentum.

Assume uniform energy per arclength, tangent momentum dE/c, and one wavelength
around length L so E = hc/L. Direct integration gives

$$\mathbf J/\hbar = (2\pi/L^2)\oint \mathbf r\times d\mathbf r.$$

For a (2,3) torus knot take cylindrical coordinates
ρ = R + b cos(3t), φ = 2t, z = b sin(3t), 0 ≤ t ≤ 2π, 0 < b < R.
Rotational symmetry cancels transverse angular momentum. Integration gives

$$J_z/\hbar=8\pi^2(R^2+b^2/2)/L^2,\quad
L=\int_0^{2\pi}\sqrt{4\rho^2+9b^2}\,dt.$$

Convexity of the Euclidean norm gives L ≥ 2π√(4R²+9b²), hence Jz/ħ < 1/2
for every nonzero b. The degenerate double circle gives 1/2. Illustrative
ratios b/R of 1/4 and 1/2 give 0.45048 and 0.34919. These are geometry
checks only. Rescaling cannot repair the discrepancy. Even exact classical
angular momentum would still require deriving quantum spin and exchange.

A broader model must specify conserved stress and current, a scale-selection
mechanism and stable or metastable solutions. Test equal charge and mass ratios
of charged leptons before attempting nucleons. Inserting each observed mass
into ħ/(2mc) yields a length identity. For composite nucleons also require
magnetic moments, electric and magnetic form factors, scattering and decay
observables. Do not transfer a conjectured knot correction into material
predictions without a derived low-energy interaction.
