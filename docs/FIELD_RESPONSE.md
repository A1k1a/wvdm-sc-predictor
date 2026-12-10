# Can the model avoid a supplied Fermi energy?

Yes, for several well-defined observables. A material transition temperature
still requires a microscopic energy model and a thermodynamic calculation.

[Williamson and van der Mark (1997), PDF p. 11](https://www.thesimpleuniverse.com/Articles/article-1997IsTheElectronAPhotonWithToroidalTopology.pdf)
discuss the limits of their semiclassical treatment of spin statistics and the
conditional expectation of fermionic behavior. Their single-electron proposal
does not supply a crystal Hamiltonian. Fermi statistics, a chemical potential
and a particular parabolic band approximation are distinct assumptions.
An independent theory can recover an addition energy from many-body energies
at fixed volume, for example E₀(N+1) − E₀(N) at zero temperature with a
specified electrostatic reference. This need not equal a pocket depth.

## Audit of the historical energy input

| Use of the common scalar | Independent route or unresolved requirement |
| --- | --- |
| Envelope π/kF | Obtain an orbit area directly from oscillations. Identifying a half wavelength with a spatial decay length still needs a derivation. |
| Saturating attraction bandwidth | Compute a normalized interaction energy of paired configurations. No universal photon frequency or lattice spacing fixes this energy. |
| Thomas–Fermi screening | Solve for induced charge or use a separately determined wavevector- and frequency-dependent response. Check double counting. |
| Coulomb retardation | Derive a dynamical response. Replacing the electronic cutoff by another arbitrary scale retains the assumption. |
| Mott penalty | Compare localized, separated and mobile states at fixed filling. |
| Carrier stiffness fraction | Compute a constrained phase response if a coherent pair field exists. |
| CDW competition | Compare candidate structures and competing states at matched external conditions. |
| London multiplier | Derive the transverse current response with the correct dimensional conversion. |

## Route A. Orbit geometry

Use `orbit_geometry` in `physics-constrained` with only `frequency_t`. The
[FeSe data](MATERIAL_INPUTS.md) give the extremal area A = 2πeF/ℏ and the
equal-area circular radius √(A/π). This retains Onsager quantization, without
an effective mass or parabolic dispersion. The registry also reports a separate
historical parabolic energy comparison. Neither result supplies a pair size.

## Route B. Energy response with no band inputs

Run `python -m wvdm_sc.cli field-response examples/field_response.json`.
The [example](../examples/field_response.json) is synthetic. The command
takes only provenance and energies. It makes no automatic call to the
empirical predictor or XY transition estimator. The upstream source must be
audited separately. This diagnostic is a project proposal.

1. Specify the fields, their normalization to charge and energy, a conserved
   energy functional, crystal boundary conditions and allowed variations.
   Demonstrate a stable one-electron solution and the exchange behavior of
   identical electrons. Retain the observed exclusion and charge constraints.
2. Compare two relaxed configurations at the same particle number, environment
   and numerical resolution. A positive E_separated − E_paired favors that
   pair relative to the chosen separated reference. Check separation and cell
   size convergence. A localized bound pair alone does not ensure transport.
3. Establish a collective phase variable. An internal photon rotation angle
   cannot be identified with the phase of the charged pair without justification.
   For charge q and path i to j use the gauge-invariant difference
   θ_j − θ_i − (q/ℏ)∫A·dl with a consistent signed charge. For an electron
   pair q = −2e. Impose a physical twist or flux with boundary conditions
   preventing relaxation by a pure gauge transformation.
4. For each direction supply energies at the reference and symmetric per-link
   twists ±h. If a total twist Φ is distributed over L links in series,
   h = Φ/L. Count all equivalent affected links including parallel paths.
   For M such links the per-link curvature estimate is
   [E(+h) + E(−h) − 2E(0)]/(M h²). The odd slope tests stationarity.
   Inspect decreasing step sizes, field discretization and solver precision.
   Prefer energy differences relative to one shared zero to avoid cancellation.
   Negative curvature signals instability of the chosen reference. Keep it
   visible. Inequivalent bonds require independent twists and a response matrix.
5. A curvature is a local quadratic response. Many different phase interactions
   have identical curvature. Establish periodicity, higher harmonics, amplitude
   stability and locality before mapping to any cosine XY bond. A thermally
   renormalized free-energy curvature cannot be used as a bare input to another
   simulation of those same fluctuations. See the [helicity modulus definition](https://doi.org/10.1103/PhysRevA.8.1111).

No empirical threshold selects an answer. No steps above derive the required
two-electron or crystal energies from WvdM. Missing microscopic inputs leave
material Tc unavailable. An independent test should compare predicted binding,
anisotropy, flux periodicity and normal-state observables before inspecting Tc.
