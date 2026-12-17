# A common screening calculation across ten systems

**The same static rule yields ten conditional crossings.** The [comparison](../evaluation/control_comparison.csv) preserves all 21 rows. The other eleven lack these particular inputs. Two [elemental controls](NOBLE_CONTROLS.md) use separate digitized curves. No conclusion about specificity, false positives or a 21-system score follows.

## Inputs and separation

WG01–06 use [independent inputs](../data/independent_inputs.json) throughout. The nine previously reviewed [phonon pairs](LOOP_KERNEL.md) are left intact. [Li et al., Table I](https://arxiv.org/pdf/1902.06212#page=10) supply two independent calculations for Ba₀.₆K₀.₄BiO₃. DFPT gives λ = 0.47 and 488.2 K for the logarithmic energy divided by Boltzmann's constant. The GW perturbation result gives 1.14 and 491.3 K. Use the DFPT result for the common baseline, with the GW change as a separate test. Neither uses a published μ* or a temperature target. This does not imply all upstream calculations used the same electronic approximations.

Treat all nominal valence electrons as itinerant in a homogeneous two-spin gas. Count outer s and p electrons for main-group atoms and s and d for transition metals, including filled Cu d states. Count Y and La as three. Weight by composition. Read the volume per formula unit from the cited geometry in each record. This is an intentionally simple control. Filled bands, strong correlation, magnetic order, multiband structure and phase changes can invalidate it. In particular the CsV₃Sb₅ volume is from the parent phase. No measured mobile density, empirical screening scale or adjusted valence enters.

For density n the assumed exclusion rule gives k = (3π²n)^(1/3). The radial derivative E′ = ℏ²k/(mγ) uses γ = 1 for the conventional arm. The boost arm takes γ = √(1+(ℏk/mc)²), also obtained by boosting a rest energy ℏc/(2R) at R = ℏ/(2mc). This identity is common relativistic kinematics. It supplies neither exclusion nor a material band. The single-spin DOS N = k²/(2π²E′) follows by differentiation. A flat, symmetric band matching both the occupied count and this DOS has half-width B = n/(2N) = kE′/3. B is not the actual distance to a band edge.

## Isolating the size correction

WG03 assumes rapid isotropic averaging of the rigid [WF07 charge](CHIRAL_RESPONSE.md) **before** screening. Each charge element lies on a sphere of radius R under that average. The spherical mean of exp(iqR cos θ) is F = sin(qR)/(qR). Use F = 1 for a point. Each vertex and the induced density carry the same factor. For static linear response with κ² = 2e²N/ε₀ the potential energy kernel is

    W(q) = e²F²/[ε₀(q²+κ²F²L)].

Thomas–Fermi takes L = 1. A separate nonrelativistic point control uses [CM05](../wvdm_sc/dielectric_screening.py), the static Lindhard response at q/(2k). Write x = κ²/(4k²), y = q²/(4k²). The scattering angle makes y uniform from 0 to 1. WG04 computes

    μ = N⟨W⟩ = (x/2) ∫₀¹ F²/[y+xF²L(√y)] dy.

For a point under Thomas–Fermi this is x log(1+1/x)/2. At fixed γ and 2kR ≤ 1 the relative drop from the ring is bounded by (2kR)²/3. The ratio of integrands lies between F² and 1, and 1−sin(z)/z ≤ z²/6. This is a static s-wave electric correction with no assigned spin. The same phonons enter all four arms of [WB01–03](MULTIBAND.md). Screening is an additional calculation on top of conventional material inputs. The [directional interaction](CHIRAL_RESPONSE.md) and [WP01](LOOP_KERNEL.md) are excluded.

## Resolving low frequencies

A straightforward fixed number of Matsubara points gives misleading low-temperature results. In YBCO the 512 and 2048 point solves yield approximately 0.114 and 0.056 K. In FeSe even several thousand points miss the relevant scale. The [archived controls](../evaluation/density_control.json) preserve those failures alongside the refined runs.

WG07–09 use a block sum for one pole. Take t = kBT, L = E/(2πt), f(j) = λ/[1+(j/L)²] and D±ᵢⱼ = f(i−j) ± f(i+j+1). For M positive frequencies the odd row sum is exactly

    Sᵢ = λ + 2H(i) − H(M+i) + H(M−1−i),
    H(a) = Σⱼ₌₁ᵃ f(j) = λL Im[ψ(1+iL)−ψ(a+1+iL)].

In the digamma arguments i is the imaginary unit. The first identity follows by splitting at the diagonal. The second follows from the digamma recurrence. For short central intervals sum the two length 2i+1 windows at zero and M directly. Form D⁻ by subtracting denominators algebraically to avoid cancellation.

Partition the nonnegative indices into odd blocks, using width 1+2 floor(left/(2p)) shortened to fit the final interval. Denote the midpoint indices by i and multiplicities by wᵢ. For each odd row add cᵢ = Sᵢ − Σⱼ wⱼD⁻ᵢⱼ at its diagonal. This integrates a constant exactly and leaves a midpoint rule on the difference from the central value. Use the same correction in the even row since D⁺−D⁻ = 2f(i+j+1) has no diagonal ridge. With hᵢ = 2 atan(B/Aᵢ),

    Aᵢ = πt(2i+1) + t [Σⱼ wⱼ D⁻ᵢⱼ hⱼ + cᵢhᵢ],
    gᵢ = wᵢ t hᵢ/Aᵢ,
    Kᵢⱼ = √(gᵢgⱼ)(D⁺ᵢⱼ − 2μ_eff) + δᵢⱼ cᵢ t hᵢ/Aᵢ.

The [static high tail](MULTIBAND.md) starts at M. For unit blocks the original matrix is recovered. Search for the largest eigenvalue crossing one, recheck both signs with fixed M and then bisect geometrically. The search span, in units of the phonon energy, sets M at the lower temperature. It regulates the numerical treatment of the phonon tail only. Retain both ends of the sign bracket. No uniqueness claim is made.

Advance (p, span) through (16,64), (32,64), (32,256), (64,256), (64,1024) and (96,1024). The final relative bracket width is below 10⁻⁷. The largest final resolution change is below 0.021% in the saved runs. The preceding change in frequency span is below 0.04%. These are diagnostics with no certified error for the infinite operator. The two boosted arms use matched final grids. Their finest midpoint shifts from the form factor alone are below 0.0003 K in this calculation. Grid and input errors preclude a precision claim at that scale.

## Post-solve comparison

The common point case gives 39.81 K for MgB₂, 166.20 K for H₃S and 215.81 K for LaH₁₀. For FeSe and YBCO it gives about 0.000012 K and 0.033 K. Ba₀.₆K₀.₄BiO₃ moves from 4.65 to 43.85 K when the phonon input changes. Neither calculation was chosen for agreement. Also compare the independent [spectrum and RPA cases](SOURCE_SPECTRUM.md).

WG06 gives a 21.19 K mean absolute error on the **ten covered rows** against historical labels. Replacing only the historical H₃S value by the [200 GPa reference endpoints](MULTIBAND.md) yields 18.09 and 19.29 K. This statistic measures the conditional model against a heterogeneous legacy list. The gas, isotropic pole, upstream methods and missing phase physics limit its significance. The sub-millikelvin ring change cannot explain the scale of the discrepancies here.

```sh
OPENBLAS_NUM_THREADS=1 wvdm-sc density-control > evaluation/density_control.json
python -m evaluation.compare_controls > evaluation/control_comparison.csv
```

Run the [source-spectrum step](SOURCE_SPECTRUM.md) at the same revision before joining the two archives. Only the evaluation step reads historical labels. Every material Tc remains unset.

## How large a change would be needed at a reference temperature?

WG10–11 are a separate [post-solve evaluation](../evaluation/operator_deficit.csv).
At a positive reference temperature let K be the dimensionless symmetric
matrix after the static high tail has been eliminated. For every Hermitian
change Δ on that same space, a unit vector changes its Rayleigh quotient
by at most ‖Δ‖₂. Maximizing before and after the change bounds the
shift of the leading eigenvalue by the same norm. Thus an instability
requires at least max(0,1−λmax(K)) and equality at the reference requires
at least |1−λmax(K)|. This holds for the finite matrix. It does not price
a change of degrees of freedom or determine any microscopic coupling.

For FeSe at 8.5 K the point value is 0.2663 and for YBCO at 93 K it
is 0.1901. The corresponding necessary changes are at least 0.7337
and 0.8099 on these grids. In the same comparison MgB₂ is slightly
above one at 39 K. The ring form factor changes none of the leading
eigenvalues by as much as 0.000001 at fixed boosted dispersion.
The fine-grid changes and the coarser span changes are recorded separately.
No correction is inferred or inserted from this diagnostic.

Run `OPENBLAS_NUM_THREADS=1 python -m evaluation.check_deficit > evaluation/operator_deficit.csv`.
The [two noble-metal curves](NOBLE_CONTROLS.md) use an additional source
and have no positive historical reference in this list.
