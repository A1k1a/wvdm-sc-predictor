# Independent material inputs

Run `python -m wvdm_sc.cli materials` from the checkout or `wvdm-sc materials`
after installation. The output includes source links, locations, conditions,
units, uncertainty notes and derived quantities. The [registry](../data/independent_inputs.json)
uses the 21 historical system names for alignment only. It contains no target
temperatures. See the [audit](PHYSICS_AUDIT.md) for unresolved requirements.

Twelve systems have partial inputs, three have reference material only, and
six have no records yet. No system has enough independently established
inputs for a material transition prediction. A missing temperature is null.
Coverage describes this collection, independent of whether more data exist elsewhere.

| System | Source and permitted use |
| --- | --- |
| Ba₀.₆K₀.₄Fe₂As₂ | [Boeri et al., Fig. 3](https://arxiv.org/pdf/1004.1943#page=4) gives a rigid-band estimate for the [conditional rms test](EXPANDED_SCREENING.md) only. No doped phonon energy is assigned. |
| Ba₀.₆K₀.₄BiO₃ | [Li et al., Table I](https://arxiv.org/pdf/1902.06212#page=10) supplies separate DFPT and GWPT phonon pairs. |
| Cell and static inputs | [WG01–06](DENSITY_CONTROL.md) use ten nominal formula volumes. [WN01–04](SOURCE_SPECTRUM.md) keep independent RPA records for three systems. |
| Cu and Au | [Giri et al., Table 1](https://doi.org/10.1016/j.mtphys.2019.100175) gives the total coupling. [Figure 3 controls](NOBLE_CONTROLS.md) independently extract their frequency moments and use two FCC cells. See [necessary scales](MULTIBAND.md). |
| Screened and sheet inputs | [WB04–05](MULTIBAND.md) adds normal inputs for CaC₆, MgB₂ and H₃S. Keep the cross-source scenarios separate. |
| Additional phonon records | See [matched kernel inputs](LOOP_KERNEL.md) for the seven additions, source conditions and limitations. |
| FeSe | [Terashima et al., Table I](https://arxiv.org/abs/1405.7749). Four high-field orbits for B parallel to c. Keep the masses and frequencies paired. |
| MgB₂ | [Kong et al.](https://arxiv.org/abs/cond-mat/0102499). Band DOS sums to 0.355 states per eV per spin per formula unit. The normal directional Drude weight ratio is about 1.104. [Optical fits](https://arxiv.org/abs/cond-mat/0509345) use different dielectric background conventions and stay separate. |
| CaC₆ | [Calandra and Mauri](https://arxiv.org/abs/cond-mat/0506082). Calculated logarithmic phonon energy 24.7 meV and electron–phonon coupling 0.83. |
| H₃S | [Errea et al., Table I](https://arxiv.org/abs/1502.02832). Anharmonic results for cubic H₃S at 200 GPa. Logarithmic phonon energy 92.86 meV and coupling 1.84. The assumed Coulomb pseudopotential is excluded. |
| YBCO | [Neutron study](https://arxiv.org/abs/cond-mat/0310183). A chain vibration in O6.95 is a reference only. The O7 control uses [the s projection at the same composition](YBCO_SPECTRUM.md), λ = 0.246 and a derived logarithmic energy of 28.55 meV. |
| La₃Ni₂O₇, two pressure cases | [Optical calculations, Fig. 3](https://doi.org/10.1038/s41535-024-00690-y). The chosen Hubbard U makes these reference data. The high-pressure entry records a 30 GPa calculation alongside the 15 GPa case to document the mismatch. The [29.5 GPa phonons](https://www.nature.com/articles/s41535-024-00689-5) also stay reference-only. Neither pressure supplies the target pair scale. |

## FeSe cross-check

For a circular extremal orbit the Onsager relation gives kF² = 2eF/ℏ.
The code computes the equal-area radius and lengths directly from F. A separate
parabolic comparison gives EF = ℏeF/m*. Neither this estimate nor the published
energy enters the geometry. See [energy response](FIELD_RESPONSE.md) for a
route that also avoids the orbit assumption.

| Orbit | F (T) | m*/me | Derived EF (meV) | Published EF (meV) | π/kF (Å) |
| --- | ---: | ---: | ---: | ---: | ---: |
| α | 60 | 1.9 ± 0.2 | 3.66 | 3.6 | 73.58 |
| β | 200 | 4.3 ± 0.1 | 5.38 | 5.4 | 40.30 |
| γ | 570 | 7.2 ± 0.2 | 9.16 | 9.1 | 23.87 |
| δ | 680 | 4.2 ± 0.2 | 18.74 | 18 | 21.86 |

Agreement to the precision of the source inputs checks the conversion only.
The original authors used the same dispersion assumption. Do not choose an orbit by its
agreement with measured Tc. Distinct extremal orbits can belong to one sheet.

## What is still needed

1. Obtain momentum-resolved electronic structure and a justified multiband
   projection for FeSe. Preserve pressure, field, domain and sample differences.
2. Obtain the screened interaction in the same channel and normalization as
   the DOS before computing a Coulomb pseudopotential. A logarithmic phonon
   energy alone cannot determine that interaction or an atomic displacement.
3. Seek normal-state or microscopic calculations of phase-twist energy with
   basis, cell area and layer spacing specified. Keep measured superconducting
   responses separate for validation. Normal Drude weight alone does not fix
   the condensate fraction.
4. Freeze inputs, projection, numerical convergence checks and exclusions
   before obtaining fresh evaluation labels. These historical cases remain
   development examples.

New records require the original source and locator, sample conditions,
method, units, uncertainty status and transfer limits. Preserve incompatible
definitions separately. Extend the explicit quantity schema and tests before
adding another kind. A valid record still requires scientific review.
