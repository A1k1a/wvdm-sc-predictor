# Separating the phonon spectrum from the electronic density of states

WN01–04 use [Pellegrini, Kukkonen and Sanna, Table I and Fig. 4](https://arxiv.org/pdf/2304.14682#page=4) for an independent test of the [finite-band equations](SCREENED_ONSET.md). For cubic Nb₃Sn the **electronic density of states changes the crossing by about 3.5 K** at fixed phonons. Collapsing the phonon spectrum to the published two moments changes it by about 0.2 K with the plotted electronic states. This hierarchy is conditional on a fixed static repulsion.

## Input isolation

Download the cited PDF and run the command below with its local path. [The reader](../wvdm_sc/source_spectrum.py) checks its SHA-256 before inspecting object 348. Only two reviewed black vector paths enter the Nb₃Sn calculation, 206 electronic points and 880 phonon points. Color overlays and printed temperature columns are excluded. An updated PDF requires a fresh review. No document parsing service or network access is needed by the solver.

```sh
OPENBLAS_NUM_THREADS=1 wvdm-sc source-spectrum /path/to/2304.14682.pdf > evaluation/source_spectrum.json
```

WN01 maps the Fermi-level rule at 421.781 to zero on the energy axis. A horizontal span of 642.597 corresponds to 18 eV. On the phonon axis the distance between 64.801 and 648.953 represents 25 meV. The vertical scales come from labelled ticks. An independent frame calibration uses the two complete rectangles. Use relative DOS and a piecewise linear interpolation with trapezoid weights 2α²F(E) dE/E. All nodes used are positive in energy on the phonon axis. There is no extrapolated tail. Splitting each segment into one, two and four yields λ near 1.86456 and a logarithmic energy near 14.4997 meV. These match the Table I rounding without any amplitude adjustment.

WN02 uses constant W = μ/N(0) with the reported RPA μ = 0.589, the displayed electronic energy interval of about −10 to 8 eV and zero normal band shift. The interval is a plot limit. Treating it as the entire model band introduces an unknown systematic error. There is no estimate for the uncertainty of unresolved DOS peaks, energy-dependent screening, chemical potential, lattice distortions or anisotropy.

| Nb₃Sn calculation | Pairing crossing in K |
| --- | ---: |
| Calculated phonon curve and electronic DOS | 21.20 |
| Same phonons and flat DOS | 24.71 |
| Table I pole and calculated DOS | 20.97 |
| Table I pole and flat DOS | 23.96 |
| Both curves plus the WP01 hypothetical phonon vertex | 21.20 |
| Both curves without static repulsion | 35.47 |
| Independent plot frame calibration | 21.22 |

The [archive](../evaluation/source_spectrum.json) includes checks up to 1024 positive frequencies, 32 electronic subdivisions per interval and two phonon subdivisions in the solve. Each final bracket spans at most 0.005 K. The axis choice moves the result by more than this width. The two WP01 brackets with and without the vertex overlap. The old reference is 18.3 K. No matching to this number was performed. The paper uses a different interaction treatment. This is an independent simplified calculation, with no claim to reproduce its full solution.

## Cross-material test

WN03 uses the same paper's mean couplings and RPA values for two further systems. MgB₂ uses λ = 0.67, 61.3 meV and μ = 0.265. Keep the [WB04](MULTIBAND.md) electronic DOS weights and two widths. With normalized weights p, use the symmetric matrices λ√(pᵢpⱼ) and μ√(pᵢpⱼ). The crossing is **14.87 K**. Keeping separate interactions on the two sheets in WB04 gives 27.6–28.8 K or 43.1–43.7 K with different inputs. These comparisons also change the source moments. They cannot isolate the effect of anisotropy alone.

For H₃S the paper gives a nominal 200 GPa context, λ = 1.90, 91.6 meV and μ = 0.220. Keeping the two WB04 electronic width conventions yields **162.39 and 165.61 K**. The [pressure comparison](MULTIBAND.md) uses 172–184 K. The paper context does not establish identical structure or preparation conditions. Neither of these auxiliary calculations uses the Nb₃Sn curves. See the [joined comparison](../evaluation/control_comparison.csv) for the individual cases alongside a [different gas baseline](DENSITY_CONTROL.md).
