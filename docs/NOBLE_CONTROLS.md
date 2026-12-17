# Cu and Au as tests of the weak-coupling tail

WG12–13 complement the [ten gas calculations](DENSITY_CONTROL.md) with two elemental controls. Both produce **positive** conditional crossings even though the historical list records zero. Retaining these very small values is essential. There is no assumed detection threshold.

| FCC element | Table λ | Plot λ | Plot logarithmic energy | Point model with table λ | Point model with plot λ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cu | 0.14 | 0.14298 | 18.33 meV | 9.78 × 10⁻⁸ K | 2.60 × 10⁻⁷ K |
| Au | 0.21 | 0.22090 | 7.34 meV | 0.00278 K | 0.00555 K |

The [input figure and Table 1](https://patrickehopkins.com/wp-content/uploads/2020/07/giri2020ac.pdf#page=5) even disagree at two decimal places for Au. The scale changes by roughly a factor of two between the two choices. Assume neither is exact. This is a sensitivity test of an extremely weak instability. No new superconducting phase or experimental upper bound follows.

## How to reproduce the additional inputs

Use the linked PDF with `OPENBLAS_NUM_THREADS=1 wvdm-sc noble-control /path/to/giri2020ac.pdf > evaluation/noble_control.json`. Its digest is pinned in the [reader](../wvdm_sc/noble.py). The only extracted paths are the two red cumulative coupling outlines in Fig. 3(b,d), page content stream 87. No temperatures or published pseudopotentials are read. In particular the normal-metal references remain outside the solver.

Take the vertical midpoint of each closed outline at each frequency, including the end caps. Use the horizontal span as 0–8 THz for Cu or 0–5 THz for Au. The two plot heights 61.421 and 65.160 in page coordinates correspond to λ ranges of 0.2 and 0.25. Starting at the left end subtract consecutive values on uniform grids. Require nonnegative increments. The logarithmic moment is the exponential of Σ Δλ log(frequency at interval midpoint) / Σ Δλ. Convert ordinary frequency to energy by Planck's constant. Preserve the independently reported Table 1 λ in a separate case at the same logarithmic energy.

Splitting into 64 through 2048 intervals tests the numerical integration of the printed curves. The last change is below 0.00001 meV. The original sampling, line width, low-frequency tail and model error are less constrained. Use the same nominal electron count rule and the same four arms as for the ten positive references. The [lattice constants](https://publikationen.uni-tuebingen.de/xmlui/bitstream/handle/10900/56266/Dissertation_Buerker_2014.pdf#page=40) are 3.615 and 4.078 Å, with four atoms per conventional cell. Treating all eleven valence electrons as mobile is especially questionable here.

The [archive](../evaluation/noble_control.json) includes the unsuccessful or poorly resolved small uniform grids. Use the six separate WG09 block refinements to inspect the small crossings. The shared [21-row evaluation](../evaluation/all_controls.csv) keeps both choices and leaves missing systems blank. Recreate it with `python -m evaluation.all_controls` after the gas, published-spectrum and noble-metal runs.
