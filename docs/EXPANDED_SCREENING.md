# Can an extended charge profile rescue weak pairing?

The [field test](EXTENDED_FIELDS.md) leaves the electric source unresolved.
Here we grant the carrier a spatial charge profile and ask how much that
freedom can accomplish by changing **only static repulsion**. The calculation
uses published phonon inputs, the [WG02–03 gas assumptions](DENSITY_CONTROL.md)
and the [elemental curves](NOBLE_CONTROLS.md). The same assumptions apply
to every primary case. There is no fit to a transition or adjustable radius.

## One reproducible extended orbital

WX12. In a periodic volume, restrict a single spin orbital to |k| ≤ kF.
By Cauchy–Schwarz the normalized combination of largest amplitude at a
chosen site has equally phased, equal coefficients there. Taking the
volume limit gives ψ = P/√P(0), where P is the Fourier transform of the
ball indicator with measure d³k/(2π)³. Radial integration gives

    P(0) = kF³/(6π²),    P(r)/P(0) = 3(sin t − t cos t)/t³,    t = kF r.

Assign f = |ψ|² as a static normalized profile. Its Fourier transform
counts the fractional intersection of two Fermi balls. Integrating two
caps with volume 2π ∫[q/2,kF] (kF²−z²) dz gives

    s = |q|/(2 kF),    F = (1−s)²(1+s/2) for s ≤ 1, zero otherwise.

The oscillating 1/r⁴ density tail gives a divergent second moment. This
example has no finite rms radius. Coherent localization within a free
occupied band is a modeling choice. It need not equal a Bloch transition
density and it could count electronic spreading twice.

WX13. Keep the boosted bandwidth and density of states fixed. In the
Thomas–Fermi projection let x be the squared screening wave number divided
by 4 kF². Include the two vertices in both the interaction and its screening,

    μ_f = (x/2) ∫[0,1] 2s |F|²/(s² + x |F|²) ds.

Any nonnegative profile of unit integral has |F| ≤ 1. The integrand
increases with |F|², so 0 ≤ μ_f ≤ μ_point. The eliminated high-frequency
repulsion preserves this order. On a **common** grid the pairing operators,
in quadratic-form order, run from point through extended to no repulsion.
Crossings searched on different grids are numerical comparisons only.
For a second sensitivity test apply the same F to the two phonon vertices
of a frozen, already screened, angle-independent pole. This multiplies λ
by ∫[0,1] 2s F² ds = 7/80. No inferred microscopic coupling justifies
selecting either prescription by its agreement with a label.

## A shape-independent check including the full frequency tail

WX14, WX16. Consider the even scalar pairing matrix at t = k_B T > 0,

    K_ij = √(g_i g_j) [D_|i−j| + D_(i+j+1)] − C_ij
    g_i = 2t atan(B/A_i)/A_i ≤ 1/(2i+1),   A_i ≥ πt(2i+1).

Assume a flat half-band B, positive semidefinite C and a nonnegative
phonon kernel bounded entrywise by D_j ≤ λ X²/(X²+j²), X = E/(2πt).
For a positive mixture with total strength λ, E can be its rms energy
under dλ/λ. Indeed y/(y+a) is concave in squared energy y for a > 0.
The zero transfer term equals λ. A logarithmic mean alone cannot bound
the rms energy.

Drop C, replace vectors by their absolute values and use the upper bounds
on g and D. The weighted row bound with weights 1/√(2i+1) follows from
2ab ≤ a²+b² applied to each symmetric pair with reciprocal weight ratios.
The resulting row sum extends to a convolution on the integers with
1/|2j+1|. The even decreasing pole sequence is a positive sum of indicators
of centered integer intervals by successive differences. Each interval
sum of 1/|2j+1| is maximal at center 0 or −1. Hence the first row bounds
all rows, and dropping omitted positive terms can only lower a finite sum.
Pairing positive and negative transfers gives

    largest eigenvalue ≤ λ [1 + Σ_{j≥1} 4j X² / ((4j²−1)(X²+j²))].

The bound holds first for finitely supported vectors, then by continuity
for the positive majorant on the full grid. It requires neither a compressed
grid nor extrapolation of a zero-temperature crossing. If the right side
is below one, increasing T with the same inputs cannot restore a crossing.
It gives no exclusion for a different band model, an extra attraction,
a modified normal self-energy violating the inequality or multiband
enhancement.

WX15, WX17. [The comparison code](../evaluation/compare_expansion.py)
uses the [WB07–08 upward rational sum](../wvdm_sc/weak.py) **plus λ**.
The omitted sum divided by λ is ≤ 2X²/(3m²) after m terms. Bounds use
m = 32768 and round up at eight decimals. For λ < 1 a doubling search
and bisection in microelectronvolts with m = 8192 finds an excluded
rms scale, checked again at 32768. A larger scale is necessary, never
sufficient. Plot endpoints test an additional support assumption only.

At the FeSe and YBCO comparison temperatures even the fixed single poles
with all repulsion removed have upper bounds below one. This persists
conditionally with spectra confined to the respective displayed windows
of 400 cm⁻¹ and 80 meV. These are checks of the selected input strengths.
The spectra and effective interactions of the actual crystals can differ.

For Ba₀.₆K₀.₄Fe₂As₂, [Boeri et al., Fig. 3](https://arxiv.org/pdf/1004.1943#page=4)
give an approximate paramagnetic rigid-band envelope around λ ≤ 0.35
at 0.2 holes per Fe. Their uncertainty is about 20 percent. Use this as
a conditional necessary-scale test only. Table I describes the parent.
We exclude its frequency and the adjusted potential in
[Oh et al., Table II](https://arxiv.org/abs/1502.00055).

## Reproduce the comparisons

From the checkout, using the pinned source in the elemental controls,

    export OPENBLAS_NUM_THREADS=1
    python -m wvdm_sc.cli expanded-screening --elemental-pdf /path/to/Giri-2020.pdf > evaluation/expanded_screening.json
    python -m evaluation.compare_expansion

Without the PDF the solver leaves Cu and Au unavailable. The comparison
expects the full replay and matching upstream archives. It joins the
historical labels only after solving. The [21 rows](../evaluation/expanded_comparison.csv)
keep alternatives separate, including the pressure-specific H₃S reference.
The [operator checks](../evaluation/expansion_bounds.csv) use both endpoints
when they differ. Estimates of absolute error use primary cases only and
never fill unavailable rows. Every material prediction remains null.

WG09 compressed positive-frequency calculations use (panels, span) =
(16,64), (32,256), (64,256), (64,1024), (96,1024). The sign brackets
have relative width at most 10⁻⁵ on their respective grids. The last
midpoint is reported. Inspect [all refinements](../evaluation/expanded_screening.json)
for sensitivity to compression, span and eigenpair residuals. Reference
probes use the same last panel count and span for all four calculations.
Discretization checks do not cover uncertainty in the inputs or omitted
physics. Neither a sign change nor an upper bound establishes bulk order.
