# Can two fast waves make a slow planar carrier?

This is a post-solve check of the [frozen field example](extended_fields.json)
using the [same matrix conventions](../docs/EXTENDED_FIELDS.md). The test
does not change a material input or use a measured transition. It examines
what it takes to extend a field while keeping rapid internal motion.

## What the lattice must do

WX18. Merely describing a free field in a three-dimensional unit cell
folds its dispersion. Each nonzero Fourier component of a positive
frequency solution requires E = ℏc|k+G|. In a bounded frequency window
and a bounded region of k only finitely many G are possible. For distinct
G the equations of equal energy reduce by squaring to planes. Away from
these planes and isolated cone tips, every smooth branch has gradient
of magnitude ℏc. An open three-dimensional slow band therefore requires
physics beyond folding. An actual periodic interaction changes this test.

WX19. Now **constrain** the axial wave number to ±h, h > 0, while the
in-plane vector k can vary. At either sign

    E = ℏc √(h²+|k|²),     v_parallel = c k/√(h²+|k|²).

The curvature mass at the band bottom is ℏh/c. This gives a slow plane
with a fast internal wave. We prescribe h = mₑc/ℏ for the numerical test,
so this is no independent determination of mass. The reduced dimension
and the restriction on h need a physical origin. There is no trapping
wall in the calculation.

## A condition on internal circulation

Use the upper spinor u(k) from the saved field convention. The reflected
spinor σ_x u(k)* reverses the axial component of the propagation direction
while preserving the in-plane components. Average over an axial period
2π/h. This removes the interference between opposite axial wave numbers.
Each sign has two free right-column coefficients. Embed a two-dimensional
subspace via coefficient matrices A_k, B_k for the two signs.

Normalization gives A†A + B†B = I. Zero axial flux at each momentum for
all superpositions of the two labels requires A†A − B†B = 0, since the
axial speeds are opposite and nonzero. Each matrix is unitary times
1/√2. Choosing the positive-sign basis independently at each momentum
puts the embedding in the form (I,U_k)/√2.

WX20. Take equal planar magnitudes. Define F = u(p)†u(k),
G = u(p)†σ_z u(k), M = U_p† U_k. The projected density and axial flux
vertices, in units of mean energy density and c times that density, are

    (F I + F* M)/2,         L = (G I − G* M)/2.

For a fixed U in this convention these and the two planar flux vertices
are scalar in the labels. A momentum-dependent identification is extra
information. If we demand **pointwise** zero axial flux after the axial
average for every coherent superposition, arbitrary relative phases
isolate each vertex. Each edge then needs M = (G/G*) I.

There is an obstruction even on three momenta. Put r = |v_parallel|/c
and z = √(1−r²). For angles 0, π/2, π and back to 0, orient each edge
from p to k. Direct multiplication gives

    G = (1+z)/2 − (1−z) exp[i(θ_k−θ_p)]/2
    product of G around the triangle = z − i r²/2.

At nonzero planar momentum this is complex. Thus the desired ratios
do not multiply to one, whereas the matrices M telescope to I. More
quantitatively, subtract the two products one factor at a time. All
other factors have unit norm. The triangle inequality gives

    max ||L|| ≥ min |G| × |1 − product(G/G*)| / 6 > 0.

This obstruction allows zero *integrated* axial transport. It excludes
simultaneous local cancellation in this two-harmonic ansatz. Local
circulation, additional harmonics and other boundary conditions remain
open. The test does not imply leakage from a solid or any electric charge.

## Numerical check

WX21 applies the saved planar probe κ = 2π/(3.82 Å) to the two branches.
Here h is fixed and the total wave number changes. The original
interference example instead kept the total wave number fixed. Evaluate
the energy increment as ℏc κ²/(√(h²+κ²)+h) to avoid cancellation.

The [result](axial_audit.json) gives in-plane speed 0.00635147 c and
a carrier energy increment of 10.31 eV. The wave number is a test,
unrelated to a filling rule. This increment is neither a Fermi energy
nor a binding energy. At least one axial vertex has norm above
6.72 × 10⁻⁶. Holding U fixed gives 1.01 × 10⁻⁵ for the largest vertex.
Canceling two edges leaves 2.02 × 10⁻⁵ on the third. Reconstructing the
real fields at 8 and 32 axial phases recovers the fixed-U interference
vertices to within 10⁻¹³. Only the constant and second harmonics enter
this axial average. The closed-form obstruction holds independently of
that sampling.

Run `python -m evaluation.axial_audit > evaluation/axial_audit.json` after
the field example. The calculation tests a proposed mechanism only.
An independent charged current, a boundary fixing the axial spectrum and
a physical spin representation are still required.
