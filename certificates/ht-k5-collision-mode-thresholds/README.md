# Sharp collision integrability thresholds for power-weighted physical modes

Use the true paired mixed normalized J/4 shape kernel, any actual
pinned orbit, no analytic base. Let j=k+1, use mode weight j^p,
and call L=h_xy+h_xu+h_yu the original physical perimeter.
The following are absolute-integrability statements at zero Abel
damping (a positive Abel factor exp(−jt) is harmless for t>0):

 * each INDIVIDUAL physical orbit: p<5, sharp;
 * the raw unsymmetrized difference E−A of the two physical
   site densities: p<6, sharp for its pointwise absolute value;
 * E−A after the exact anchor and moving-reflection symmetrization
   on the whole invariant domain: p<7, sharp for pointwise absolute
   value of that symmetrized integrand.

In particular j^5 does not give an integrable individual mode
sum at zero Abel damping, but does give an absolutely integrable
actual signed DIFFERENCE, even before reflection symmetrization.
For that difference dominated convergence as t↓0 is valid.
No arithmetic evaluation or global sign of the resulting
weighted difference is claimed.

## Angular joint-collision scaling

Let D=h_yu≤L and m=e^(-2D). The exact physical half-edge modes obey
 2/[(2k+1)(2k+3)] = J_k(1) ≤ J_k(m)
 ≤ 2/[(2k+1)(2k+3)] + L/(2k+1).
The upper follows from sqrt[v(v+(1−m)w²)]≤v+(1−m)w²/2
with v=1−w². Thus uniformly in all triangle directions,
for p>1 the positive weighted angular sum
 Σ_(k≥0) (k+1)^p exp(−kL) J_k(m)
is bounded above and below by positive constants times L^(1−p)
as L↓0. For the upper use elementary exponential sums of
j^(p−2) and L j^(p−1); for the lower retain j between
1/L and 2/L. At p=1 the upper is O(1+|log L|), and for
p<1 boundedness follows by comparison with a fixed exponent
between 1 and 5 or by the same sums. Exterior moving-edge
damping is between positive constants on L≤1.

There are four real relative coordinates. In normal coordinates
about x the tangent perimeter is a positive homogeneous norm,
and is comparable to the true L on a fixed small ball, with
uniform two-site Jacobian bounds independent of the root.
All actual site ratios to their values at the root are bounded
by exp(const L) by Poisson log-Lipschitz; the common root collision
product is the already verified finite positive star.
Consequently the shell factor is of order L³ dL in the sense
of uniform angular and radial volume comparison. For lower
divergence it suffices to restrict the root to any fixed
compact ball and the tangent directions to an open cone.
The individual integral hence converges precisely below p=5
(logarithmic divergence at p=5). On L≥1, the new positive
weighted angular factor is uniformly bounded relative to
the original k=0 physical beta term, so known full unweighted
integrability handles the entire ideal region away from
complete joint collision. These tail assertions hold in both
signed cases by the sum of the positive labeled orbit bounds.

## Raw and symmetrized signed cancellation

The actual raw E/A profile ratio is exp(s_x−s_y), so its
difference from one is O(L) uniformly for L≤1. In normal
coordinates a first-order nonzero limit is supplied by
−grad s(x)·Y in an open tangent cone at any finite root,
since the axial gradient is nonzero. Thus the raw pointwise
absolute difference gains exactly one power in the local
criterion. On the whole shape domain one may also use the
true common centered carrier and the exact reflection
average, which is valid for the full Abel kernel, since
it preserves labeled distances up to interchange of the
two equal ordinary edges. Its score is
 cosh(3Y_s/2)−cosh X_s cosh Y_s,
 X_s=s_x−(s_y+s_u)/2, Y_s=s_u−s_y.
This is uniformly O(L²), with quadratic term
 5 Y_s²/8 − X_s²/2.
It is not identically zero on tangent directions: for example
choose projected axial displacements of y/u opposite and
nonzero for a positive cone, or equal and nonzero for a negative
cone. Continuity yields open cones with |score|≥cL² at small L
and roots in a fixed finite neighborhood. The symmetrized
pointwise absolute criterion therefore gains exactly two
powers, with logarithmic divergence at p=7. No interchange
of signed conditionally convergent local integrals was used.

For clarity, absolute summation of the INTEGRATED mode
differences is a separate notion. Here it too has threshold
p<7 for this E−A pair: the already verified centered tails
give a_E,j−a_A,j = 7(D_E−D_A) j^(-8)+O(j^(-9)),
and D_E≠D_A. Thus the numerical mode signs are eventually
fixed, and the integrated signed series itself diverges for
p≥7. That last conclusion uses the exact D difference;
the pointwise absolute statements above do not depend on
its arithmetic evaluation.

