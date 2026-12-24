# Strict upper-source gauge concavity for every physical count

For every positive integer r in the prescribed physical even-return
family and the shared exterior uncertainty box, the raw positive
upper source satisfies

    d² xi_hi / dg² < 0

at every finite gauge above first entry. The coefficient
perturbations are the same shared affine controls and independent
36 errors of magnitude at most 10^-9 used in the preceding
certificates. In particular the previously proved sufficient
physical exterior max-radius 10^-1089 applies; it is not optimized.
The result does not claim a sign for a different physical family,
the lower root, a gauge derivative along the onset curve, or
noninteger physical counts.

The counts r>=2 are covered by R2_FIXED_DIMENSIONLESS_CURVATURE.md
and its predecessors. This packet supplies the final count r=1,
with its polynomial exactly specialized to t=1. This last step
does not extrapolate by count.

For r=1 the earlier contiguous fixed-y proof already covers
0<y<=4 (EARLY_UPPER_BRANCH_GAUGE_CURVATURE.md and
EARLY_UPPER_INTERIOR_GAUGE_CURVATURE.md). The new p=y/h branch
uses w=1/h+31/120 and U=F/h^7, the same shared coefficients in
every chart. At p=1/5, the new certified root has 14<h<18
and hence y<18/5<4; its y is also above the archived second axis.
Those strict bounds and the physical single-positive-root phase
match the existing upper branch exactly.

The successive exact p charts and height tubes are:

- [1/5,13/32], [13/32,7/16], and [7/16,17/32]: common [14,18].
- [17/32,19/32]: [13,17].
- [19/32,3/4]: [47/4,29/2].
- [3/4,13/16]: [23/2,53/4].
- [13/16,7/8]: [11,53/4].
- [7/8,1]: [21/2,53/4].

All consecutive height tubes overlap positively; so do the
corresponding w tubes. At the closed seams U is literally the
same reduced polynomial in w, and U_w>0 on both tubes gives
strict monotonicity on their union. This identifies the same
root, not simply two possible roots in overlapping enclosures.
The chart guard uses exact Bernstein coefficient differences
for that derivative and strict opposite U endpoint signs.
The cubic stage omits only strictly off-root subcells, proves
F_h<0 on every remaining one and certifies the exact
dimensionless signed curvature cubic strictly negative after
eliminating the two equal highest shared variables.

On this joined branch, U_w=U_x=-h^-5(F_h+pF_y)>0 and F_h<0
yield dy/dp>0. Along p<1 the source is strictly positive;
once matched to the physical upper branch it cannot pass its
first-entry axis before p=1. At p=1 the same polynomial
rechecks the archived strict first-axis interval
y in (22441/2048,94519/8192). The diagonal derivative is
F_h+F_y=-h^5 U_w<0, which identifies the downward first entry
under the exact physical phase theorem. The gauge change
g=1/y is smooth there and the signed cubic remains strictly
negative in the corresponding normalized one-sided limit.
The onset point itself has zero source.

Replay the above two archived high-gauge proofs, plus the
following independent stages using the common portable JSON and
Python dependencies:

    for spec in bridge_y4_dimensionless:7 interior_curvature_discriminator:1 middle_connection_dimensionless:3 middle_replacement_tube:2 upper_interior_dimensionless:5 first_onset_bridge_dimensionless:4 first_onset_bridge_replacement:4 final_onset_closure_dimensionless:8; do
      part=${spec%:*}; n=${spec#*:}
      f="r1_${part}_candidate.py"
      for ((j=0;j<n;j++)); do
        python "$f" axis_exterior_portable.json "$j" guards || exit 1
        python "$f" axis_exterior_portable.json "$j" cubic || exit 1
      done
    done

The complete logs preserve two earlier height-bracket nonpasses:
the old middle j=3 and old first-onset j=4. Neither was a
positive curvature witness, and neither is included in the
passing recipe. Their exact replacements cover these p regions
without replaying the failed height tubes. The decimal outputs
are displays only; guards and sign conclusions use rational
comparisons.
