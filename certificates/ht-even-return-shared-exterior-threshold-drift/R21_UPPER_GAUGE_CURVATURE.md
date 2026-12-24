# Strict upper-source gauge concavity at physical count 21

Fix t=1/21 (not a reciprocal count interval) and use the same
normalized polynomial and shared perturbation box as R22_UPPER_GAUGE_CURVATURE.md.
Then the signed upper-source gauge curvature is strictly negative
at every finite gauge above first onset. Consequently the integer
count cutoff is now 21. No noninteger interpolation is claimed.

The rational gauge charts cover y from 0 to 91/20. The direct
checker handles indices 0 through 6, through y=221/50. All these
cells have strict height endpoint signs, negative F_h and a strict
negative split-form curvature enclosure. The script also checks
adjacent height overlap all the way through the eighth chart,
both diagonal signs and the final height cap.

In the eighth chart the coarse split-form guard is inconclusive.
Replace **only** this guard with the two-half on-root cubic checker.
In each half, strict height endpoint signs apply to the same
full height tube listed for this chart in the direct script.
Every possible zero lies in a retained height subcell (only
strict no-root subcells are discarded). The exact polynomial
elimination Q*=GQ-Q_A7 F cancels both A7 and ERR_7_0, with G>0.
In each retained box d*=G F_h is strictly negative on root,
and the bounded signed cubic is negative. Thus all roots are
downward crossings; opposite endpoint signs give existence,
and two distinct downward roots without an intervening other
type of zero are impossible. This also matches the root from
the previous chart: in the overlap, distinct roots would
violate the respective endpoint signs and uniqueness of
downward crossings. The cap and diagonal signs place the
physical first onset inside the charts.

Replay, with existing sibling dependencies:

    for j in 0 1 2 3 4 5 6; do
      python r21_upper_gauge_curvature_candidate.py axis_exterior_portable.json "$j" || exit 1
    done
    python r21_final_root_cubic_candidate.py axis_exterior_portable.json

Do not run the direct checker on j=7 as part of this proof; it
retains the deliberate inconclusive diagnostic. Sampled decimal
enclosures are optional reporting; strict signs are checked
using rational comparisons.
