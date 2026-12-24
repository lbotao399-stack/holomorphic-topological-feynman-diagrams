# Strict upper-branch gauge curvature at physical count 14

At the same perturbation bounds as R15_UPPER_GAUGE_CURVATURE.md,
the full finite above-onset gauge branch is strictly raw-source
concave at r=14. Together these proofs give integer r>=14 only.

The two original split-form charts cover 0<=y<=2. Eleven
dimensionless middle charts cover 2<=y<=97/20,
and the final two cover 97/20<=y<=99/20. Their height tubes
have strictly opposite endpoint signs. At each gauge seam,
both adjacent tubes overlap positively, including changes
of height tubes inside the middle charts and the final join.
The exact diagonal signs and final height bound place the
onset inside the covered range.

For each derivative Q, substitute Q*=GQ-Q_A7 F on the root;
both A7 copies cancel, and G>0. Place x=1/h,p=y/h. The five
quantities (N,L,M,L_h,F_hh) after starring are divided by
h^(13,12,10,11,12), respectively. Their signed curvature
numerator and positive denominator lose the same h^39.
Each subcell is discarded only when the exact interval of F
excludes zero; in all surviving cells the scaled N* is
strictly negative and the centered scaled cubic proves a
strictly negative curvature. Thus every root is a downward
crossing, giving uniqueness under the endpoint signs and
matching across the overlapping tubes. The x,p rectangle
enlarges the true image; in particular p is not clipped at 1.

Replay in this order using the existing portable JSON and
common Python dependencies:

    for j in 0 1; do
      python r14_early_candidate.py axis_exterior_portable.json "$j" || exit 1
    done
    for j in 0 1 2 3 4 5 6 7 8 9 10; do
      python r14_dimensionless_middle_candidate.py axis_exterior_portable.json "$j" || exit 1
    done
    python r14_dimensionless_final.py axis_exterior_portable.json

Every height tube is the exact rational dilation 97/96 of its
r15 counterpart. This scaling is a proposal mechanism only:
the signs and seams are rechecked directly at t=1/14.
