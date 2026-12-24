# Exact discrete r=22 extension of upper-source gauge concavity

In the shared perturbed exterior box and normalization of the r>=23
certificate, specializing exactly at t=1/22 gives

    -6 < g^3 xi_gg/(2r) < -1/20

for every finite gauge above the first onset at physical count r=22.
The six rational reciprocal-gauge charts cover 0<=y<=9/2. Strict
diagonal endpoint signs and the final height cap put the physical
onset in that range; opposite F endpoint signs and F_h<0 imply a
unique downward crossing per tube. Adjacent height tubes intersect
with positive width. Their roots match at every gauge seam because
the two strict downward-crossing tubes overlap: different roots
would violate an endpoint sign or strict monotonicity. This identifies
the branch from y=0 as the existing upper branch. No continuously
varying count strip between 22 and 23 is claimed or required for
the integer-count extension from r>=23 to r>=22.

Replay with the same siblings and JSON as the r>=23 proof:

    python r22_upper_gauge_curvature.py axis_exterior_portable.json j

for j=0,...,5, or omit j for all six at once. The script checks all
height seams and diagonal guards even in one-cell mode.
