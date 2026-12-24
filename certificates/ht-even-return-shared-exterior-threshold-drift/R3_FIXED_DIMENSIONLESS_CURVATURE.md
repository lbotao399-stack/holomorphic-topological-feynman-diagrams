# Full fixed-count r=3 upper-source gauge curvature

At physical r=3 the raw source on the upper root has strictly
negative gauge curvature at every finite gauge above first
onset, in the same shared exterior/error box as the r>=4 proof.
Together these certificates give the assertion at all integer
r>=3. No noninteger interpolation is used in this step.

The common fixed reciprocal count is t=1/3. Keep the prior reduced
polynomial, dimensionless p=y/h, and w=1/h+t/4+1/120. The exact
four contiguous p blocks have height tubes
[8,35/4], [15/2,35/4], [27/4,35/4], and [25/4,8],
for p in [0,1/4], [1/4,1/2], [1/2,3/4], and [3/4,1],
respectively. The first three blocks use four sixteenths each;
the last uses eight thirty-seconds. The final tube strictly
contains the archived diagonal height bracket
[53959/8192,56149/8192].

The exact guard supplies opposite endpoint signs of the same
U=F/h^7 and U_w>0 on every closed tube. Since adjacent height
tubes overlap with positive width, the corresponding w tubes
do too. At each shared face the reduced polynomial is literally
the same, and its positive derivative on both tubes implies
strict monotonicity on their union and equality of the roots.
The cubic check uses the same dimensionless root-conditioned
A7 elimination as the higher-count proof and declares no-root
only on exact strictly nonzero U enclosures. Surviving subcells
all have F_h<0 and strictly negative normalized curvature.

Consequently dy/dp>0 on the entire joined chart, by
U_x=-h^-5(F_h+pF_y)>0 and F_h<0. Its p=0 endpoint gives y=0
and its p=1 endpoint has negative diagonal derivative
F_h+F_y=-h^5 U_x<0, identifying the physical first entry under
the all-count phase theorem. Positive source and finite gauge
correspond to 0<p<1. The p=1 normalized one-sided curvature
also has strict negative sign, but the source vanishes there.

Replay, with the same fixed JSON and Python dependencies:

    for part in initial_quarter second_quarter third_quarter final_connection; do
      case "$part" in final_connection) n=8;; *) n=4;; esac
      f="r3_${part}_dimensionless_candidate.py"
      for ((j=0;j<n;j++)); do
        python "$f" axis_exterior_portable.json "$j" guards || exit 1
        python "$f" axis_exterior_portable.json "$j" cubic || exit 1
      done
    done

All signed comparisons are rational. Printed decimal diagnostics
are only convenient displays. Earlier disjoint high/interior
gauge and one-sided onset sign proofs are superseded here for
r=3 only, not r=1 or r=2.
