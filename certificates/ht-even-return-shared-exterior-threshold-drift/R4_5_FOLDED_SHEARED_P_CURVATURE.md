# Full upper-branch gauge concavity at physical counts 4 and 5

In the shared exterior/error box of the r>=5 proof, the raw upper
source has strictly negative gauge curvature at every finite
gauge above onset at physical r=4,5. Together with prior proofs,
this establishes the full statement for all physical integers r>=4.

Use t=1/r, h=y+xi/r, x=1/h, p=y/h, and w=x+t/4+1/120.
The sheared polynomial is U=F/h^7, with x=w-t/4-1/120.
The four formal exact reciprocal-count slabs have endpoints j/80
for j=16,...,20. Only their integer reciprocal counts represent
physical graph members. At t=1/5 this w equals the prior shear u.

The guard proves x>0, strict opposite U endpoint signs, and U_w>0
from exact Bernstein coefficient differences, on each closed
tube. G/h^7>=1 follows from the explicit even moments. The cubic
stage retains all boxes where U can vanish, proves F_h<0 there,
and proves the dimensionless signed curvature cubic strictly
negative using the shared exact A7 elimination.

The p charts and w tubes are:
- [0,1/4] and [1/4,1/2], common [.190,.233].
- [1/2,5/8], [.201,.240]; [5/8,3/4], [.212,.243].
- [3/4,7/8], [.219,.244]; [7/8,31/32], [.224,.243].
- [31/32,1], [.229,.241].

Each adjacent pair has positive-width exact w overlap. On both
closed seam tubes it is literally the same reduced polynomial
in w (same shear, t, p, and correlated coefficient inputs), and
the checked U_w>0 on each implies strict monotonicity across
their union. This, not overlap by itself, identifies the roots.
The formal t seams also join under the same polynomial and tube.

Along the joined root, U_x=-h^-5(F_h+p F_y)>0 and F_h<0 imply
strict dy/dp>0. It begins at y=0, and at p=1 the diagonal
derivative F_h+F_y=-h^5 U_x<0 identifies the first-entry physical
onset by the all-count phase theorem. For 0<p<1, source is
strictly positive, the gauge is finite, and the signed cubic
proves strict raw curvature. At p=1 its normalized one-sided
limit is also strictly negative; the source is zero there.

Replay with the common portable dependencies and JSON:

    for spec in initial_quarter:16 second_quarter:16 third_quarter:16 final_connection:28 onset:8; do
      part=${spec%:*}; n=${spec#*:}
      case "$part" in
        third_quarter|final_connection) suffix=folded_tube;;
        *) suffix=tight_shear;;
      esac
      f="r4_5_p_${part}_${suffix}_candidate.py"
      for ((j=0;j<n;j++)); do
        python "$f" axis_exterior_portable.json "$j" guards || exit 1
        python "$f" axis_exterior_portable.json "$j" cubic || exit 1
      done
    done

The earlier broad onset diagnostic straddled curvature zero and
is not part of this proof. The fixed r=4 p=1 direct discriminator
also passes but is redundant once the connected charts pass.
