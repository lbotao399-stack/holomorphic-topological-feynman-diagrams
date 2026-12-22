# Full physical r=2 upper-source gauge concavity

For physical count r=2, the raw upper source is strictly gauge
concave for every finite gauge above first onset, uniformly in
the shared exterior and error box. The full physical integer
range is now r>=2 by combining this proof with the r>=3 result.
Here t=1/2 exactly, with no noninteger-count extrapolation.

The established high-gauge fixed-y proof covers 0<y<=4, using
EARLY_UPPER_BRANCH_GAUGE_CURVATURE.md and
EARLY_UPPER_INTERIOR_GAUGE_CURVATURE.md. The new p=y/h path uses
w=1/h+2/15 and the same reduced polynomial U=F/h^7 in every chart.
The exact strict U endpoint signs and positive U_w give a unique
upward root. The retained boxes prove F_h<0 and negative curvature
using the dimensionless exact A7 elimination. Thus dy/dp>0 along
all joined charts.

The first four new p cells cover [3/8,1/2] in the height tube
[17/2,43/4]. At p=3/8, the strict sign U<0 at
w=(3/8)/4+2/15 forces the actual root w above that value, and
therefore y(3/8)<4. The exact archived axis bounds put all those
cells in the unique-positive-root phase, identifying the same
physical upper branch and overlapping the existing y<=4 proof.

The same tube and physical phase extend through p=11/16 using
the archived-y bridge and its separately checked interior probe
at p=[9/16,19/32]. The full p interval [1/2,11/16] has no gap.
Its additional exact y(1/2)<101/20 and y(11/16)>119/20 signs
also match the earlier isolated y=5 and y=6 certified bands.

At p=11/16 the next tube [31/4,19/2] overlaps the preceding
one. At p=13/16 that tube lies inside the final [15/2,19/2]
tube. At each closed seam U is literally the same reduced
polynomial in w with the same t,p and uncertainty variables.
Its strict derivative positivity on both overlapping tubes gives
monotonicity on their union and thus matches their roots.

The last six p cells cover [13/16,1]. The final face p=1 rechecks
the exact archived onset bracket y in (15901/2048,66319/8192).
On this face F_h+F_y=-h^5 U_w<0, a downward crossing; the
physical phase theorem identifies the first entry. With
U_w=-h^-5(F_h+p F_y)>0 and F_h<0, y(p) rises monotonically
from the overlap y<4 to that first onset. The joins therefore
cover every finite positive-source upper gauge, and the
normalized one-sided curvature also has strictly negative
sign at the p=1 limit.

Replay the earlier contiguous y<=4 proofs in addition to these
new portable Python stages (same pinned JSON and dependencies):

    for spec in bridge_y4_to_interior:4 bridge_archived_y_bands:5 interior_dimensionless_probe:1 upper_interior_connection:4 onset_closure_dimensionless:6; do
      part=${spec%:*}; n=${spec#*:}
      f="r2_${part}_candidate.py"
      for ((j=0;j<n;j++)); do
        python "$f" axis_exterior_portable.json "$j" guards || exit 1
        python "$f" axis_exterior_portable.json "$j" cubic || exit 1
      done
    done

All sign tests use exact rationals; the replay's decimal displays
are not used to decide any guard. This result does not cover r=1.
