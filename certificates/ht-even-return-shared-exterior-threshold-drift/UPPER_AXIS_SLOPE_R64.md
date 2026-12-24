# Upper-axis normalized gauge slope drift from count 64

Same physical scope and inputs as UPPER_AXIS_SLOPE_COUNT_DRIFT.md.
Let S_r be the one-sided derivative of normalized source ξ/r with
respect to physical g at the upper branch's own first entry. Then

    5/[r(r+1)] < S_r-S_(r+1) < 333/[r(r+1)]     (r≥64).

For r≥512 use the previous certificate. To extend, split each of
[1/512,1/256], [1/256,1/128], [1/128,1/64] into four t cells.
In each, guarantee positive and negative endpoints of a common
diagonal y tube. Split the tube into eight y cells. Exclude a cell
only if exact affine Bernstein controls certify no zero anywhere
within that t–y cell. In each retained cell the upper derivative
calculation gives N<0, K>0, hence B_y=N(1+2tyK)<0 at every zero.
In particular the endpoint-root exists, is unique and simple:
if a second downward crossing existed there would be a zero with
nonnegative derivative between the crossings. At a shared t endpoint
the overlapping tubes form a connected union, all of whose roots
are strictly downward crossings, so the singularity does not
switch branch during the certified continuation. The first new
tube overlaps the previous r≥512 tube; it is tracked from the upper
limiting root, not the lower axis.

Exact signed controls give 24<S_t<251 for 1/512≤t≤1/64.
Using the already certified 5<S_t<333 for 0≤t≤1/512,
integrate between successive reciprocals. This matches the
previous bound but with the earlier cutoff. The provisional
four-by-eight calculation for [1/64,1/32] straddled zero,
which does not establish any physical sign reversal.

Replay with Python standard library:
  python upper_axis_slope_r64.py axis_exterior_portable.json
Use finite_gauge_portable.py and axis_exterior_portable.py siblings.
In addition replay upper_axis_slope_drift.py for the prior last cell.
