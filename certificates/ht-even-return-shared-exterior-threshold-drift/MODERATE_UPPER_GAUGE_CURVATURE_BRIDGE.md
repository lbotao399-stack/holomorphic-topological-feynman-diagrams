# Full upper-source gauge concavity down to physical count r=32

Same shared exterior box and physical normalization as
UPPER_BRANCH_GAUGE_CURVATURE_FULL.md. For every physical integer
r≥32 and all finite physical g above the first onset, the raw
upper source has
\[
 -3.89<g^3 \xi_{gg}/(2r)<-0.54.
\]
The axis statement is a one-sided limit, and at infinite gauge
the actual curvature tends to zero. No claim is made here for
r<32, a clipped continuation, or count curvature.

With t=1/r, y=1/g, u=y², and h=y+xi/r, on the upper root
write \(N=F_h,L=F_u/t,M=F_{uu}/t^2,K=L/N\). The scaled
curvature is
\[
 -1-3tyK-2t^2y^3(M-2K L_h+K^2F_{hh})/N.
\]
Two complementary exact certificates:

1. **Off-diagonal elimination**, r between 48 and 64. On the
actual root F(t,h,y)=0, the highest shared coefficient α has
known positive coefficient G(t,h,y). For each derivative
polynomial Q in the signed cubic curvature numerator, replace
it by \((GQ-Q_\alpha F)/G\). The replay verifies cancellation
of both shared α variables before evaluating the cubic as
one centered affine expression. Cubic numerator and denominator
have identical G scaling, which cancels. Five reciprocal gauge
cells to y=4.15 and four h subcells in each full tube suffice:
the signed bounds are \((-3.28,-0.19)\) across this entire slab.
Only proven strict no-root h subcells are skipped; every
remaining cell has \(N<0\) on root-conditioned evaluation.
2. **Two narrow reciprocal slabs** reach r=32 and give stronger
constants. The full [32,64] rectangle was too wide even after
the root elimination. Split at r=40; on each of [32,40] and
[40,64], check five frozen reciprocal y tubes covering 0 through
4.25, with exact opposite F endpoint signs and negative F_h
throughout. Rational controls of the displayed split formula then
give \((-3.48,-0.54)\). The first certificate is an independent
overlap, not needed to fuse uncertain inequalities.

In both proofs the diagonal endpoint signs and the last chart's h
upper bound put the crossing below the maximum y of the chart;
the root tracked from y=0 is the upper branch. The neighboring h
tubes overlap and have strictly downward root crossings, giving
analytic matching. At the reciprocal slab seam this also holds
between the t boxes, and at r=64 the physical all-count
classification identifies the same upper branch. Combine the
second certificate with the existing r≥64 bound
\((-3.89,-0.63)\). Strictness is uniform across the shared box.
A positive upper endpoint on the unsplit diagnostic is merely
dependency loss, not a physical counterexample.

Replays: python moderate_upper_gauge_curvature_direct.py
axis_exterior_portable.json; and optionally the independent
moderate_upper_gauge_curvature.py with the same argument.
Use finite_gauge_portable.py and axis_exterior_portable.py siblings;
the elimination replay additionally imports only Aff from
second_entry_onset_portable.py. No new graph evaluation.
