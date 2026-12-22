# Strict upper-source gauge concavity on a fixed subdomain at r=1,2,3

For each of the exact physical counts r=1,2,3 (10,12,14 loops),
and every finite physical gauge \(g\ge1/3\), the raw upper
source is strictly concave, uniformly across the shared exterior box:
\[
 -5.13 < \frac{g^3\,\partial_g^2\xi_{\rm hi}}{2r} < -0.14 .
\]
This does not follow from the large-count theorem. The replay
specializes the exact shared polynomial to each \(t=1/r\) and
certifies the earlier upper axis bracket again. Its lower endpoint
has \(y>3\) in all three cases, so the whole tested reciprocal
strip \(0\le y\le3\) is on the physical upper branch, apart from
the auxiliary endpoint y=0 used for continuation.

Four adjoining y boxes have endpoints 0, 1, 2, 5/2, 3. Each physical
count has its own four fixed h tubes. In each box the exact
coefficient controls give opposite signs at the tube ends and
negative \(F_h\). Each tube has \(h>y\) on its entire box, and
adjoining h tubes overlap, giving a single positive upper root.
The earlier physical phase uniquely identifies that larger root
(even when a lower branch is also present).

Use \(L=F_u/t,\ M=F_{uu}/t^2,\ K=L/F_h\), and the exact
identities \(\xi_{gg}/(2ry^3)=-1-3tyK-2t^2y^3J\),
\(J=K_u/t=(M-2K L_h+K^2 F_{hh})/F_h\). Subdividing [2,3]
into two halves is needed for this simple interval evaluation.
A separate near-onset trial with y spanning the original axis
bracket and a narrow interval just before onset gives enclosures
straddling zero, caused by the multiplied interval in
\(2t^2y^3 J\). This is neither an actual counterexample nor
evidence of strict concavity there. No claim for \(g<1/3\)
at these counts is made.

Replay: python upper_branch_gauge_curvature_early.py axis_exterior_portable.json
with finite_gauge_portable.py and axis_exterior_portable.py siblings.
The exploratory near-onset replay is separate
(upper_branch_gauge_curvature_early_onset_diagnostic.py).
