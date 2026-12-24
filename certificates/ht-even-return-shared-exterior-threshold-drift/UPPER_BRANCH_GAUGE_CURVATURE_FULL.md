# Raw upper-source concavity on its full gauge domain, r≥64

In the same shared physical exterior box, let \(y=1/g\) and let
\(y_r\) be the upper first-axis value. For all integers \(r\ge64\),
at **every finite gauge** \(g>g_{\rm first}(r)\) where the upper
source exists, one has
\[
   -3.89 < \frac{\partial_g^2\xi_{\rm hi}}{2r y^3} < -0.63 .
\]
The assertion includes both one-sided limits in the natural
scaling. At \(y=0\), the normalized ratio is defined by
continuation; the actual raw curvature tends to zero as \(g\)
tends to infinity, rather than being strictly negative at infinity.
No curvature is asserted for the missing or zero-clipped branch
and no r<64 is claimed.

For \(t=1/r,\ u=y^2,\ h=y+\xi/r\), write \(L=F_u/t\),
\(M=F_{uu}/t^2\), and \(K=L/F_h\) along the upper h root.
The exact derivative identities are
\[
 \frac{K_u}{t}=\frac{M-2K L_h+K^2 F_{hh}}{F_h},\qquad
 \frac{\xi_{gg}}{2r y^3}=-1-3tyK-2t^2 y^3(K_u/t).
\]
The latter remains nonsingular at y=0. This is differentiation in
physical gauge at fixed count, not count curvature.

The construction partitions the full reciprocal domain up to 4.05
into five adjoining cells with endpoints 0, 1, 2, 3, 3.6, 4.05.
This bridges [2,3.6] and also cold-rechecks [0,2]. In each cell and
for the entire \(t\in[0,1/64]\), the exact replay verifies strict
opposite signs for F at the frozen upper h tube endpoints and
negative \(F_h\) throughout. All five h tubes have the same
left endpoint, so at adjoining y endpoints the tubes overlap
and their derivative sign yields unique matching roots. The
diagonal endpoint signs place the actual upper axis in
(3.625,4.05). The tracked h root, greater than y=0 at its left
limit, must cross h=y before the right endpoint, because the
certified last tube upper endpoint is 8293/2048<4.05. The all-count phase then identifies this
crossing with the physical first entry. Thus the signed tube
certificate covers all of the physical upper branch, even beyond
the second entry where a lower branch also exists.

On each cell the rational Bernstein comparisons certify the
displayed strict curvature range in the full signed tube. They
also give \(0<K<2.851,\ |K_u/t|<279\), hence the global estimate
\[
 \left|\frac{\xi_{gg}}{2r y^3}+1\right| \le 35/r+37100/r^2 .
\]
This includes arbitrarily large finite gauges with no absolute
lower bound independent of g. The older near-onset asymptotic
first correction remains valid and is not used to infer the sign.

Replay: python upper_branch_gauge_curvature_full.py axis_exterior_portable.json.
Use finite_gauge_portable.py and axis_exterior_portable.py siblings.
Exact shared affine coefficient checks; no raw evaluation.
