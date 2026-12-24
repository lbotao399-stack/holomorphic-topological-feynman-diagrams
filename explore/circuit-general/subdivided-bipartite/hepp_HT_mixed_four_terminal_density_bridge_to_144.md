# Exact one-sign-change density bridge to b=36/25

On the physical strip 36/25≤b≤149/100 and 0<t<1 the pushed curvature density is either strictly negative or has one sign change, as determined by C. This is a **density result only**, not an all-pin triple-root exclusion.

## Exact pushed-density bridge

On 36/25≤b≤149/100 use the genuine finite rectangular weights. Write the pushed density as rho(u)=∫_u^1 A(x,t)/Y(x,t) dx + B(u,t)/Y(u,t), with Y²=x(1−x)L. The exact slope numerator Z has sign opposite rho'. On all t≥2/5, three broad tensor-Bernstein charts certify Z≥0 after a few dyadic x refinements. For each actual t<1 the numerator is not identically zero in x and the density strictly decreases.

For 0≤t≤2/5 the checker covers the whole continuous b,t bridge. The low t tiles use explicit rational anchors u_a and u_b=7/10, with u_a increasing as the possible positive derivative region moves to the right. The regions outside [u_a,u_b] are strictly decreasing by the exact Bernstein sign of Z. In every tile requiring the anchor test, exact bounds verify
rho(u_a) + ∫_(u_a)^(u_b) max(0,rho'(u)) du < 0.
The first term is bounded by the endpoint substitution x=1−z² and common-degree rational Bernstein ratios; the integral of the possible rise uses lower denominator bounds and exact polynomial extrema on x subintervals. Both use outward integer square-root enclosures. Above t=.32 the low pin tiles first test full Z≥0, and use the anchor criterion only where needed. Therefore the density is strictly negative to the right of the anchor and strictly decreasing to its left, or strictly decreasing globally. In either case it has one sign change if C>0 and no sign change if C≤0.


[Exact density-only replay](hepp_HT_mixed_four_terminal_density_bridge_to_144_replay.py).
