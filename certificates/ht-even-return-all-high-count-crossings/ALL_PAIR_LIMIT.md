# Uniform all-pair high-count crossings and exclusion of triples

Scope: fixed exterior and graph family of the adjacent-limit proof; loop count 8+2r for positive integers r. For every sufficiently large integer r, simultaneously for **every** integer s>r, the two upper positive-source branches have exactly one crossing on their common physical domain in g∈(.2,.5). It is transverse, lies at g>g*=1/z_H, and has the uniform expansion
  g_(r,s)=1/z_H+F/(z_H² r s)+O((1/r+1/s)/(r s)),
where z_H is the limiting upper simple pure root and F=a2(z_H)>0 is the already certified second-order fixed-gauge coefficient (2.690<F<18.035). No bound on s/r is needed. The common raw source tends uniformly to A=a1(z_H)>0 and, more precisely, equals A+F(1/r+1/s)+O(r^(-2)). No explicit onset r is claimed.

## Uniform divided difference

As in [the adjacent crossing theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/fe345013ea031a42c5243f806e7b403e42594348), let y=1/g, t=1/r, u=1/s (so 0<u<t), and let h(t,y) be the simple analytic continuation of the limiting upper pure root z_H on a common neighborhood of t=0 and y∈[2,5]. Write
  h(v,y)=z_H+v a1(y)+v² K(v,y),  K(0,y)=a2(y),
with analytic K and bounded derivatives on a smaller common product neighborhood. Hence the formally continued raw source is
  Xi_r(y)=r(z_H−y)+a1(y)+t K(t,y).
For integer r it represents the actual upper root whenever positive and on the specified gauge range; use the exact phase and the negative derivative at the continued upper root. This continuation is only an auxiliary function of real r.

Set f(v,y)=v K(v,y) and the analytic average
  D(t,u,y)= integral_0^1 f_v(u+q(t−u),y) dq.
No graph integration is involved; this is the fundamental-theorem-of-calculus expression for a scalar divided difference. It is analytic also at t=u and u=0, and D=a2(y)+O(t+u) uniformly in C^1 with respect to y. Since u−t=−(s−r)t u, the exact secant identity is
  (Xi_s−Xi_r)/(s−r) = z_H−y−t u D(t,u,y).
In particular, this equation never divides a remainder by a possibly tiny s−r before proving its cancellation. The right-hand side is strictly decreasing in y for all sufficiently small t, simultaneously for 0≤u≤t, because its derivative is −1+O(tu). Its endpoint signs at y=2 and y=5 are opposite. Thus there is exactly one formal crossing, satisfying
  y_(r,s)=z_H−t u F+O(tu(t+u)).
Here the initial estimate |y_(r,s)−z_H|=O(tu) comes directly from bounded D; plugging it into the Taylor estimate for a2 yields the displayed error. Inverting y gives the asserted gauge expansion. Since F>0, eventually y_(r,s)<z_H and g_(r,s)>g*, uniformly even as s/r→∞. The y derivative of the normalized difference tends uniformly to −1, so the physical raw difference has positive, nonzero g derivative at the crossing.

Both physical branches are indeed strictly positive there. The crossing equation yields the same common raw value in the two exact forms
  Xi_r=a1(y)+t K(t,y)+u D(t,u,y),
  Xi_s=a1(y)+u K(u,y)+t D(t,u,y).
These have no inverse powers of u and equal A+F(t+u)+O(t²), uniformly. Since A>0, both values are positive at all sufficiently large r and s>r. Equivalently y lies inside both moving first-axis thresholds z_H+A/r+O(r^−2) and z_H+A/s+O(s^−2). On their whole common physical domain there is no other crossing by the exact secant identity and strict y monotonicity. For high counts in this gauge range, the all-count phase guarantees that whenever an upper positive branch is present it is this continued branch (near its limiting zero, or at its moving axis).

## Convexity and the ordered crossing pattern

Choose a fixed neighborhood of z_H within (2,5) on which a2(y)>F/2>0 by analyticity and the verified sign at z_H. In this neighborhood,
  partial_r² Xi_r(y) = 2t³ f_v(t,y)+t⁴ f_vv(t,y)
                      = 2 a2(y) t³ + O(t⁴) >0
uniformly for all sufficiently large real r. The auxiliary real-r continuation is strictly convex there. Thus no three distinct sufficiently large integer counts can meet at the same gauge in (.2,.5): any such meeting would lie in the common convexity neighborhood by the uniform pair crossing bound, and three equal values contradict strict convexity in r. This does not speak about triple intersections involving an early count or a gauge elsewhere.

In fact for r<s<q all sufficiently large, the reciprocal-gauge pair crossings are strictly ordered
  y_(r,s) < y_(r,q) < y_(s,q)
and gauge order is reversed. Indeed, inside the common neighborhood strict convexity implies the divided difference for (r,s) is smaller than that for (s,q) at each fixed y, and the (r,q) divided difference is their strict weighted average. Each is strictly decreasing in y and has a unique zero there. The ordering follows by evaluating at the respective zeros. No numerical quantification of the common convexity neighborhood or onset is claimed.

Dependencies: ../adjacent_limit/PROOF.md for the exact analytic normalization and A>0; CRITICAL_FIRST_GAUGE_SECOND_ORDER.md (public db56d98c4accde2bd54ae01fac025b37d384ddab) for F=a2(z_H)>0; exact all-count physical phase to identify the upper positive branch. No new raw grid, moments, or quadrature.
