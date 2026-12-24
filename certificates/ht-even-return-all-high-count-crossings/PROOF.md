# Explicit high-count onset for all-pair crossings

For all integer s>r≥60,000, the fixed-exterior upper positive-source branches cross exactly once on their common domain in g∈(.2,.5). The crossing is transverse, is at g>1/z_H, and lies in |1/g−z_H|<3.172×10^-6. No three branches with r≥60,000 intersect on that gauge interval. This is a conservative sufficient count, **not** an estimate of the first count at which the result holds. Loop count is 8+2r.

Use the exact source normalization, analytic extension H(t,h,y), and notation of [ALL_PAIR_LIMIT.md](ALL_PAIR_LIMIT.md), with t=1/r, u=1/s, y=1/g. Independently accepted exact data give 3.63151<z_H<3.86287, 7.72149<h_t(0,z_H)<19.58567, and 5.380<h_tt(0,z_H)<36.070. These follow from the exact adjacent scalar audit and the independently accepted fixed critical second-order proof, with hashes pinned in check.py.

## Global real rectangle and quantitative implicit continuation

On [0,1/4096] × [3.63151−1/32,3.86287+1/32] × [2,5] in (t,h,y), the checker bounds all first, second and third partial derivatives of H by exact affine Bernstein. All coefficients are correlated signed primitive forms with dyadic-outward input bounds. In particular H_h≤−3572 and |H_t|≤145809. At t=0, H=z-polynomial independent of y, with simple zero z_H. Since (1/4096)·145809<3572/32, integration of partial derivative bounds along coordinate lines guarantees H(t,z_H−1/32,y)>0>H(t,z_H+1/32,y) over the entire t,y chart. There is a unique smoothly continuing implicit solution h(t,y) in this interval, and no boundary escape. The usual first, second and third implicit differentiation rules, applied with H_h bounded away from zero, give the verified global ceilings
  |h_tt|≤22833, |h_ty|≤11, |h_tty|≤11956,
and |h_y|≤8/3572. The script gives each sufficient formula directly. Bounds pertain only to this continuation, whose noninteger parameter is not a physical graph.

Let f(v,y)=(h(v,y)−z_H)/v−h_t(0,y), with removable value at v=0. Then
  f_v(v,y)=∫_0^1 q h_tt(qv,y) dq.
For the all-pair secant, D(t,u,y)=∫_0^1 f_v(u+q(t−u),y)dq, so |D|≤22833/2 and |D_y|≤11956/2 on the global chart. With t≤1/60000 the exact secant z_H−y−t u D is strictly decreasing, has opposing endpoint signs at y=2,5, and locates the unique formal crossing within eta=1/200000 of z_H; the sharper displacement bound is 22833/(2·60000²)<3.172×10^-6. These estimates are uniform down to u=0; no aspect bound on s/r enters.

## Positive curvature and physical identification

On the critical strip |y−z_H|≤eta, bootstrap |h_t|<20 and |h_tt|<42 up to t=1/60000. At t=0 they follow from the two exact inputs and the global h_ty and h_tty estimates. Under the bootstrap, implicit differentiation with those improved two bounds and the same exact H-partial bounds gives |h_ttt|≤294908 (the unrounded rational bound is used). The exact numerical margins at the first possible exit are strict: h_t>7.72073, h_t<20, and 0.40510<h_tt<41.04490<42. Thus neither exit can occur and h_tt is strictly positive uniformly on this strip for the entire t interval. The real auxiliary raw source obeys Xi_rr=t³ h_tt>0 there: this exact derivative identity follows twice differentiating r·[h(1/r,y)−y].

In the strip, positivity of h_tt makes D>0, so y_cross<z_H; positivity of h_t then gives h(t,y_cross)>z_H≥y_cross and likewise with u. Both sources are strictly physical and on the downward upper branch. To identify all common-domain physical upper roots in this gauge range, the known all-count phase gives one high axis entry in y∈[2,5] and no low entry there. The diagonal root of h(t,y)−y identifies it: strict |h_y|<1 and h(t,y)∈(z_H−1/32,z_H+1/32) give exactly one such point in [2,5]; at it H(t,y,y)=0 and the derivative in y is negative. Hence throughout the common domain the upper roots agree with the positive continuations, not just at the displayed crossing. Strictly decreasing secants exclude additional crossings. All pair crossings within this range are in the common critical strip, where strict real-count convexity for r≥60000 excludes any triple of equal raw values at a fixed y. The earlier strict pair crossing order follows as before.

Replay `PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -` from this folder (one scalar-only CPU, several seconds). No raw grid, moment build, or quadrature.
