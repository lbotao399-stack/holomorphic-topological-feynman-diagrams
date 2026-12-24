# Quantitative excess above unit normalized upper curvature

This note concerns only the physical positive-source upper branch of the same even-return family, in the same pinned shared exterior and coefficient-error box. Finite gauge always means above the physical first onset. There is no statement about extending through or below that onset, or interpreting a noninteger count physically.

## Exact identity and the leading finite-gauge correction

Let r be the physical positive integer count, t=1/r, y=1/g, u=y², and h=y+xi/r. Write the exact upper-root equation as F(t,h,u)=0 and use N=F_h, L=F_u/t, M=F_uu/t², K=L/N, and J=(dK/du)/t, where d/du is total differentiation along the physical root. At fixed t, implicit differentiation gives h_u=−tK and

    J = (M−2K L_h+K² F_hh)/N.

Because xi=r(h−y), xi_y=−r−2yK and xi_yy=−2K−4ty²J. From d/dg=−y²d/dy,

    xi_gg = y⁴ xi_yy+2y³ xi_y
          = −2r y³−6y⁴ K−4t y⁶ J.
    C = g³ xi_gg/(2r),      −1−C = t y H,
    H = 3K+2t y² J.

Let h0=h(t,0), K0=K(t,0), J0=J(t,0). The simple pure root and analytic implicit function in u imply that, at fixed physical count and fixed allowed exterior,

    −1−C = 3t K0 y + 5t² J0 y³ + O(y⁵).

In compact coordinates p=y/h, x=1/h, the relation y=p h(t,y²) gives

    y = h0 p − t K0 h0² p³ + O(p⁵)
    −1−C = 3t K0 h0 p + t²(5J0 h0³−3K0² h0²)p³ + O(p⁵).

In particular the leading deviation is linear, not quadratic, in p. The archived upper response gives 13/500<K0<39/40. The small-p coefficient is strictly positive, while C=−1 at p=0 by continuity. The remainders stated here are fixed-count and fixed-exterior; they are not silently required to be uniform.

## Agreement with the compact signed checker

Let G be the positive coefficient of A7 in F. Replacing any derivative Q by GQ−Q_A7 F cancels the common A7 and ERR_7_0 contributions; on F=0 this replaces Q by GQ exactly. The scaled starred quantities d,l,m,b,c then equal GN/h¹³, GL/h¹², GM/h¹⁰, G L_h/h¹¹, G F_hh/h¹² respectively on the root. With d<0 and

    S = 3l d² + 2t p²(m d²−2b l d+c l²),    Z=S/d²,
    C+1 = t p S/(-d)³ = t p Z/(-d),
    H = −x S/(-d)³ = −x Z/(-d).

Thus positive physical margin and negative exact checker controls are the same assertion after positive normalization. A tight value of C is not obtained by subtracting interval enclosures for −1 and C. For quantitative replay, if a retained root box has Z≤−m0, −d≤D0 and x≥x0, with m0,D0,x0>0, then H≥x0 m0/D0. Where the checker instead reports the auxiliary ratio S/(-d)³ itself, multiply its strict negative upper bound by the exact positive x lower bound. Printed approximate decimals are not proof of a rational bound.

## Explicit all-gauge count-tail lower bound

In the public [five-slab tail certificate](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/6887df1d9461cc56faa321bc535c78a2a3c55d7d/certificates/ht-even-return-all-count-gauge-curvature/UPPER_NORMALIZED_SHIFTED_CURVATURE_TAIL.md#five-slab-tail), the entire physical upper gauge range at these counts lies in the joined exact y slabs. In slab i the certified rational estimates K>k_i, J>j_i and y≤Y_i give

    H > 3k_i + 2 Y_i² j_i/r.

The intervals, including the actual physical onset cap, and the correlated coefficient ranges are those of that certificate. The rational table alone implies H>39/500 once r≥4138. Indeed the exact sufficient slab thresholds (−2Y_i² j_i)/(3k_i−39/500), with positive denominators, are

    9000/13, 100000/39, 120000/29, 4050, 3645.

Their maximum is 120000/29<4138. Thus at all finite physical upper-branch gauges for every integer r≥4138,

    −1−C > 39/(500 r g).

This threshold is sufficient, not a proven optimal threshold for that numerical constant. The simpler sufficient threshold 4470 follows from the weaker argument 3k_i+2Y_i² j_i/r>3k_i/2. Even at r≥2235 the five rows give H>3/74500, with the fourth slab minimizing the common lower bound at r=2235. The [independent replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/6887df1d9461cc56faa321bc535c78a2a3c55d7d/certificates/ht-even-return-all-count-gauge-curvature/SHIFTED_REPLAY.md) certifies the pinned five-slab checker. No new computer-assisted proof is used here.

The numerical coefficient is not extended to smaller counts. The [all-count sign certificate](README.md) remains strict there without claiming that numerical margin.
