# Global classification of the finite-pin constant for every b/a>1

For the named separated middle matched source, set b=b_original/a>1, t=b_original/c_original∈(0,1). The finite-part constant C has exactly this sign classification:

- If 1<b<7/5, there is exactly one simple crossing, from **negative to positive** as t increases.
- If 7/5≤b≤b_C≈1.53320257820844, C is strictly positive at every finite pin.
- If b>b_C, there is exactly one simple crossing, from **positive to negative** (the prior unbounded theorem).
  
This note proves the two missing lower strips and thereby closes the classification. It does not assert global source-root counts, nor that a nonmonotone density has only one sign change at every b below the separate monotonicity threshold.

## Lower crossing, 1<b<7/5

Use the already derived exact sign rule sign(C)=−sign(F), where F=A+B m, with A,B the rationally extracted polynomials in the unbounded crossing note, and m is the arcsine tilted mean at q=(b+1)t/[b(1+t)]. Denote D_t=−A_t B+A B_t, r=−A/B wherever B≠0, and set h=b−1, y=(1−t)/h. For the scaled region 0≤y≤3 the exact tensor Bernstein certificate on (h,y)∈[0,2/5]×[0,3] gives minimum coefficient 640 for
[8(1+t)(b−t)D_t−(b+1)B²]/h⁴
after t=1−hy; this expression is polynomial after the displayed h⁴ division. Since m_t≤q_t/[8(1−q)]=(b+1)/[8(1+t)(b−t)] by covariance, r_t>m_t throughout that physical scaled region whenever B≠0.

For the earlier region y≥3, necessarily h≤1/3 and t=(1−3h)u, 0≤u≤1. The exact Bernstein coefficients of A+B/2, A+B and B are all nonnegative on (h,u)∈[0,1/3]×[0,1], each with positive interior coefficients. Here m lies in [1/2,1], so F>0 in the interior and C<0. Both F endpoint bounds remain strictly positive at u=1: after h² division the lower-sided polynomial for m=1/2 is (9h³−69h²−110h+72)/2 and the m=1 endpoint is −8(12h²+9h−16), both strictly positive over the given h range by exact coefficient checks. At u=0 use F(0)=−3b(b+1)(5b−7)/2>0. The h=1/3 edge gives the same t=0 value. Consequently no crossing occurs in the earlier region, and its interior has B>0. At the join y=3, B cannot be zero: the strict scaled derivative estimate would imply A B_t>0, and B_t<0 as below, contrary to F=A>0 there.

The polynomial −B_t has nonnegative tensor Bernstein coefficients on [1,7/5]×[0,1], with at least one positive entry, so it is strictly positive in the interior. Also B(0)=b(b+1)(7−b)>0 and B(1)=−4(b+1)(b−1)²<0. There is exactly one zero of B, lying in the scaled late region. At that pole D_t=A B_t>0 by the strict certificate, so A<0 and C>0 there. In the late positive-B portion, r−m increases strictly; it is negative at entry (earlier F>0, or F(0)>0 if t=0 is already in the scaled region) and positive approaching the pole. It thus has exactly one simple zero and C changes from negative to positive there. On the negative-B portion r−m is also strictly increasing, but collision C is positive: m((b+1)/(2b))>b/(b+1) for all b≤7/5, using monotonicity in b and the exact series check at b=7/5. Consequently the sign stays C>0 throughout that portion. The apparent rational pole is not itself a zero.

## Compact positive strip, 7/5≤b≤3/2

For t≤1/20, use B≥0 (exact tensor Bernstein). For the tilted arcsine measure g=(1−qx)^(-1/2), covariance and the Lipschitz bound for g give
m−1/2 ≤ q/[16(1−q)^(3/2)] ≤ q/[16(1−q)^2].
Indeed the covariance of x with a Lipschitz g is at most Lip(g) Var_arc(x), Var_arc=1/8 and E_arc g≥1. Here q≤q_up=(12/7)t/(1+t). Form U=A+B[1/2+q_up/(16(1−q_up)²)], so F≤U. The tensor Bernstein certificate after writing U−F(0) as t times a rational function has strictly negative numerator (maximum coefficient −2739393/64000) and positive denominator. Since F(0)≤0, this proves F<0 for t>0 in the small-t range. On the 19 remaining contiguous intervals [k/20,(k+1)/20], k=1,…,19, obtain lower and upper bounds for m via its positive exact series at the two extreme q values determined by monotonicity in b and t. Round outward to 1/100000 and apply tensor Bernstein directly to A+B m_lower and A+B m_upper; all upper coefficients are negative on each panel. This checks F<0 over the entire compact strip, including t=1.

## Endpoint scaling of the lower crossing

As b↓1, put t=1−hy with y fixed. The exact q obeys 1−q=h(1+y)/[(1+h)(2−hy)], so m→1. This last limit needs no delicate elliptic asymptotic: the normalizing tilted integral diverges as q↑1, while the same integral weighted by 1−x stays bounded. The reduced coefficient limit is F/h²→4(3y−1)(y+1). Evaluating at fixed y on either side of 1/3 and using the already proved unique crossing gives (1−t_*)/(b−1)→1/3.

As b approaches 7/5 from below, the lower crossing exits via t=0. At (b,t)=(7/5,0), F_b=−126/5 and F_t=−476/125 exactly (m_q(0)=1/16). The implicit-function theorem gives t_*=(225/34)(7/5−b)+O((7/5−b)²), and uniqueness identifies the local branch with the global lower crossing. None of these statements assumes a direct coincident-pin h limit.
