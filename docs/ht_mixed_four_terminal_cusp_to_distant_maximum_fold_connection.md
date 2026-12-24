# Global identification: the cusp maximum fold is the named distant branch

Let (b_c,t_c,xi_c) be the previously enclosed actual triple near (2.9697720131,.7788169499,−1.4788902768), and b_end∈(280,300) the algebraic t=0 endpoint of the independently tracked distant maximum fold. The **maximum side of this cusp and the named distant maximum fold are the same connected analytic fold graph for every b_c<b<b_end**. The graph approaches the actual triple as b decreases to b_c and the stated pin-boundary endpoint as b increases to b_end. No identification of the cusp minimum side with the separate minimum-fold ratio turn follows.

## Correct physical normalization and interval certificates

The raw jth rectangular weight is (1−t)V_j(1−x,t/b)[2/(1+b)]^j and multiplies sqrt(1−qx), where q=(1+1/b)t/(1+t). The common inverse-three-halves kernel requires the raw coefficient multiplied by (1−qx)^2; the checker asserts this symbolic identity against the separate shifted-power route. Put z=1/b, k=t/(1+t), F_0=b^(-2) mathcalH/sqrt(L(0)), G=e^(−xi)F_0, and F_s=sF_0 for s=96(1−z)(1−k)^3>0. Introduce the tested polynomials D=F_s,xi−F_s and DD=D_xi−D so G' and G'' have their respective signs. The pin derivative sign of F_0, or of F_0,xi−F_0, is tested by (1−k)∂_k+3 acting on F_s or D respectively.

For P=F_s or D, the sign of the corresponding physical direction (∂_b−3/20 ∂_t) is checked after multiplying by positive (1−z)s. The exact operator on P is
−z²(1−z)P_z − z²P − (3/20)(1−z)(1−k)²P_k − (9/20)(1−z)(1−k)P.
This follows directly from z_b=−z², k_t=(1−k)² and differentiating the normalization s. Multiplication by e^(−xi) preserves each direction sign.

The exact centered tilt expansion writes the common kernel as .7^(-3/2) times (1−y)^(-3/2), y=(qx−.3)/.7. All boxes have 0≤qx<.6, hence |y|≤3/7; the omitted multiplicative constant .7^(-3/2) is positive and pin-independent. Degree-59 tilt and degree-28 phase series are assembled using the exact arcsine and uniform moments. Explicit geometric tails are bounded after differentiating: for the tilt the absolute coefficients are at most 2m+1 and the derivative tail uses m(2m+1); q and its first pin derivatives are bounded on the charts. The exact raw numerator bounds sum to less than 15000 before the positive denominators, and the displayed coarse guard covers the whole source and the tested phase/pin derivatives. Both corrected-kernel replays use an absolute guard 10^(-6), with integer tensor Bernstein conversion and strict rational signs.

## The stationary-inflection threshold

Throughout b∈[2.965,3.25], t≤.8 we have C>0 and strictly decreasing pushed density. Thus G'' has exactly one simple crossing from positive to negative; call its phase I(b,t). It is analytic, and G' has its global maximum at I. Let A(b,t)=G'(I(b,t)). The first certificate covers the following six overlapping threshold fences, using columns (b interval; t interval; I bracket):
- [2.965,3.015]; [.768,.782]; [−1.65,−1.33].
- [3.015,3.06]; [.759,.773]; [−1.65,−1.36].
- [3.06,3.11]; [.749,.765]; [−1.67,−1.37].
- [3.11,3.16]; [.739,.755]; [−1.67,−1.39].
- [3.16,3.21]; [.729,.745]; [−1.68,−1.41].
- [3.21,3.25]; [.720,.734]; [−1.66,−1.44].

In each fence, curvature has positive and negative signs at the left and right phase brackets. The lower pin edge has G'<0 throughout that phase bracket; at the upper edge one interior phase has G'>0. One bulk sign certificate over the union proves G'_t>0 and both (∂_b−3/20 ∂_t)G>0 and (∂_b−3/20 ∂_t)G'>0. Since G''(I)=0, A_t=G'_t(I)>0 and A_b=G'_b(I). The endpoint signs and overlapping pin fences therefore produce a unique analytic threshold t_g(b) with A=0 across the full ratio interval. Moreover t'_g=−A_b/A_t<−3/20. At the cusp ratio this is exactly t_c, by the certified triple and the first fence uniqueness.

Let H_g(b)=G(b,t_g(b),I(b,t_g(b))). On the threshold G'=0, so the moving phase term drops out. The second certificate proves G_t<0 on the entire wide phase box [−1.68,0] for t∈[.72,.8]. Therefore
H'_g = G_b + t'_g G_t > G_b − (3/20)G_t > 0.
Since H_g(b_c)=0, every b>b_c in the bridge has strictly positive threshold height.

## Unique maximum crossing and exact gluing

For t immediately above t_g and within its fence, A>0 by the strict derivative bound. From each fence's upper pin edge up through t=.8, the second certificate proves G'>0 at a fixed interior phase of its I bracket. Hence a unique strict local maximum exists throughout t_g<t≤.8. Inside the threshold fences its phase is to the right of I, hence strictly above −1.68; above them it is to the right of that fixed positive-derivative phase. A further exact test gives G'(0)<0 across the wide box, so the maximum stays inside (−1.68,0). Its height is analytic and strictly decreasing in t, since the phase term drops out and G_t<0 there. It starts at the positive threshold height. At t=.8, the right-end tangent from phase 0 evaluated back at −1.68 is strictly negative by the exact test. Because the source is concave from its maximum to phase 0 and that tangent decreases, this bounds the maximum strictly below zero. There is therefore exactly one analytic maximum-fold crossing at each b_c<b≤3.25.

At b=b_c the threshold height is zero and all these maximum heights are strictly negative above the threshold. Compactness and continuity then force the maximum-fold crossings to tend to (t_c,xi_c) when b decreases to b_c: any subsequential t-limit above t_c has negative height, and at t_c the unique stationary phase is xi_c. This identifies precisely the local maximum side of the actual triple. At b=3.25 the new t interval and the previous distant branch chart [.731,.798] overlap (the new threshold is below .734); uniqueness of the stationary maximum gives the same height on the overlap, and strict decrease with the opposite edge signs makes the zero heights coincide. This glues the analytic cusp-side graph to the already verified graph through all 3.25≤b<b_end. No numerical tracking or unmatched endpoint proximity is used.
