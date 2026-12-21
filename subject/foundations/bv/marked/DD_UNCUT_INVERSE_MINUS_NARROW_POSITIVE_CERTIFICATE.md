# Second actual original DD narrow sign: positive inverse moment for E−2J

For the original named compensated DD core (N,D,N,D,D,N), DD ear and N,N,D exterior, with original exterior tents and zero-centered Gaussian at old terminal 1, the fully native signed Mellin coefficient satisfies
  m_−(−1/2)=E_inv−2J_inv > .00486.
Together with the separately certified m_+(−1/2)>.00058, both original named tents are thus strictly positive in the calibrated active orientation for all sufficiently narrow finite L/A. Both are also positive in the proven interval L≥A. No sign on the intervening widths and no absence/existence of crossings is inferred. This is not positivity of the mixed term.

The active exact lower E_inv>.026200 is in the two prior active replays. It suffices to prove J_inv<.01067, which is established below through the same exact angular primitives and 36864 positive native rectangles as the companion plus proof, but with a **new mandatory Wick subtraction**. No Gaussian, auxiliary Gamma or signed angular sampling is used.

## Retaining the physical Wick cancellation in each ratio wedge

At a fixed strict native shape t,r, let b be the endpoint covariance, l=1−t, and w the smaller ratio, w∈[0,1]. At each absolute ratio sign pair the bare and Wick pieces have sign b; their magnitudes are positive radial integrals with the **difference** of the Gaussian factors. Write this difference as its positive interpolation in precision, which inserts x_rad² and leaves radial Gamma shape two before the actual ear factor. For w=|y/x| in the reciprocal wedge, x is the radial denominator and the ear sum is an increasing function of |x|. Thus under the ear-weighted radial law E[x²]≥16/k where k is the interpolated Gaussian precision in exponent −k x²/8. The maximum of the two physical wedge precisions over the entire angular interval is bounded by
  k_max=4 max(1,l²+1/r).
Indeed k_± are convex quadratics in w; at w=1 the two endpoint values are 4 and 4(l²+1/r); at w=0 the two values are t²+1/r and (1+l)²+1/r. The latter is below that same max: if its value exceeds 4, then 1/r>4−(1+l)² and subtracting it from 4(l²+1/r) gives 3/r+3l²−2l−1≥8(1−l)>0.

Hence on b≥0 the reciprocal adverse J may use its bare envelope multiplied by (1−16l/k_max)_+. Apply this **only** in the region of standardized u≥1/d_lo, where physical |x/y|=du≥1 for every shape in the box. On the ambiguous region 1/d_hi<u<1/d_lo use the original uncorrected reciprocal angular envelope; this is necessary for validity. In the exact reciprocal angular primitive the new subtraction is (1−h)c_m/d_lo ∫₀^(d_lo) v Δ1(v)dv, where h is a directed upper on that Wick-reduced multiplier, with the same notations as the companion replay.

In the direct wedge w=|x/y|≤1, the ear difference A(X)=fλ((1+w)X)−fλ((1−w)X) has X² A(X) increasing for X≥0: use A(X)=X∫_(1−w)^(1+w) f'_λ(sX)ds and monotonicity of X³f'_λ(sX). Thus under Gamma shape two weighted A, E[X²]≥8/k (compare to Gamma shape one by the increasing multiplier X² A). Wick uses x²=w²X², so on w≥1/2 the Wick/bare ratio has lower 2l/k_max. This is guaranteed only on standardized u∈[.5/d_lo,1/d_hi], or empty if endpoints are disordered. Via angular inversion its bare subtraction is on v∈[d_hi,2d_lo]. Dilute the subtraction by factor .8, since the step angular cap on this band is at least .8; this avoids subtracting a full correction from an already tightened ear cap. All correction subtractions are from the positive q-envelope integrand on the exactly indicated ranges, not from an unrelated integral.

For b<0 the adverse J is Wick minus bare, so retain the complementary subtraction: A(X)/X is decreasing for either wedge (the f' integral for a difference, or f(cX)/X for sums), hence the ear-weighted Gamma mean E[X²]≤20/k by comparing to Gamma shape 5/2. Both ratio precisions are ≥4/P (marginal variance P of y, and α≤P for x), and the direct wedge has the further w²≤1 factor. Thus T/B≤5lP in both wedges and the Wick-only envelope can safely be multiplied by (1−1/(5lP)_ub)_+. These comparisons are before the common positive Gamma p average; they remain true after it.

## Additional safe improvements in the shape and angle envelopes

The same native phase upper incorporates Φ(ξ)=ξ^(3/2)G(ξ) and the convex chord for G, with G(ξ)/G(1)≤1−c(1−ξ), c=43/75. Since ξ^(3/2)≤ξ(1+ξ)/2 and ξ=t+l v≥t, their product is bounded by
  1−[1+t(1/2+c(1+t)/2)](1−ξ).
Indeed expand 1−ξ(1+ξ)(1−c(1−ξ))/2 and bound its remaining coefficient below by the t endpoint. The stronger factor simply replaces c in the prior K phase correction; use t_lo for a directed lower on the coefficient of the subtraction.

For the angle cap on the direct wedge, the exact pointwise maximal inverse-ear amplitude after optimizing λ is, as a function of c0=[(1+w)/(1−w)]^(1/3)≥1,
  sqrt[(c0+1)^3(c0^3+1)/(c0²+c0+1)^3].
It increases with w: in a0=c0/(1+c0)^2 it has square (1−3a0)/(1−a0)^3 decreasing in a0, and a0 decreases in c0. Consequently the direct cap .8 is valid on w≤.5 (bound c0≤29/20), and .85 on w≤.75 (bound c0≤2); use 1 above until the physical wedge boundary. These caps produce exact nested low-angle subtractions. The reciprocal cap remains 1.555 bare/1.64 Wick, divided by w. For the positive Gaussian angular envelope, use denominator q_hi as before but replace the separate numerator factors by the exact maximum of q sqrt(1−q²) or q(1−q²)^(3/2) on the interval. In q² these are maximized at 1/2 and 1/4 respectively; choose the clipped critical point and use directed arithmetic. This is why the replay's scale has the stated square-root ratio rather than the older bare ratio to a power for the Wick case.

## Final directed arithmetic and physical conclusion

Use the same native shape coordinates, dyadic domain, directed elementary angular primitives and omitted strips as in DD_UNCUT_INVERSE_PLUS_NARROW_POSITIVE_CERTIFICATE.md. The stronger positive angular comparators above are integrated analytically on each rectangle, not on additional angular nodes. The native lower/upper strip estimate <1/8192 is unchanged; the comparator before the new subtractions is bounded by two everywhere. The dedicated executable DD_UNCUT_INVERSE_MINUS_NARROW_CERTIFICATE_REPLAY.js gives directed interior outputs
  Wick adverse on b<0: <1241/10^6 (computed upper .0012407974693262873);
  bare-with-mandatory-Wick-subtraction adverse on b≥0: <9305/10^6 (computed upper .009304300926874561).
The printed decimals are explanatory only; the replay checks rational outer inequalities by downward rounding. Thus J_inv<(1241+9305)/10^6+1/8192<.01067. Together with E_inv>.026200 this gives the displayed m_− lower. The original physical narrow expansion K_−(L)=(√π/4)m_−(−1/2)(L/A)+o(L/A) now signs the individual original label, not just the pair average. All previous exact constant and L≥A statements remain separate.
