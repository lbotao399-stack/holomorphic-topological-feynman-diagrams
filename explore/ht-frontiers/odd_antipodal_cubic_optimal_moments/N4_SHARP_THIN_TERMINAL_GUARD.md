# Explicit thin terminal negativity for c≥.994

For the actual divided symmetric N4 finite part f=9J₅−J₃, prove f(c)<0 throughout .994≤c<1. Reuse the exact convergent chart decomposition from ht_n4_explicit_thin_endpoint_negative_guard.md. Its correction in f is (4−9/(2c²))/(d²√(c(1+c))), d²=1−c², so it is at most −7/(20d²) on this interval since the numerator is ≤−1/2 and √(c(1+c))≤√2<10/7.

## One-sided sharp bounds for the convergent terms

Write J_(2s+1)=B_s−4a_(2s−2)/[(2s−1)d²], with a_j=g_s^(j)(c)/j!. The residual for s=1 is nonnegative for 0<x<c by convexity of g₁. For x≥c the negative residual part is bounded in magnitude by g₁(c). Using H₁≤2 and the kernel 1/x would give −B₁≤2g₁(c)/c²; a tighter pointwise bound suffices here: since z=d²/(x²+d²)≤1−c² on x≥c and on c≥.994, H₁(z)≤1+(H₁(1)−1)z≤1+z. Thus −B₁≤(1+d²)g₁(c)/c²<1. This last inequality is immediate from c≥.99, 1+d²<1.02 and √(c(1+c))c²>1.37.

For s=2 and 0<x<c, the Taylor residual is nonnegative, since g₂''=(3/4)v^−5/2(1+v)^−1/2 is completely monotone and all higher even Taylor coefficients are positive. On x≥c the residual is nonpositive: g₂(c+x)/2≤x/2+1.38 from g₂(v)≤v+3/2+1/(2v); g₂(c)>2.8 and a₂≥3/(8√2)>1/4; finally x/2−x²/4≤1/4. So the entire far B₂ may be dropped from its upper bound.

In the inner 0≤x≤c/2 use H₂≤1. The first positive divided Taylor coefficient gives 2a₄(c) arcsinh(c/(2d))≤2a₄(c)log(2/d), using c≤1, d<1. For higher n in the inner positive Taylor residual use additionally (x²+d²)^−1/2≤1/x, so their contribution is bounded by
2g₂(c)c^−4 Σ_(j≥3) co_(2j) 2^(4−2j)/(2j−4),
where co are the normalized Taylor coefficients already used in the compact checker. Sum j=3,…,15 directly and use |co_n|≤8(4/3)^n (Cauchy at radius 3/4) for j≥16. The code's geometric tail drops the remaining denominator, giving a valid positive bound.

In the middle use u=t/√2, x=c(1−u²), t∈[0,1], so the directed upper integrand is 2√2 c (u R₂)/x^5 with R₂ the unsubdivided s=2 Taylor residual. This follows by positivity, H₂≤1, the 1/x kernel upper, and the same square-root-cancelling endpoint substitution as the original chart. Direct interval evaluation encloses this function on all 1024 equal t panels and a single c box [.994,1]. No domain sampling assumption or power-series asymptotic substitutes for this guard.

Thus t=d² obeys t[f(c)+7/(20t)]≤t[1+9(2a₄^up log(2/√t)+R_inner^up+R_middle^up)]. This right-hand upper expression is increasing in t up to t₀=1−.994²; differentiating t log(2/√t) gives log(2/√t)−1/2>0. The directed value at t₀ is at most 24039944835748201604276748069/2^96<7/20. Therefore f<0 uniformly. This extends the earlier tiny analytic thin interval; it is not a global post-root count by itself.

## Exact standalone replay

ASCII LF, no final newline,  Only the exact directed upper is used to decide the sign.

Run the neighboring `node check_N4_sharp_thin_terminal_guard.cjs`. Independent cold replay reproduces the strict bound used to cover c≥.994.
