# Sharp unweighted orbit balance gives a true compact cancellation criterion

Keep the actual normalized E−A permutation sum Σ B_i U_i on its same positive reference owner. Write P=Σ(U_i)_+ and N=Σ(−U_i)_+. Universally for all axial triples,
 P ≥ 2N.
The constant is sharp as an unweighted score relation and does not depend on bounds of geometry, beta, or placement.

## Exact score certificate

Order the three axial coordinates and subtract a common shift, writing them as 0,a,a+b with a,b≥0. The middle score U_2 is nonnegative because its absolute midpoint detuning is at most half its opposite axial gap, hence cosh X cosh Y≤cosh(3|Y|/2). Thus only the two extremes can be negative. To prove P−2N≥0 it suffices to prove U_1+U_2+U_3 plus each possible subset of the two extreme scores is ≥0 (the sum of the negative scores is the minimum over those subsets). The case of empty subset already follows from Jensen.

For the three other subsets the coefficients are (2,1,1), (1,1,2), (2,1,2). Set u=e^(a/2)=1+x, v=e^(b/2)=1+y, so x,y≥0. Multiplying each expression by 4u³v³ makes it a polynomial. For (2,1,1) and (1,1,2), direct binomial expansion in x,y gives all coefficients nonnegative. For (2,1,2) the only negative coefficients are −8 xy and −10 x²y². They are grouped into 4(x−y)²+5(x²−y²)², leaving all other coefficients nonnegative. The attached standalone exact integer script constructs these polynomial expressions from four exponentials per product cosh, and checks this coefficient certificate without numerical fitting. At a=0 and b↓0 the three scores are b²/2,b²/2,−b²/2 plus terms O(b⁴); thus P/N→2 and the universal factor cannot be increased.

## Same-owner residual inequality

For the actual coefficients B_i=cosh(t_i)^(1/2) exp(D_i/2)J_k(exp(−2D_i)), let B_+=min over positive-score sites and B_−=max over negative-score sites. If no site has negative score the result is immediate; otherwise
  Σ B_i U_i ≥ P B_+ − N B_− ≥ P(B_+−B_−/2).
Hence the actual regular upper, after the same permutation average, can be charged to at most P[B_−/2−B_+]_+ times the unchanged positive reference. This is a different exact bound from the discordant covariance charge and can be intersected with it pointwise. In particular every invariant compact owner with B_−≤2 B_+ (or more conservatively max B_i/min B_i≤2) has nonpositive regular score irrespective of the sign of every covariance pair.

A concrete positive-measure k1 core is any true shape with D_max−D_min≤1/4 and all |t_i|≤1/2. Actual log f_1 slope is at most 2, and log cosh t≤t²/2, so log max(B_i)/min(B_i)≤1/2+1/16=9/16<log2, proved by the simple exponential Taylor upper in the checker. This condition is on true side spread, not absolute side length or an axial sign wedge, and is invariant under all site permutations and anchor reflection. It also demonstrates the contrast with the negative-transverse example, whose limiting middle/outer weight ratio lies outside the safety threshold. This is a local-orbit sign/compact residual criterion only: no estimate of the mass of the core or the remaining complement, and no whole endpoint change, is asserted.
