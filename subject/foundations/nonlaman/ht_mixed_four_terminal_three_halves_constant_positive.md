# At b/a=3/2 the finite-part constant is strictly positive at every separated pin

At ratio b/a=3/2 and normalized t=b/c∈(0,1), the stripped finite-part constant C(t) in the pushed source density is strictly positive, also at the two endpoints by continuity in the stripped normalization. Thus there is no finite pin where this term crosses zero. Combined with the separate all-finite-pin density-sign theorem, this gives exactly one pushed-density sign change and one simple real inflection of G=e^(−ξ)Hhat for every finite separated pin at this ratio. This is not a root count for H or an h-variable order claim.

Set L=(3+3t−5tx)/(3−2t), Y²=x(1−x)L and M_i=∫₀¹ x^i dx/Y. The rational density numerator A of the prior phase pushforward gives C=Fp∫ A dx/Y, because the separate endpoint algebraic term B/Y has no finite constant. Reduce A at s=0 by the exact derivative Pq'+P' q/2, P=x(1−x)L. Remove poles at x=0 and the root of L, then reduce polynomials to degree at most 1. At x=0 the boundary primitive Yq has only half-integer powers and no constant, so the same finite-part convention applies; at x=1 it vanishes. The exact result, after stripping the positive normalization used in the preceding density theorem, is
C(t)=5[ A_p(t)M_0+B_p(t)M_1 ]/[384(2t−3)],
A_p=3(13t²+26t−35), B_p=(t−11)(17t−15).
The exact replay obtains these coefficients from the actual finite rectangular weights, not from a fit.

Let m=M_1/M_0. Under the arcsine expectation the weight is proportional to (1−qx)^(-1/2) with q=5t/[3(1+t)]. Thus m≥1/2 and is strictly increasing in t: its q derivative is the covariance of x with x/[2(1−qx)] under that tilted probability, strictly positive. The exact test m(15/17)<3/5<m(19/20) follows by rational sums through n=150 with coefficients a_0=1, a_(n+1)=a_n q[(2n+1)/(2n+2)]²; M0 sums a_n and M1 sums a_n(2n+1)/(2n+2) after removing their same scale. Both positive omitted tails are bounded by a_151/(1−q). Numerically these are about 0.59226 and 0.60086, but the replay compares rational bounds to 3/5.

For t≤15/17, B_p≥0, hence A_p+B_p m≤A_p+3B_p/5, a convex quadratic strictly negative at t=0 and t=15/17. For 15/17≤t≤19/20, B_p≤0 and m≥1/2, so use the convex quadratic A_p+B_p/2; both endpoints are strictly negative. Finally for 19/20≤t≤1, B_p<0 and m>3/5, so A_p+B_p m<A_p+3B_p/5, nonpositive by convexity (negative at 19/20 and zero at t=1). The numerator therefore stays strictly negative all the way through the normalized endpoints. The denominator 2t−3 is negative, proving C>0.

All sign statements are for this b/a ratio and the named separated finite middle-threshold normalization. They need not agree in neighboring b (the older b=2 case has a crossing), so no two-dimensional general sign phase diagram follows.

