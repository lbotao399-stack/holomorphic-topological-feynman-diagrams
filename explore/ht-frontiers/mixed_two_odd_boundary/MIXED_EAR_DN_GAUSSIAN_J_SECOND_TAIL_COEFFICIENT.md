# Positive second-tail coefficient of the normalized renormalized Gaussian equality slope

For the original fixed a=−1 Gaussian and normalization in MIXED_EAR_DN_GAUSSIAN_RENORMALIZED_J_SECOND_TAIL.md, the exact coefficient satisfies
\[
0.326<Q_\infty<0.541.
\]
In particular the native normalized equality finite-part integrand j(b)>0 for every b≥10^8, in contrast to the established negative compact bin 0<b≤3/10. This does not sign the total J, the tail starting at b=1024, or the physical finite-width derivative.

Use s=√L, y=2θ−1 on the reflected half, Q=s²/[s²+(1−y²)/4], x=y√Q, and h(z)=∫₀ᶻe^(−u²)du. The exact paired formula for the minus plateau derivative minus the value is
\[
(U_0^-)'(1)-U_0^-(1)=\int_0^\infty\int_0^1 e^{-4s^2}
\left[(1+8s^2)(3y+y^3/4)h(x)
 -(2+9y^2/2+y^4/4)\sqrt Q e^{-x^2}\right]\,dy\,ds.
\]
Indeed Fhi³−Flo³=3y+y³/4 and (1+y)Fhi³+(1−y)Flo³=2+9y²/2+y⁴/4. The reflected angular Jacobian 1/2 cancels the radial dL/√L Jacobian 2. This calculation uses the true minus sign in the differentiated h contribution, not absolute substitution.

Run the standalone adjacent MIXED_EAR_DN_GAUSSIAN_J_SECOND_TAIL_COEFFICIENT_REPLAY.js with Node. Its 128×128 rational fixed-point boxes cover [0,2]×[0,1]; observed accumulators −1328571549577 and 160848341815, denominator 16384000000000, factor of two for area. Direct integer comparisons prove the compact part in [−.163,.020]. Every variable endpoint is exact on the 10^9 lattice. Q is increasing in s,y; multiply nonnegative angular factors at their endpoint extremes before subtracting. Each square root uses integer floor and floor+1. Exponential bounds use the alternating series at x/32≤~1/2 and five successive directed squares; each sum uses twelve terms and an explicit next-term lower guard. The primitive has its own alternating factorial series at x≤1 plus one rounding unit, where term magnitudes decrease; bound each positive recurrence factor and use the next-term lower. The code uses only BigInt arithmetic for interval endpoints and sums. The fixed-size loops finish well under a second in the local V8 replay.

For s=2+u, bound the two bracket magnitudes by (114+104u+26u²), from h≤1, sqrt Q≤1 and the polynomial maxima. Use exp(−4s²)≤exp(−16)exp(−16u). Its absolute integral is <8·10^−6, since exp(−16)<10^−6 and the weighted polynomial integral is <8. Thus the full plateau is in (−.16301,.02001).

Finally the earlier exact smoothing identity gives −G_h=(19π/64)exp(−1)∫₀¹exp(q²)dq∈(.49,.52): use 3.14<π<22/7, .367<exp(−1)<.369 by the ordinary alternating series, and 1.46<∫₀¹exp(q²)dq<1.47 by the positive series ∑1/[n!(2n+1)], bounding the n≥6 remainder by 2/720. Combining proves the Q bound. In the earlier residual bound divide through by b^−3/2; at b=10^8 the six error terms sum to <.066 (they decrease thereafter), while c Q∞>.4×.326>.13. This gives the stated strict far-tail sign only.