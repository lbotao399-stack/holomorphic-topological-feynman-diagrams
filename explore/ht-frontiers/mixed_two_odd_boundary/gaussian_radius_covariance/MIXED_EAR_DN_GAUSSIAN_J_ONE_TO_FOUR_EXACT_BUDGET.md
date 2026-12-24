# Exact cancellation-aware J budget on [1,4]

For the actual fixed reflected a=−1 Gaussian and normalized equality integrand,
\[
-5.04<\int_1^4 j(b)\,db<1.48,\qquad \int_1^4|j(b)|\,db<6.52.
\]
This deliberately conservative enclosure gives neither a sign on the band nor the total J. It uses the exact leading log counterterm jointly with the principal part of the true shape, not its independent absolute envelope.

Write D=Dflat, P=Pflat, B=B_1, κ=(∂w B_1)/B∈[0,1/2], and S=−dot P+P/2. Then
\[
j=B[\dot D+S-(1-\kappa)D+(1/2-\kappa)P]+cH_1K_0/b.
\]
The earlier rescaled signed primitive proof gives S≤0. Its exact expression with g_±=hbar_L(μ_±)/√L has a useful lower bound. In dot g_-−g_- the odd terms have total form g_- times a coefficient in [−1,−1/4], even in μ_-, since the correction ratio of the cubic term lies between 0 and Q(1−Q) μ_-². Pair reflected angles at fixed L: μ_- flips sign and the larger F³ is on the negative side. Therefore these odd terms have nonnegative angular integral. The only adverse minus term left is −θ exp(−Qμ_-²)/√(L+d), so its contribution to S costs at most \(2\int L^{-1/2}e^{-4L}dL\int\theta F^3d\theta=(71/80)\sqrt\pi<1.58\), with the rational kernel bounded by one. The unattenuated plus cost is at most H_1K_0√b (apply h(x)≤h(1) and integrate the kernel exactly). Thus −H_1K_0√b−1.58≤S≤0.

By the same angular reflection P≥0; using h(1)<3/4 and the angular paired integral (1/2)∫₀¹(3y+y³/4)dy=25/32 gives P/2≤(25/32)(3/4)√π/2<.52. Also D≤(121/80)B(1/2,9/2)b^−1/2<1.31 b^−1/2, using the full angular average of F⁴ and dropping the phase. The signed rescaled Gaussian logarithmic derivative factor Q[3/2−2θ−Qμ²] is bounded below by −3/2, and the earlier upper gives −1.5D≤dot D≤√b/4.

In the remaining formulas use the physical shape upper from the active beta endpoint and the mixed CDF bounds (MIXED_EAR_DN_GAUSSIAN_BOUNDED_OBSERVATION_DERIVATIVE_REDUCTION.md):
\[
B\le T=.452 b^{-3/2}+R,\quad
B-c b^{-3/2}\le R,\qquad R=.28 b^{-2}+.585 b^{-5/2}+.11 b^{-7/2}.
\]
Here the half-sized mixed adverse term follows from Φ≥−1/2, not from independent phase/pin averaging; the coefficient c of the active principal upper is exact. Since H_1K_0<.93, combine the leading plus expense with the explicit counterterm *before* applying the upper R. This gives the pointwise band bounds
\[
-(3.275/\sqrt b+1.58)T-.93\sqrt b\,R\le j(b)\le
(\sqrt b/4+.52)T+\frac{.452\cdot.93}{b}.
\]
The integrated lower expense is 5.030289 or less, and the upper expense is below 1.476204, by elementary antiderivatives at b=1 and 4, with log 4<1.387 (for example the rapidly convergent atanh series at 1/3 for log 2). Summing the two nonnegative envelopes bounds the integral of |j|. The looser displayed rational bounds avoid decimal endpoint sensitivity.