# Exact one-sided passive-shape derivative and a certified compact J contribution

Use fixed Gaussian H(p)=exp(−p²), a=−1 and the physical orientation and normalization of MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_EXACT_RENORMALIZED_EQUALITY_SLOPE.md. The passive coordinate b is not the source magnitude.

## Global one-sided relative derivative

For the actual passive shape, at fixed b>0 and any w>0,
\[
0\le w\partial_w\mathcal B_w(b)\le \tfrac12\mathcal B_w(b).
\]
In fact expand the folded cosh in its nonnegative even coefficients. Each mixed phase-weighted pin contribution is, by the exact covariance-pin measure, a nonnegative mixture in X of the scalar δ(wbX), where δ(z)=E[1−exp(−zT)] and T has BetaPrime(3/2,1/2) density (2/π)t^{1/2}/(1+t)^2. Direct substitution s=zt gives
\[
\frac{\delta(z)}{\sqrt z}=\frac2\pi\int_0^\infty \frac{(1-e^{-s})s^{1/2}}{(z+s)^2}\,ds.
\]
It is decreasing, and δ itself is increasing; hence 0≤zδ′≤δ/2. The bare even coefficients are nonnegative. Positive convergent series preserve the inequality (the derivative is dominated by δ/2). This uses the joint pin law and does not assert that the pointwise Wick multiplier is monotone.

## First compact J bin, with explicit tolerance

At equality and 0<b≤2^−64, write U=Dflat−Pflat and use the dot derivative at fixed b. First Dflat≥1/64: rescale L=bλ and retain 0≤λ≤1, 1/2≤θ≤1, and the plus ray only. On this set Fθ≥1, L+d<1, the Gaussian exponential is at least e^−1>1/3, the angular length times fair factor is 1/4, and ∫₀¹(1+λ)^−5dλ=15/64. The resulting lower is 5/256>1/64.

The bounds |Pflat|≤7√b and |dot Pflat|≤50√b follow directly at fixed L. At w=1 the primitive value angular cap is 2(3/2)^3; the derivative cap before rational differentiation is (3/2)^3(1+1+2+2), using |hbar|≤1, |∂w hbar|≤1, 4L exp(−4L)≤1. The rational relative derivative is at most 4, and ∫(1+L/b)^−4 L^−1/2dL=(5π/16)√b<√b. Sum gives <50√b.

For dot Dflat instead rescale L=bλ/w before differentiating. The minus phase exp(−4wL) is then fixed exactly, including at equality. The common radial damping has zero derivative there for finite λ. In the angular Gaussian (L+d)^−1/2 exp(−Q μ²), Q=L/(L+d), the fixed-(b,λ) relative derivative at equality is at most Q/2+Q+2Q≤4Q, since |μ|≤1, |μ′|≤1, and |Q′|≤Q. Bounding Q≤(L/d)^{1/4} gives
\[
|\dot Dflat|\le 4\cdot 6\, b^{1/4}\int_0^1 d^{-3/4}d\theta
\int_0^\infty (1+\lambda)^{-5}\lambda^{1/4}d\lambda\le128 b^{1/4}.
\]
Indeed split the angular integral at 1/2 and use d≥θ/2 on the first half to obtain <16, and use λ^{1/4}≤1+λ. Differentiation at equality follows from these integrable envelopes and the exponential phase; the common damping difference quotient is bounded by a constant times bλ against the λ^−5 kernel. Therefore U≥1/64−7√b>0 and dot U−U/2<−1/256. Without any logarithmic counterterm on this bin, j=∂w f_1≤−B_1/256<0.

For an absolute-error bound one may use Dflat≤6π/4<6, |U|<7, |dot U|<1, and 0≤B′≤B/2, so |j|≤8B≤48√b throughout the bin (the known bare/pin bound is B≤2b+4√b). Consequently, with r=2^−64,
\[
-32r^{3/2}\le \int_0^r j(b)\,db\le -r^{3/2}/15360<0.
\]
The upper uses B≥exp(−4b)√b/20≥√b/40. These rational endpoints are reproducible without integration software. The first bin may thus be enclosed or omitted with absolute tolerance 32·2^−96. It is not the total compact J or a finite-width sign.

For wider intervals this structural comparison gives a tighter one-sided enclosure: if an ear bin has U≥0, replace (B′−B)U by an upper −BU/2; if U≤0, replace it by an upper −BU, with the reverse choices for lower bounds. The exact compact derivative term can be sampled only against proved bin enclosures, retaining signed U. In particular the comparison does not infer any sign from the second-tail budget at B=1024.
