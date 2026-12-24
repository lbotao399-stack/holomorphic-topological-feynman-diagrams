# Same curve, cycle, and phase normalization, but different relative source slopes

Use the two integer shapes (1,2,4) and (1,3,5) of the pinned physical three-pin plus fourth-terminal family. In both the actual middle-threshold coefficient comes from identical lemniscatic angular curve Y²=r(1−r²), identical distinguished real interval and orientation, and j=1728. Write R0(beta;b) for the increasing-v matched logarithmic coefficient at h0=b², with actual CCW defect at the threshold −2πi R0. Both zero-source coefficients of the comparison are positive. This is a result about their infinitesimal **source response**, not a comparison of their different threshold locations.

Synchronize the source using xi=(a+b)beta/2=(1+b)beta/2 in the two profiles. Thus the exponent along the angular matching point is exactly beta K0=xi(1−r) for both; any difference is not explained merely by a different scale of the exponential. For fixed shape under uniform rescaling of all pins, rescale beta inversely to keep xi invariant. Then the source exponential and the combination G+2KG' are invariant after matching the scaled K; the direct-v dimensional count gives R0→tau^(-2)R0 as at beta=0. In particular, h0 R0 is independent of this length choice. More simply any beta-independent nonzero multiplicative normalization cancels in the relative slope below.

Let I_j=∫₀¹ r^j dr/Y, t=I1/I0 in (0,1/2), from the decreasing-tilted arcsine measure. The corrected ordinary rectangle gives angular multipliers V_j of G_beta^(j)(K0), with R0=C_b∫(1+r) sum_j V_j G_beta^(j) dr/Y. In the xi derivative at xi=0 the only surviving terms are
T=(1+r)[(1−r)V0/2+V1/(b+1)].
Indeed G_beta(K)=∫₀¹ exp(beta uK)du, so ∂beta G|0=K/2, ∂beta G'|0=1/2, and all larger source derivative terms vanish. The finite rectangular jet derives T directly from graph densities; then exact Hermite reduction modulo d(A Y), with A a rational function finite at both ends, yields
(∂xi R0)|0 / C_b = −(b⁴−7b³−31b²+13b+60)I0/[144(b−1)] −(b+1)(2b+7)(b²+8b−15)I1/[240(b−1)].
For the two b's these are respectively 13I0/24−11I1/16 and I0−39I1/20. The replay builds the matched rectangle symbolically, solves for A with denominator 1+r and numerator degree≤4, and verifies the full rational identity (not only a numerical moment calculation).

With earlier R0(0)/C_b=(23I0−13I1)/48 at b=2 and I0−3I1/2 at b=3, the invariant relative source slopes are
S2=∂xi log(h0 R0)|0=(26−33t)/(23−13t),
S3=∂xi log(h0 R0)|0=(1−39t/20)/(1−3t/2).
Their difference is
S2−S3=(483t²−283t+60)/[10(3t−2)(13t−23)] > 0.
The numerator has negative discriminant −35831 and positive leading coefficient; both factors in the denominator are negative for 0<t<1/2. No numerical elliptic integral evaluation or independence assumption is hidden here. Consequently even after dividing each actual coefficient by its own R0(0), and allowing any beta-independent prefactors to differ, these same-curve/same-cycle/phase-matched source functions disagree to first order in xi. The conclusion is scoped to this canonical phase variable; an arbitrary nonlinear reparameterization of beta is not allowed by this comparison. It proves neither generic h-order nor global source-function independence for all shapes. The passing exact script is h_middle_same_j_source_slope.py.

## Stronger second-order comparison independent of linear source rescaling

Define K_b=R0(0) R0''(0)/[R0'(0)]², differentiating in any linear source coordinate fixing zero. It is invariant under multiplying the entire period by a nonzero constant and under any nonzero linear rescaling of source; the rescaling factors cancel. Its denominator is nonzero for both shapes because their first-derivative formulae are strictly positive for 0<t<1/2. Thus this test no longer requires even the physically natural common phase coordinate. Nonlinear reparameterization is still outside the claim.

In xi coordinates the second derivative follows from the same matching form, retaining j=0,1,2. Its differential row after reinserting (1+r) is
(1+r)[(1−r)² V0/3 + 4(1−r)V1/(3(b+1)) + 8 V2/(3(b+1)²)].
Exact Hermite reduction (same denominator 1+r, numerator now degree≤5) gives ∂xi²R0|_0 / C_b = 913 I0/1512−367 I1/360 at b=2, and 8 I0/7−43 I1/15 at b=3. The b=2 value is strictly positive already at the worst-case upper ratio t=1/2. The b=3 value is strictly negative once t>120/301. To prove this elementary lower bound, use normalized arcsine expectation, f(r)=(1+r)^(-1/2), E[r]=1/2. The function is convex, so f(r)≤(1−r)+r/√2 (its endpoint chord), while r f(r)≥r/√2. Therefore t=E[rf]/E[f]≥1/(√2+1)=√2−1>2/5>120/301. The zero-source periods are positive, so K_2>0>K_3. Same-j/source-period inequivalence therefore cannot be removed even by separately rescaling the source origins' slopes. No period evaluation, transcendence claim, or numerical comparison is invoked. The exact second derivative replay h_middle_same_j_source_curvature.py constructs both rational differential rows and verifies the Hermite identities.
