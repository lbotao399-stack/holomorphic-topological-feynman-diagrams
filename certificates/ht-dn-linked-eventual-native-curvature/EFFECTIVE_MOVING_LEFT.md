# Effective moving-left bound via exact consecutive Gamma moments

Scope: positive fixed-source linked native curvature, no finite run. For 0<X≤1/2 set t=λ√(1−X). The following concrete sign condition is certified: if t≥10000 and tX≥512, then (1−X)² D_X² log(Xρλ)<0. This replaces unspecified concentration constants and covers the compact interior δ≤X≤1/2 once tX is large. Bounded left z derivative convergence still needs a quantitative rate.

## Exact consecutive Gamma/Laplace ratio

In the authenticated native Laplace formula let κ=X/(2−X), a=j+1/2 and ℓ_(m,j)=L_(m,j)/K_j(0). Then ℓ_(m,j)=E_(A~Gamma(a,1)) F_m(A), with F_m(A)=∫_0^∞ s^(m−1) exp(−κs−s²/(4A))ds/Γ(m). Direct differentiation gives A F'_m≥0. Substitution s=√A·v gives A F'_m≤(m/2)F_m, since the derivative of exp(−κ√A v) is nonpositive. Gamma integration by parts and size bias then give, with no hidden constant,
  1 ≤ ℓ_(m,j+1)/ℓ_(m,j)=1+E[A F'_m]/(a E[F_m]) ≤ 1+m/(2a).
Derivatives and boundary terms are justified by F_m≤const A^(m/2) and the same bound for A F'_m.

Write U_j(X)=g_j(X)/g_j(1). In the normalized positive formula for g_j, after dividing the a_m coefficients by N_j=2j+3, each coefficient is α_m(κ)+β_m(κ)/N_j with α_m,β_m≥0 on 0<κ<1. Hence its successive ratio lies in [N_j/N_(j+1),1]. The exact value at κ=1 has only the m=2 term, so U_j's denominator contains ℓ_(2,j)(1), whose ratio lies in [1,1+1/a]. Dividing gives the exact uniform bounds
  (j+1/2)/(j+5/2) ≤ U_(j+1)(X)/U_j(X) ≤ (j+5/2)/(j+1/2).
Indeed the lower bound is N_j/N_(j+1) times a/(a+1), cancelling the factor j+3/2.

## Posterior sandwich, with effective mean and variance

The true posterior π_j at fixed X is proportional to (t²/4)^j U_j/[j!(j+2)!]. Its birth ratios therefore satisfy
  (t²/4)/(j+15) ≤ (j+1)π_(j+1)/π_j ≤ (t²/4)/(j+1/2).
The upper follows from j+5/2≤j+3; the lower from (j+1/2)(j+15)≥(j+3)(j+5/2), including j=0. Consequently the posterior is stochastically between Bessel-type distributions μ_14 and μ_(−1/2) with weights proportional to (t²/4)^j/[j! Γ(j+β+1)]. This follows by monotone likelihood ratios from the consecutive ratio comparison. μ_(−1/2) is exactly the law of half an even-conditioned Poisson(t) variable.

For μ_14, its integral proportional to ∫_(−1)^1 exp(ts)(1−s²)^(14−1/2) ds gives r=t(1−s) as a decreasing tilt of Gamma(29/2). Hence reference mean ≥t/2−29/4 and variance ≤t/4+899/16, by the same exact derivative/cumulant identities audited for β=2. For the upper even-Poisson law the mean is ≤t/2 and the second moment about t/2 is t tanh(t)/4 + t²(1−tanh(t))/2 ≤t/4+1. Stochastic order bounds the actual positive and negative parts of the centered-square separately by these upper and lower references. Thus, for all t>0,
  t/2−29/4 ≤ E_π j ≤ t/2,
  Var_π(j) ≤ E_π[(j−t/2)²] ≤ t/2+110.
The lower reference full centered second-moment bound is t/4+899/16+(29/4)²=t/4+108.75, and adding the upper reference t/4+1 is below t/2+110. This bound avoids computing an actual tilted posterior cumulant or requiring an asymptotic constant.

## Certified curvature overlap

On κ≤1/3 the log-κ slope of L_m lies in [−m,0] because it is a Gamma(m, κ) expectation tilted by decreasing positive K_j(s). Its log-κ curvature is bounded above by m(m+1)≤20 using the second-moment domination. Each a_r has log-slope between −3/4 and 2 (endpoint factors (1−κ),(1−κ²) plus positive polynomial degree ≤2), and log-curvature ≤1 (negative endpoint curvature plus degree variance ≤1). Thus the three summands have log slopes in [−19/4,2], and log curvature ≤21. The factor (1+κ)^2 adds common slope ≤1/2 and curvature ≤1/2. Mixture slope variance is at most (27/8)². Consequently D_v² log g_j≤33 for v=log κ, and D_v log g_j is between −19/4 and 5/2 uniformly. Since (1−X)D_X v=1−κ≤1 and (1−X)² D_X² v≤1/3, the weighted modal curvature is ≤−jX+34 (dropping the separate negative −2X). The weighted modal slope is −jX plus a common function of X and a j-dependent term of range ≤29/4, hence the last term's posterior variance is <14 by the support-width variance bound.

Mean plus covariance then gives
  (1−X)² D_X² log(Xρλ) ≤ −t X(1−X)/2 +48+(29/4)X+110 X² +2X sqrt(7t+1540).
For X≤1/2 the constant middle terms total <80, and for t≥10000 the last term is ≤tX/16 (since 7t+1540≤8t and 2√8/√t<1/16). The result is ≤−3 tX/16+80 <0 when tX≥512. Everything is analytic. The former qualitative moving-left and compact-interior bands on X≤1/2 are replaced by this numerical guard; what remains there is to quantify bounded z=λX/2 convergence through the overlap, around z of several hundred. No numerical full-source threshold is asserted.