# Effective two-variable Taylor guard for signed-cut resets

This concerns only the already constructed reference transport, with independent auxiliary complex cut label g and physical shape displacement w. No complex detuning matching or contour equivalence is implied. Use the notation and hypotheses of [the uniform signed-label bound](UNIFORM_ZERO_RESET_TARGET_DISK.md). In particular let S(g,w)=T(g,w)/J00 and Q=∂gT. On |w|≤1/200, S((3/40)z,w) has real-segment supremum at most 13 and Bernstein ellipse rho=2 supremum below 10^36. Thus its degree-160 Chebyshev truncation P(z,w) has real-segment supremum ≤13+eta, eta=2·10^36/2^160, and each omitted Chebyshev coefficient is bounded by 2·10^36·2^(-n). All norms here are complex modulus bounds, uniform in w.

For |g|≤1/500 we have |z|≤2/75. The Bernstein–Walsh factor |z+sqrt(z²−1)| on the exterior branch is bounded by G=1+2/75+(2/75)²/2. This follows by the triangle inequality and sqrt(1+x)≤1+x/2, with either quadratic root treated in the same way. The ordinary polynomial Bernstein–Walsh bound follows directly by applying the maximum principle to Z^(−160)P((Z+Z^(-1))/2,w) on |Z|≥1. It yields
  |S(g,w)| ≤ (13+eta)G^160 + 2·10^36 (G/2)^161/(1−G/2) < 940.
The strict rational check is G=23108/22500 (equivalently use its unevaluated expression above). Cauchy on a g-circle of radius 1/2000 centered anywhere in |g|≤3/2000 gives |∂gS|≤1,880,000. Therefore the analytic normalized reset
  R(g,w)=[T(g,w)−T(0,w)]/(8J00g)=1/8∫₀¹ ∂gS(sg,w) ds
satisfies |R|≤235000 throughout |g|≤3/2000, |w|≤1/200, including g=0. Holomorphy past both circles allows closed-boundary use. This is an exact conservative local enclosure, not a tight numerical error at milliscale steps.

Write R=c00+c10 g+c01 w+...; this gives the normalized primitive reset through total degree two after multiplication by 8J00g. Put X=2000|g|/3, Y=200|w|. For X,Y<1 the explicit error in the physical reset after subtracting 8J00g(c00+c10g+c01w) is at most
  8J00|g| · 235000 · [ X²+XY+Y²−XY(X+Y) ] / [(1−X)(1−Y)].
More generally |cjk|≤235000 (2000/3)^j 200^k, so for a rectangular coefficient table j≤J,k≤K replace the square-bracket numerator by X^(J+1)+Y^(K+1)−X^(J+1)Y^(K+1). These formulae also apply about a shifted w center if one replaces 1/200 by any positive radius confined to the existing target disk.

For exact coefficient integrands define A(g,w;x,z)=Y'_g K_L(w,Y_g) on the lower reflected half-cube with established analytic branch (the w derivative holds y fixed before substitution); use Y'_0=−lambda Y_0 and Y''_0=2lambda²Y_0. The no-moving-cut derivative identities are
  c00 = 1/2 ∫ Y'_0 K_L(0,Y_0) dx dz,
  c10 = 1/4 ∫ [Y''_0 K_L(0,Y_0)+(Y'_0)² ∂y K_L(0,Y_0)] dx dz,
  c01 = 1/2 ∫ Y'_0 ∂w K_L(0,Y_0) dx dz.
Indeed Q=4J00∫A, and g-integration divides the kth g coefficient by k+1. Individually these are integrable: apply a Cauchy circle to the jointly holomorphic integrand A itself and dominate by the already established pointwise integrable corner/rim envelope. Coefficient evaluations therefore need only the fixed-cut graph and its jets, not differencing neighboring transported cut integrals.

The exact bright/dark reflection x↔z swaps U and V and preserves g and w, pairing equal signed contributions. It is the source of the overall doubling, NOT a transformation g↦−g or w↦−w. No linear or mixed coefficient is eliminated by this reflection. Pure w coefficients in the unnormalized reset vanish identically because the subtraction is at the same target w and the result is divisible by g. In fact its g coefficient is provably nonzero at w=0 by the prior strict center reset-flux certificate. The companion [directed quadratic jet](RESET_QUADRATIC_JET.md) proves Re c10 is strictly negative; this parity argument alone does not decide c01.