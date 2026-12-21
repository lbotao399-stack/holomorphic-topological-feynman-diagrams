# Unique quadratic contact and the finite-pin violation scales

Use the exact sharp ratio b_sh of the previous generalized finite rectangular pushed-density theorem, b=b_original/a, t=b_original/c_original, and the sign numerator Z(x,t;b), with increasing density exactly when Z<0. The first contact is unique at (x,t)=(x0,0) with x0∈(1/2,3/5) and has positive x curvature. For δ=b_sh−b>0 small, all violations occur near this unique contact. Their maximum finite t, as a supremum, is t_max(δ)=(A/B)δ+O(δ²). At t=vδ with fixed 0<v<A/B their x width is asymptotic to 2√[2(A−Bv)/D] √δ. Here A=∂bZ, B=∂tZ, D=∂x²Z, all evaluated at the unique sharp contact and all strictly positive. This describes the onset near the uniform-in-c threshold, not the boundary at each fixed arbitrary c.

## Cold polynomial uniqueness and nondegeneracy

Use the t-Bernstein sheets S0=b²Q0, S1,S2,S3 as in the sharp theorem. For [7631/5000,153/100] in b, a rational tensor Bernstein check, with eight subintervals in each of the indicated exterior x intervals, gives Q0>0 on [0,1/2] and [3/5,1]. The lowest certified coefficients there are respectively 44325740433/2000000000000 and 4215372251133/15625000000000, both positive. On [1/2,3/5] in x and [38/25,153/100] in b, the lowest tensor coefficient of ∂x²Q0 is 3685568/78125>0. Hence at the sharp pin, where the global min of Q0 is zero, its unique minimizer x0 lies inside (1/2,3/5) and has strictly positive second derivative. The same proof checks strictly positive S1 on that x interval for b∈[7631/5000,153/100] by eight panels. Thus at the contact,
A=b_sh²∂bQ0>0 (by ∂bQ0≥1),
B=3(S1−S0)=3S1>0,
D=b_sh²∂x²Q0>0.
There is no numerical minimization assumption. Illustrative values from the two contact equations are x0≈0.5201941050, A/B≈4.3651340, 2√(2A/D)≈1.0484231.

## Violation geometry and scaling

For b near b_sh and finite t, S1,S2≥0 and S3>0 for 0<x<1. Hence a negative Z can occur only where Q0<0. As b approaches b_sh from below these candidate x locations lie in arbitrarily small x neighborhoods of x0 by compactness and strict positivity elsewhere. On a small closed x neighborhood of x0, any fixed t≥η>0 gives Z>0 uniformly at b_sh, since S3 is then bounded below by a positive constant times η³; strict positivity persists for b nearby. Consequently every violation is eventually both near x0 and near t=0. In this neighborhood Z is strictly convex in x and strictly increasing in t by the signs of D and B. The local minimum in x is attained at one analytic critical point x_m(b,t), determined by ∂xZ=0. Negative values, if present, form the open interval between its two flanking roots.

The implicit function theorem applied to Z=∂xZ=0 solves for (t,x) in terms of b near the contact: the Jacobian is nonsingular since Z_t=B, Z_x=0 and Z_xx=D. This boundary is the unique fold of the violation interval. Taking its b derivative in Z=0 gives dt/db=−A/B at contact, hence t_max(δ)=(A/B)δ+O(δ²); equivalently the infimum of scaled c permitting violation grows as (b_sh B/A)δ^(−1). At b just below threshold, strictly positive density derivative occurs for 0<t<t_max, at some x; at equality the minimum only vanishes, so the supremum is not a strict violation. Global localization rules out other branches or violations at remote t.

At t=vδ in the interior of this regime, expansion around contact gives
Z = δ(−A+Bv)+(D/2)(x−x0)²+O(δ²+δ|x−x0|+|x−x0|³).
Strict convexity bounds the two roots to x−x0=O(√δ), and after dividing by δ in that scale each root tends to the corresponding simple root ±√[2(A−Bv)/D]. The width formula follows. For v=0 this is the cusp width; it is also the leading supremum of widths as finite t decreases to zero, by the local monotonicity in t. No claim is made at v=A/B based solely on the first-order expansion.

