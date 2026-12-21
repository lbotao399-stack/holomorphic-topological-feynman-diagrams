# Physical correlated shape mass and absolute Gaussian J residual

For the same normalized fixed reflected a=−1 equality finite part, let R(b) be the ordinary residual integrand after exact principal Mollin subtraction (MIXED_EAR_DN_GAUSSIAN_J_EXACT_SHAPE_MELLIN_REDUCTION.md). The true shape mass is in (.635,.991), the actual ordinary residual obeys
\[
-2.929<\int_0^\infty R(b)\,db<1.031,\qquad \int_0^\infty |R(b)|\,db<2.929,
\]
and the resulting global J upper is \(J<1.525\). This is not a full sign or finite observation-width derivative. The adverse Gaussian density/derivative channel is the largest remaining conservative uncertainty (uniform relative budget 2.034), versus .921 for the adverse primitive and a combined 1.04 for the two favorable terms.

## Actual mass, not independent pin-times-phase

The active mass is exactly 6/5 by its Mellin transform evaluated at s=1. The mixed mass is the fair expectation of \((r-u)/(r+u)^2=r^{-1}F(u/r)\) with actual correlated r,u and \(F(z)=(1-z)/(1+z)^2\), whose minimum is −1/8 at z=3, maximum 1 at 0, and whose endpoint at infinity is 0. Apply the native weight 2U and ray fairness as in the exact Mellin replays.

On the plus ray, \(U/r_+=1/(4Y)\) with exact Y moment E(Y^−1)=8/5. Thus the remaining test is simply (2/5)F(A/(4U)); no p-strip is omitted. The adapted directed plus replay gives (.135,.264). On the minus ray the remaining factor is \(U/[4(1-YU)]\), monotone convex in U; the conditional x-bin average is therefore enclosed below by its midpoint and above by the endpoint trapezoid, using monotonic Y and endpoint vectors as in the previous exact x-mean. Bound the correlated F on the same boxes. The retained independent z region (Y=1−z², z≥1/32) follows the physical minus Mellin replay. On the omitted strip bound the full x-average of U/(1−YU) from above by \(-\log(1-Y)/(Yp)\), by extending the positive U integral to [0,1] and using native interval length ≥p. Then \(-\log z\le1/z\), the exact \(E_{\rm tilt}(1/p)=2\), and the true z-density give total upper expense \(128/(5\pi\,32^2)\), and one-eighth of it for the adverse lower. This keeps the p→0,Y→1 corner uniform. The directed minus replay gives (.074,.301). Run adjacent standalone MIXED_EAR_DN_GAUSSIAN_J_ABSOLUTE_RESIDUAL_REPLAY.js, passed on one nice −n 19 Node process; plus integers 148821433155,289461822931 over 1099511627776; minus integers 20950936930494,84047073425829 over 281474976710656. Therefore the actual B mass is 6/5 minus the sum of these two mixed masses, yielding the asserted bounds.

## Sign-resolved integrable residual envelopes

Write κ=B′/B with 0≤κ≤1/2. The residual divided by B is
\[
[\dot D-(1-\kappa)D]+S_-+(1/2-\kappa)P-G_+ .
\]
The first two are nonpositive by the exact paired proof; the second two are nonnegative by P≥0 and G_+≤0. Uniformly D<1.394 from the elementary full angular inverse-variance cap. For a one-sided derivative lower use the rescaled Gaussian logarithmic derivative ≥Q(1/2−2θ), and \(Q/\sqrt{L+d}\le2/(3\sqrt3\sqrt d)\). Only θ≥1/4 is adverse. Its angular integral \(\int F^4(2\theta-1/2)_+d\theta/\sqrt d=(531/256)(2\pi/3)+(13041/5120)(\sqrt3/2)<6.56\), checked by θ=(1+cos t)/2 and integrating powers to 2π/3 as in the earlier dot D upper. With the rational λ mass 1/4 this gives −dot D<.64, hence the Gaussian channel is bounded below by −2.034.

For the signed reflected primitive minus bracket from MIXED_EAR_DN_GAUSSIAN_J_EXACT_PAIRED_MINUS_AND_TAIL_UPPER.md, its coefficient \(I(Qy^2)+1-Q\ge1+2y^2/3\) by exp x≥1+x and Q≤1. Therefore the magnitude of its nonpositive bracket is bounded by \(Y-Cy(1+2y^2/3)=2+(3/2)y²-2y⁴-y⁶/6\). Integrate y∈[0,1] with reflection factor 1/2, use H≤L^−1/2, the positive rational kernel ≤1 and exp(−4L). The total bound is \((218/105)\sqrt\pi/4<.921\). The favorable P and smoothing expenses each are ≤.52 by the already verified bounds. Consequently pointwise \(-2.955B\le R(b)\le1.04B\), and \(|R(b)|\le2.955B\) (maximum, not sum, of opposite signs). Apply the actual B mass bound.

Finally the prior full mixed s=3/2 scalar is positive and <.557. Also \(0<-c(\gamma+6\log2-24/5)<.037\), from .56<γ<.6 and .6931<log 2<.694; for example the lower γ bound follows from H_32−log33≤γ and log33≤5log2+1/32, using the sharper .6932 upper for log2. With Γ(3/2)<.887 and H_1K_0<.93, the positive principal piece is <.93(.037+.887·.557). Add the residual upper \(1.04\cdot.991\) to obtain \(J<1.525\).