# Exact paired minus-ray sign and sharper common-integrand J upper

For the actual reflected a=−1 Gaussian, the complete equality minus-ray contribution to S=−dot P+P/2 is strictly negative after reflecting θ and 1−θ at each fixed L. The derivative Gaussian also satisfies dot D≤D/2 by its own reflection. The resulting common-integrand bound sharpens the normalized [16,64] upper to .337 and the complete [64,∞) upper to .277, both with no new boxes. Keeping previous negative [0,1), [1,4], and [4,16] bounds gives \(J<1.692\); no total or finite-width sign is determined.

## Exact cancellation inside the reflected minus ray

Let y=2θ−1 on θ≥1/2, Q=L/(L+d), H=e^(−Qy²)/√(L+d), C=3y+y³/4, Y=2+9y²/2+y⁴/4. These are the signed difference of cubic F weights and the paired sum weighted by the two mean derivatives, respectively. Using the exact derivative from MIXED_EAR_DN_GAUSSIAN_J_PRIMITIVE_SIGN_EXTENSION.md, after reflection the minus bracket in 2(dot g_-−g_-) is H times
\[
Cy\left[(2-Q) I(q)-2Q(1-Q)y^2 K(q)\right]-Y,\qquad
q=Qy^2,\ 
I(q)=\int_0^1e^{q(1-t^2)}dt,\quad K(q)=\int_0^1 t^2 e^{q(1-t^2)}dt .
\]
Here the common reflection measures and E=e^−4L are positive and unchanged. Integrate the derivative of t exp(q(1−t²)) to obtain I(q)−2qK(q)=1, including q=0. Thus the actual bracket coefficient simplifies **exactly** to I(q)+1−Q. Convexity of I and monotonicity give I(q)≤1+Q(I(1)−1). Also I(1)=e h(1)<(2.72)(.747)<41/20 and I(1)>2 is not needed: \(I(q)+1-Q\le\max(2,I(1))<41/20\). Directly \(13Y−27Cy=26-(45/2)y^2-(7/2)y^4\ge0\), hence \(Y\ge(27/13)Cy>(41/20)Cy\) for y>0; y=0 has Y=2. This proves the actual paired minus sign strictly. It removes the former .68 loss from the positive-ray comparison, rather than merely shrinking that bound.

For D, at equality each reflected angular pair shares L,d,Q, the phase damping, and μ_±². Consequently the F⁴-weighted average θ≥1/2 on each reflected pair; the known rescaled relative derivative \(Q[3/2−2\theta−Q\mu_\pm^2]\) is then at most Q/2≤1/2 after pairing. Thus dot D≤D/2. No assertion about either unpaired angular derivative is used.

## Paired counterterm consequence

Use the exact formula \(j=B[\dot D+S-(1-\kappa)D+(1/2-\kappa)P]+cH_1K_0/b\), where κ=B′/B lies in [0,1/2]. The D expense is now nonpositive. The full S is at most −I_+(b) by the strict minus sign, and \(I_+(b)\ge H_1K_0\sqrt b+G_h>H_1K_0\sqrt b-.52\) as previously proved. With P/2<.52 this gives
\[
j(b)\le H_1K_0\sqrt b(c b^{-3/2}-B)+1.04B,
\]
and \(f'_1/B<-.9\sqrt b+1.04<0\) for all b≥3/2, with no boxes. Use .93 for H_1K_0 and the known active-minus-mixed lower to get the uniform upper \(.93[.56b^{-3/2}+(1.17+.452\cdot15/16)b^{-2}]+1.04T\) for b≥1, where T is the earlier physical shape upper. Rational antiderivatives at 16 and 64 give .336436142578125 on [16,64], and .276222763671875 for the whole [64,∞) upper. Retain earlier stronger lower endpoints independently. These are positive conservative uppers for the indicated band integrals, not band sign claims.