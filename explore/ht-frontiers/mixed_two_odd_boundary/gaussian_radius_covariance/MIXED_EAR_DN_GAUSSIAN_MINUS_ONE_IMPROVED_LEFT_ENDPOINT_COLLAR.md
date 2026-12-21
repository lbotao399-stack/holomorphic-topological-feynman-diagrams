# Analytic improvement of the left fixed-source root bracket

For the original fixed reflected a=−1 compensated DN Gaussian, use \(\mathcal A=(96\sqrt\pi/5)xF_H\). On \(9/10\le w\le91/100\) the actual integrated derivative obeys
\[
|\mathcal A'(w)|<68 .
\]
Combining the independent directed actual value \(\mathcal A(.9)>.037\) with this bound shows \(\mathcal A(w)>0\) through \(w=.90054\). With the independently certified negative equality collar, there is at least one actual root in \((.90054,.99987)\), and none on either of the proved endpoint collars. This is an absolute slope bound, **not** monotonicity or uniqueness. No new endpoint quadrature is necessary.

## Signed minus stays negative before multiplication by the reflected source

Write \(s=1-w\in[.09,.1]\), \(v=b/w\), \(\alpha=s²/w\), \(\theta\)-dependent \(F=1/2+\theta\) and \(r_L=\sqrt{L/(L+d)},d=\theta(1-\theta)\). Let \(I_-(w,L)=\int F^3 h(r_L(1-\theta-w\theta))d\theta\). Under reflection of the equal-width configuration, with \(y=2\theta-1\) on the upper half, the paired magnitude is
\[
-I_-(1,L)=\frac12\int_0^1(3y+y^3/4)h(r_Ly)\,dy.
\]
Use \(h(z)\ge z-z^3/3\ge(2/3)z\) for \(0\le z\le1\), giving \(-I_-(1,L)\ge .35\sqrt{L/(L+1/4)}\). Moving w from 1 to 1−s shifts the mean by +sθ. Monotonicity and Lipschitz of h imply \(0\le I_-(w,L)-I_-(1,L)\le s\int F^3\theta r_L\,d\theta\). If \(L\ge1/4\), the negative equal-width magnitude exceeds .247 and the shift is at most .1×(71/80)<.089. If \(L\le1/4\), use \(\int F^3\theta/\sqrt d\,d\theta=139\pi/128\) by elementary arcsine moments, so the shift is <.342√L and the equal-width magnitude >.494√L. Therefore \(I_-(w,L)<0\) in both cases, and \(|I_-(w,L)|\le|I_-(1,L)|<(25/32)(3/4)<.586\). This proves a sign of the actual integrated minus angular ray for the full stated band; no pointwise sign across θ was assumed.

## Bounded actual coupled product

Use the standard kernel \(U=D-P_-+P_+\) with all three terms in that expression nonnegative: \(P_-\) here denotes the minus magnitude just proved, while \(P_+\) is the positive contribution from a=−1 and s>0. Keep \(W=e^{-s² L}\), \(K_D=v^{-1}(1+L/v)^{-5}\), \(K_P=(1+L/v)^{-4}\). The derivative Gaussian satisfies \(D<(1/4)\int F^4/\sqrt d=227\pi/512<1.394\). The minus value is <\(2(.586)\sqrt\pi/\sqrt{3.6}<1.1\). The plus value is <\((15/16)\sqrt\pi<1.663\), since its unsquared mean is ≤1, \(h(1)<3/4\), and \(\int F^3=5/4\). Consequently \(|U|<\max(D+P_+,P_-)<3.1\), a signed cancellation used only after proving the P− phase sign.

At fixed b the exact differentiated ear coefficients obey \(|\dot U|<45+.11b\):
- Gaussian: relative \(K_D\) derivative \(\le4/w<4.445\), and mean derivative \(\le2\) relative to the positive Gaussian. These cost <6.21+2.788, respectively. Differentiating only the true minus phase costs <.29 by \(4Le^{-4wL}\le1/(we)<.41\) times the unphased fair half Gaussian cap. The common attenuation derivative costs <.104b: use \(2s≤.2\), \(\int K_D LdL=v/12\), and \(\int F^4/\sqrt d=227\pi/128\).
- Minus primitive: explicit coefficients, means and minus phase derivative cost <\((.586+2·.888)(.935)+8·.586(.13)<2.83\) by the \(e^{-3.6L}\) moments of \(L^{-1/2}\) and \(L^{1/2}\). Kernel and common attenuation derivative expenses add <4.90 and .031 respectively. Their sum is <8.
- Plus primitive: keep the derivative of its exact \(sW\) product together. Substitution \(t=s\sqrt L\) gives \(\int|1-2s²L|e^{-s²L}L^{-1/2}dL=4/(s\sqrt{2e})\), because the total variation of \(t e^{-t²}\) is \(2/\sqrt{2e}\). Its expense <18 after the angular coefficient \(15/16\) and \(s\ge.09\). Relative kernel and mean derivatives give <7.40 and 1.58. Total <27. This exact cancellation in the amplitude derivative is not a claimed sign of that derivative.

The exact correlated shape satisfies \(0\le\partial_w\mathcal B_w\le\mathcal B_w/(2w)\) by the covariance-positive pin law; hence \(\int \mathcal B_w\le\int\mathcal B_1<.991\) for w≤1. For its b-weighted attenuated mass,
\[
\int b\mathcal B_w e^{-\alpha b}db<13.
\]
For b<1 use the mass cap .991. For b≥1 apply the actual shape upper \(T=.452b^{-3/2}+.28b^{-2}+.585b^{-5/2}+.11b^{-7/2}\), \(\alpha>1/125\), and moments: the first term costs <.452×20, the second <.28(5+.4) after splitting at125, and the last two <1.17+.074. No independent phase–pin factorization is introduced.

Finally \(|\alpha'|=w^{-2}-1<.24\), and the prefactor \(w^{-1}\) contributes at most \(10/9\) and its relative slope at most \(10/9\). The exact product-rule estimate is consequently
\[
|\mathcal A'(w)|<\frac{10}{9}
\left[\big((5/9+10/9)3.1+45\big)(.991)+(.24(3.1)+.11)13\right]<68.
\]
We used the nonnegative actual B and its relative derivative, not independent absolute tails for both.

The lower endpoint guard is MIXED_EAR_DN_GAUSSIAN_REFLECTED_MINUS_ONE_OBSERVATION_09.md + its namesake directed replay, which was already cold-verified for a=−1,w=.9. Then \(\mathcal A(.90054)>.037-68(.00054)=.00028>0\). The right endpoint is the independently verified negative-value collar through \(1-1.3\cdot10^{-4}=.99987\) in MIXED_EAR_DN_GAUSSIAN_J_EXPLICIT_LOG_LIPSCHITZ_COLLAR.md. Continuity of the actual value gives the stated narrower open existence bracket. Nothing here implies the count of roots between these endpoints.
The earlier left endpoint is superseded by this proof. Root count for the remaining open interval is not inferred.
