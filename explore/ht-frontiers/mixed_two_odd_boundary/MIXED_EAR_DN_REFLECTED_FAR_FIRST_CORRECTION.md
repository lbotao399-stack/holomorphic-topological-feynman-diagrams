# First finite-observation correction to the reflected far source

Fix one nonzero smooth, nonnegative even derivative \(H\) supported in \([-P,P]\) for finite \(P\), with anchored odd primitive \(h\). Nothing in the profile varies with the observation \(w\). Write \(M=\int_0^\infty H(p)dp\) and \(M_1=\int_{\mathbb R}|1-p|H(p)dp=2\int_0^\infty\max(1,p)H(p)dp>0\). In the common physical orientation take the reflected ordinary source \(a=-b\), \(0\le b\le2\), exactly as in MIXED_EAR_DN_REFLECTED_FAR_COEFFICIENT.md. With the same scalar pin deficit \(\mathcal D\) there, define
\[
K=\int_0^1 y^2(1-y^2)^4\mathcal D(y)\,dy>0.
\]
Then the entire actual normalized amplitude has the expansion
\[
w^2xF_H(w;-b)=\frac{5M}{48\pi}J(b)-
\frac{5}{48w}(1-b/2)^4M_1K+o_H(w^{-1}).
\]
The error is uniform on the physical reflected source closure; no \((\log w)/w\) correction survives. No claim of an \(O(w^{-2})\) remainder is needed. In particular this argument keeps the angular boundary layer that would have been lost by expanding only at interior fixed angles.

## Exact scaled expressions and cancellation of ordinary radial derivatives

Write \(\rho=w^{-1}\), use the exact original \(b_{\rm shape}=\beta/w\), \(L=u/w^2\) and \(d=\theta(1-\theta)\), \(m=1-\theta\). The positive-ray angular function is \(F_\theta=1-b(1/2-\theta)\). The total signed shape and scalar damping on the exact exterior integral are
\[
S_\rho(\beta,u)=
e^{-(1-\rho)^2(\beta+u)-2\beta\rho}
\big[E_E\cosh(2\beta\rho\,c)- E_P(\Phi(\beta/z)\cosh(2\beta\rho\,c))\big].
\]
Thus \(S_0=e^{-\beta-u}S_\infty(\beta)\) and \(\partial_\rho S_\rho|_0=2uS_0\); ordinary first derivatives of both hyperbolic cosines vanish at zero. In these same coordinates the remaining bracket is \(D_\rho-(\beta+u)P_\rho\) with \(D_\rho=wD_w(u/w^2)\), \(P_\rho=P_w(u/w^2)/w\), and prefactor \(5/(96\sqrt\pi)\) times \(\beta^4/[\sqrt u(\beta+u)^5]\).

Define \(g_\theta(s)=\sqrt{u/(\pi d)}e^{-us^2/d}\), and \(h_\theta(s)=\operatorname{erf}(s\sqrt{u/d})\), for interior \(\theta\). In the derivative insertion the exact fair pair after reflecting the negative ray and using the even profile is
\[
D_\rho=\frac12\int_0^1F_\theta^4\int_{\mathbb R}H(p)
 \left[g_\theta(\theta+\rho(m-p))+e^{-4u\rho}g_\theta(\theta-\rho(m-p))\right]dp\,d\theta.
\]
In the primitive it is
\[
P_\rho=\frac{a}{2}\int_0^1F_\theta^3\int_{\mathbb R}H(p)
 \left[(\rho-1)h_\theta(\theta+\rho(m-p))
 -(1+\rho)e^{-4u\rho}h_\theta(\theta-\rho(m-p))\right]dp\,d\theta,\qquad a=-b .
\]
The signs are those of the original physical \(P_w=aF^3[(1-w)\bar h(\mu_+)+(1+w)e^{-4wL}\bar h(\mu_-)]\). The step representation of the odd anchored primitive is \(h(z)=\frac12\int H(p)\operatorname{sgn}(z-p)dp\); it checks the factor \(1/2\) in the second formula.

At fixed interior \(\theta\), opposite mean shifts cancel between the rays at first order. The remaining derivative of the pair is exactly \(-2uD_0\) or \(-2uP_0\), respectively. For \(P_\rho\) this statement also holds after angular integration: the rounded mean difference quotient is dominated by \(C_P\sqrt{u/d}\), angular-integrable, and the explicit coefficient derivatives by \(C(1+u)\). The same domination for the explicit damping piece of \(D_\rho\) gives \(-2uD_0\) from that piece. These contributions cancel the \(+2u S_0\) term exactly in the full product. It remains to take the first right derivative of the *symmetric undamped Gaussian pair* in \(D_\rho\).

## The remaining angular derivative and its sign

At fixed \(u>0\) and fixed threshold \(p\), the part outside \(\theta\le1/2\) has zero first derivative at \(\rho=0\). For sufficiently small \(\rho\) depending on \(P\), the shifted means there stay bounded away from zero, so the usual Gaussian second derivative with a factor \(e^{-cu/d}\) is integrable in angle and costs \(O_{u,P}(\rho^2)\). On \(\theta\le1/2\), set \(\theta=\rho^2 v\) in the difference \((g_++g_-)/2-g_0\). After division by \(\rho\), the resulting integrand tends pointwise for \(v>0\) to
\[
F_0^4\sqrt{\frac{u}{\pi v}}\,(e^{-u(1-p)^2/v}-1).
\]
Indeed the central Gaussian argument \(\theta/\rho=\rho v\) tends to zero and the two shifted arguments tend to \(\pm(1-p)\); \(d/\rho^2\to v\). For all \(v\le 1/(2\rho^2)\) the symmetric second-difference estimate yields an integrable bound \(C\sqrt{u/v}\min(1,C_Pu/v)\), extending by zero outside the integration domain. It is uniform in the fixed support and source bracket. The limiting integral is exactly \(-2uF_0^4|1-p|\), using the elementary identity
\[
\int_0^\infty v^{-1/2}(1-e^{-c/v})\,dv=2\sqrt{\pi c}\qquad(c\ge0),
\]
obtained by \(s=c/v\) and one integration by parts; for \(c=0\) both sides vanish. Thus the angular-layer contribution to the first right derivative is \(-2uF_0^4M_1\). It is strictly negative at every reflected source below the formal endpoint \(b=2\).

The scaled angular difference quotient of the symmetric pair is bounded by \(C_PuM\) on the full angular interval: integrate \(C\sqrt{u/d}\min(1,C_P\rho^2u/d)\) and divide by \(\rho\). The separate damping quotient is \(O(u^{3/2}M)\). These are polynomials in \(\sqrt u\) with no radial singularity; the primitive bound after angular integration is \(C_P M(1+u+\sqrt u)\). For the shape difference quotient, use the folded cosh estimate and the explicit radial exponential. At \(\beta\le1\) the pin factor contributes at most \(C\sqrt\beta\) and the bare folded-phase difference quotient at most \(C\beta\); at \(\beta>1\) a factor \(C(1+\beta+u)\) with fixed damping suffices. To retain a common damping directly, the combined log radial exponent is \(-(1-\rho)^2(\beta+u)\) after bounding each folded cosh phase \(\exp[-2\beta\rho]\cosh(2\beta\rho c)\) in modulus by 1. Its derivatives and the folded cosh derivatives are bounded by polynomial factors in \(\beta,u\), with the small-\(\beta\) deficit bound just noted. These estimates and the earlier \(\beta^4/(\beta+u)^5\le1/\beta\), \(\beta^4/(\beta+u)^4\le1\) show absolute integrable domination of the full radial difference quotients. Consequently the only first coefficient left is
\[
-\frac{5}{48\sqrt\pi}F_0^4 M_1
\int_0^\infty\!\!\int_0^\infty\frac{\beta^4\sqrt u}{(\beta+u)^5}S_\infty(\beta)e^{-\beta-u}\,d\beta\,du.
\]
All formulas are finite source polynomials of degree at most four; dominated convergence at five fixed values and polynomial interpolation give uniformity with respect to \(b\) and its derivative on the source closure. In the last double integral, apply the positive Laplace representation of the inverse fifth power as in the leading theorem, using \(\Gamma(3/2)\) for \(u\). Substituting \(1+r=y^{-2}\) leaves precisely \(\sqrt\pi K\), which yields the displayed coefficient and normalization.

## Consequence for the actual source threshold

Let \(b_\infty\in(.562,.567)\) denote the unique simple zero of the reflected *far coefficient* from the earlier proof. For sufficiently large finite observation \(w\) let \(b_H(w)\) be the unique actual reflected source zero from the same proof. The new expansion yields
\[
b_H(w)=b_\infty+
 \frac{\pi(1-b_\infty/2)^4 M_1 K}{M J'(b_\infty)}\,\frac1w+o_H(w^{-1}).
\]
The correction is strictly negative because \(J'(b_\infty)<0\). Thus the actual source threshold approaches the universal far source from below, and the actual amplitude at the fixed limiting source \(b=b_\infty\) is eventually strictly negative, of order \(w^{-3}\). Under near-origin support \(P<1\) the first correction divided by \(M\) is universal as well, since \(M_1=2M\) exactly. For remote profiles it instead depends on the positive first absolute threshold moment \(M_1\); no profile support is moved with \(w\). None of these statements counts fixed-source observation zeros.


For an explicit matching interpretation, choose \(A>1\) and restrict the scaled endpoint variable to \(A^{-1}\le v\le A\). The quotient on this compact window converges directly. At fixed \(u,p\), the omitted \(0<v<A^{-1}\) contribution is bounded by \(C\sqrt u/\sqrt A\), and the omitted \(A<v\le1/(2\rho^2)\) overlap by \(C_P u^{3/2}/\sqrt A\) using the two parts of the same minimum bound. This identifies the complete \(\theta=0\) layer independently of a moving overlap cutoff. The complementary \(\theta\ge1/2\), including \(\theta=1\), contributes zero after division by \(\rho\), by the fixed-\(u\) Gaussian gap. These estimates, with the global radial quotient domination already proved, justify first taking the fixed-\(u,\beta\) layer limit and then integrating across the entire radial domain; there is no additional hidden contribution at \(L=u/w^2\) fixed positive as \(w\to\infty\). Such a region escapes to \(u\to\infty\) and is included in the common exponentially damped radial tail.

A separate optional rational scalar check is `node MIXED_EAR_DN_REFLECTED_FAR_FIRST_CORRECTION_REPLAY.js`. It brackets \(K\) using monotone exact rational pin deficits in \(y,\sqrt X\), polynomial antiderivatives for the two bin masses, and outward integer fixed-point sums, with no floating arithmetic. The exact enclosure is
\[
\frac{205390821653771764271}{10^{22}}<K<
\frac{209594647388929493598}{10^{22}}.
\]
Strict positivity also follows directly from \(\mathcal D(y)>0\) for \(y>0\). For example, the positive deficit numerator gives \(\mathcal D(y)\ge (315/4096)y E\sqrt X=(3/80)y\), yielding elementary \(K\ge1/1600>0\). Neither this scalar verification nor the elementary cap replaces the physical difference-quotient argument.
