# Exact nonanalytic expansion at the physical equal ratio

For the two original actual compensated DN physical labels, in the common orientation, fix old0 \(x>0\), tanh scale \(\Delta=B/x>0\), and any fixed physical negative source \(\gamma=-a\), \(0<a<2\). In particular one can take the unique cusp tuner at any finite \(\Delta\), without varying that tuner with the observation \(w\). Put \(\delta=w-1\); let \(F_\theta=1+a(1/2-\theta)\) and use the same dimensionless oriented density \(xF_{\rm DN}\) as the earlier finite-ratio theorems. There is a finite real \(B_{\rm lin}\) such that
\[
xF_{\rm DN}(1+\delta)-xF_{\rm DN}(1)=
 A_{\log}\,\delta\log(1/|\delta|)+B_{\rm lin}\delta+A_{\rm even}|\delta|+o(|\delta|),
\]
where
\[
 A_{\log}=\frac{5a}{192}\,\Delta\tanh(1/\Delta)(1+a^2/4)>0,\qquad
 A_{\rm even}=\frac{a}{6\sqrt\pi}\int_0^\infty e^{-4L}L^{-1/2}I(L)\,dL>0.
\]
Here
\[
 I(L)=\int_0^{1/2}(F_\theta^3-F_{1-\theta}^3)
  \mathbb E_Y h(1-2\theta+\sqrt{\theta(1-\theta)/L}\,Y)d\theta,\quad
 h(p)=\Delta\tanh(p/\Delta),\quad Y\sim e^{-Y^2}dY/\sqrt\pi.
\]
Consequently, for sufficiently small positive \(\delta\), the value at \(1+\delta\) is strictly higher than the value at equality, which is strictly higher than the value at \(1-\delta\). The symmetric second difference divided by \(2\delta\) tends to \(A_{\rm even}\). Neither a sign at equality nor uniqueness of a density zero follows.

## Physical phase factor and uniform shape bounds

Do *not* rescale the native Gamma radial \(t\) by \(w^2\) here. Keep independent \(t\sim\Gamma(1/2,1)\), \(R\sim\mathrm{Beta}(1/2,5)\), and uniform \(\theta\). Fold the passive ray sign and put \(b=wt(1-R)\). Define
\[
\mathcal B_w(b)=e^{-2b}\left(E_E\cosh(2bc)-E_P[\Phi(wb/z)\cosh(2bc)]\right).
\]
The actual \(wb/z=w^2t(1-R)/z\) is retained. The total exponential after absorbing the shape's \(e^{2b}\), and including the original Gamma exponential, is exactly \(e^{-t\delta^2}e^{-2wtR(1-\tau)}\). The centered Gaussian displacement in the marker is \(\sqrt{\theta(1-\theta)/(tR)}Y\), independent of \(w\), while its mean is \(1-\theta+\tau\theta w\).

By the exact native mixed inverse-moment bounds in MIXED_EAR_DN_EQUAL_RATIO_EXACT_RADIAL_MASTER_AND_SIGN_OBSTRUCTION.md, uniformly on \(w\in[9/10,11/10]\),
\[
\mathcal B_w(b)=\frac4{5\sqrt\pi}b^{-3/2}+O(b^{-7/4})\quad(b\ge1),
\]
\[
|\mathcal B_w(b)|+ |b\,\partial_b\mathcal B_w(b)|+
 |\partial_w\mathcal B_w(b)|\le C(1+b)^{-3/2}.
\]
The leading term is solely the active Beta endpoint. For its stated remainder, expand the smooth factor \((1-Q)^{5/2}\) at \(Q=0\) and bound by \(C Q\); the other active endpoint is \(O(b^{-7/2})\). The mixed endpoint bounds \(O(b^{-7/4})\) use only \(|\Phi|\le1\), hence still hold uniformly after replacing its argument by \(wb/z\). For the derivative bounds, \(|u\Phi'(u)|\) is bounded on \([0,\infty)\), and differentiating \(e^{-4bV}\) or \(e^{-4b(1-V)}\) with \(b\partial_b\) is controlled by the same exponent with half its coefficient. The corresponding active Beta endpoint bounds also hold with half the coefficient. For small \(b\), these arguments give boundedness where the derivatives are taken at \(b>0\); differentiation under the old law is justified on each compact \(b>0,w>0\). After composing \(b=wt(1-R)\), the \(w\)-derivative of the composed shape factor obeys the same uniform decay.

## Source of the logarithm

The \(\tau=+\) primitive has multiplier \(2at\delta F_\theta^3\); its fair-sign factor is \(1/2\). For the \(R,\theta\)-integrated radial coefficient *after division by \(\delta\)*, include normalization \(8/189\), Gamma \(t^{-1/2}/\sqrt\pi\) and no \(e^{-t\delta^2}\). Its large-\(t\) form is \(L(w)/t+O(t^{-5/4})\), uniformly near equality, with
\[
 L(w)=\frac8{189}\frac{4a}{5\pi}w^{-3/2}
     E_R(1-R)^{-3/2}
     \int_0^1 F_\theta^3 h(1+\delta\theta)d\theta .
\]
For this uniform expansion, \(\mathcal B_w(b)-(4/(5\sqrt\pi))b^{-3/2}\) is bounded by \(Cb^{-7/4}\) on **all** \(b>0\) after enlarging the constant on \(b<1\). The \(R\)-expectation of \((1-R)^{-7/4}\) is finite. For replacing the Gaussian-smoothed primitive by \(h(1+\delta\theta)\), a bound \(C\min(1,(tR)^{-1/2})\le C(tR)^{-1/4}\) follows from boundedness and the 1-Lipschitz property. Its \(R\) expectation against \((1-R)^{-3/2}\) is finite.

After subtracting \(L(w)\mathbf 1_{t\ge1}/t\), the regular residual is uniformly integrable and continuous in \(w\), so multiplying its integral by \(\delta\) gives a finite linear term plus \(o(|\delta|)\). The singular part gives \(2L(1)\delta\log(1/|\delta|)\) plus a finite linear term: \(\int_1^\infty e^{-t\delta^2}dt/t=2\log(1/|\delta|)-\gamma_{\rm Euler}+o(1)\), and \(L(w)-L(1)=O(|\delta|)\). Finally \(E_R(1-R)^{-3/2}=(5\pi/16)(315/256)\) and \(\int F_\theta^3\,d\theta=1+a^2/4\), verifying \(2L(1)=A_{\log}\).

## Other ray terms and the even cusp

For the derivative terms (both ray signs), first omit the Gaussian radial prefactor \(e^{-t\delta^2}\). Their integrated radial densities, as well as their \(w\)-derivatives, are \(O(t^{-2})\) for \(t\ge1\), uniformly near equality. Indeed \(t^{-1/2}(1+b)^{-3/2}\) integrates against the Beta \(R\) law with finite \((1-R)^{-3/2}\) expectation; differentiating the \(\tau=-\) damping gives \(tR e^{-4wtR}\), bounded by a constant. The finite \(t\le1\) region is dominated by \(Ct^{-1/2}\) and its differentiated variant. Thus the undamped derivative terms are continuously differentiable in \(w\); restoring \(e^{-t\delta^2}\) changes them by \(O(\delta^2\log(1/|\delta|))\).

For the \(\tau=-\) primitive, the analogous *undamped* integrated radial density \(G_-(w,t)\) and its \(w\)-derivative are \(O(t^{-3/2})\) on \(t\ge1\). More explicitly its absolute radial integrand is bounded by \(C t^{1/2}(1+b)^{-3/2}R^{-1/2}(1-R)^4 e^{-c tR}\), for fixed \(c>0\); derivative bounds follow from the composed shape estimate, the smooth source factor, bounded \(H\), and \(tR e^{-ctR}\le C e^{-ctR/2}\). On \(R\le1/2\) factor \(O(t^{-3/2})\) from the shape and integrate the \(R^{-1/2}\) damping to gain \(O(t^{-1/2})\); on \(R>1/2\) use the remaining exponential. Thus its undamped integral is continuously differentiable. The change caused by the omitted radial factor is
\[
\int_0^\infty (e^{-t\delta^2}-1)G_-(1,t)\,dt+o(|\delta|),
\]
because the additional variation of \(G_-\) is \(O(|\delta|)\) times an integrable derivative majorant and the damping difference tends pointwise to zero. At equality \(G_-(1,t)\sim-Kt^{-3/2}\), with \(K=(a/(12\pi))\int_0^\infty e^{-4L}L^{-1/2}I(L)dL\), the exact radial density coefficient of the companion equality-tail note. Rescale \(t\) by \(\delta^{-2}\) and use \(\int_0^\infty (1-e^{-s})s^{-3/2}ds=2\sqrt\pi\), obtaining \(2\sqrt\pi K|\delta|+o(|\delta|)\). This is exactly \(A_{\rm even}|\delta|\). The finite core, the regular residual of the \(\tau=+\) primitive, and the continuously differentiable parts supply the finite \(B_{\rm lin}\), without a sign claim for it.


## Differentiated, two-sided audit

The asymptotic above can be strengthened beyond ordered values: for \(\delta\ne0\) tending to zero,
\[
\boxed{\quad \frac{d}{dw}[x F_{\rm DN}(1+\delta)]
 =A_{\log}\log(1/|\delta|)+B_{\rm lin}-A_{\log}
   +A_{\rm even}\operatorname{sgn}\delta+o(1).\quad}
\]
Both one-sided renormalized slopes are finite and differ by \(2A_{\rm even}>0\). In particular the actual physical density is strictly increasing on **a full sufficiently small interval through equality**, at each fixed \(a>0,\Delta>0\). This is stronger than positivity of the difference quotient against the value at equality and does not use it as a proxy for a derivative. The size of the interval is not quantified. Bounds can be made uniform on any compact \(a,\Delta\) set with strictly positive lower endpoints and \(a<2\); then \(A_{\log}\) has a positive lower bound.

For every fixed \(\delta\ne0\), derivatives of the original radial integral have a Gaussian \(e^{-t\delta^2}\) cutoff and the derivative bounds already proved, so differentiation in a local punctured interval is legitimate. The needed limits are as follows.

* For the \(\tau=+\) primitive after division by \(\delta\), write its regular radial residual as \(J(w,t)=[\text{exact coefficient}]-L(w)\mathbf 1_{t\ge1}/t\). The proven uniform bound is \(|J(w,t)|\le C t^{-5/4}\) for \(t\ge1\). Crucially, no derivative of that *asymptotic estimate* is assumed: instead the composed exact shape derivative, the bounded \(h,H\), and the Beta \(R\)-moment directly give \(|\partial_w J(w,t)|\le C/t\) for \(t\ge1\). On \(t\le1\) both are integrable. The derivative of \(\delta\int e^{-t\delta^2}J(w,t)\,dt\) therefore tends to \(\int J(1,t)dt\): the first term is dominated convergence, the explicit \(\partial_wJ\) term is \(O(|\delta|\log(1/|\delta|))\), and the extra factor derivative is bounded by \(C\delta^2\int_1^\infty t^{-1/4}e^{-t\delta^2}dt=O(|\delta|^{1/2})\). Differentiating the separated elementary term \(\delta L(w)\int_1^\infty e^{-t\delta^2}dt/t\) gives its log derivative and constant \(-(\gamma_{\rm Euler}+2)L(1)\) after subtracting \(2L(1)\log(1/|\delta|)\). The \(2L(1)=A_{\log}\) shift relative to the undifferentiated finite linear coefficient is essential.
* For the derivative insertion terms, the already proved \(O(t^{-2})\) bounds on the undamped radial density and its \(w\)-derivative suffice. The term differentiated through the radial cutoff is \(O(|\delta|\log(1/|\delta|))\), and the other term converges to the derivative of the undamped integral.
* For the \(\tau=-\) primitive, \(\int e^{-t\delta^2}\partial_wG_-(w,t)dt\) converges to the undamped derivative by its integrable \(O(t^{-3/2})\) bound. The remaining term is \(-2\delta\int t e^{-t\delta^2}G_-(w,t)dt\). Replacing \(G_-(w,t)\) by \(G_-(1,t)\) costs \(O(\delta^2\int_1^\infty t^{-1/2}e^{-t\delta^2}dt)=O(|\delta|)\). Its limit is \(2K\sqrt\pi\,\operatorname{sgn}\delta=A_{\rm even}\operatorname{sgn}\delta\), by \(G_-(1,t)\sim-Kt^{-3/2}\) and rescaling \(t=s/\delta^2\).

These direct dominated estimates audit both signs in the differentiated expansion. Strict monotonicity follows on each punctured side since the positive logarithmic term dominates the bounded terms. Continuity at equality then gives strict monotonicity across it as well. This is only a local result; it does not determine \(xF_{\rm DN}(1)\) or exclude multiple zeros farther away.
