# The unique finite tanh cusp tuner is not monotone in marker scale

For the same physical two competing equal-chord DN labels, common orientation, and compensated source, write \(\Delta=B/x\) and \(a(\Delta)=-\gamma_*(\Delta)>0\) for the unique physical cusp tuner. Then \(a'(\Delta)<0\) for all sufficiently small positive \(\Delta\), while \(a'(\Delta)>0\) for all sufficiently large finite \(\Delta\). The two signs are analytical, not inferred from a scan. Thus neither \(a\) nor \(\gamma_*\) is globally monotone in \(\Delta\); the oppositely oriented derivatives for \(\gamma_*\) have the opposite signs. There is at least one interior turning point. There is no numerical threshold or claim that the turning point is unique.

## Exact kernel for varying the marker scale

Let \(m=1-\theta\), \(d=m(1-m)\), \(\sigma=\sqrt{d/r}\), \(F=1+a(m-1/2)\), and \(\mathcal B=\mathrm B(1/2,11/2)=63\pi/256\). Let \(r\) have its normalized cusp Beta law and \(\theta\) be uniform. After the unit exponential radial average, the centered displacement has the ordinary and first-radial-moment densities
\[
f_0(s)=\frac{1}{2\sigma}(1+s^2/\sigma^2)^{-3/2},
\qquad f_1(s)=\frac{3}{4\sigma}(1+s^2/\sigma^2)^{-5/2}.
\]
For the physical marker, write \(H(z)=\mathrm{sech}^2 z\). Then the normalized physical cusp \(\mathcal C=40C\) is exactly
\[
\mathcal C(a,\Delta)=\int_0^\infty H(p/\Delta)K_a(p)\,dp,
\quad
K_a(p)=\int_{\theta,r}\left[
F^4(f_0(p-m)+f_0(p+m))-
2aF^3\int_{p-m}^{p+m}f_1(s)\,ds\right].
\]
The derivative-marker term follows by even pairing. The primitive term follows from writing the odd physical primitive as the integral of its derivative over the signed interval from zero to its argument; the resulting difference of weighted tails is precisely the indicated \(f_1\) interval. The latter density has mass 1 because the exponential \(t\) law has mean 1. The kernel is bounded globally: the weighted \(f_0\) term is dominated by a finite constant times the bounded exact rational unweighted density, while the \(f_1\) interval is at most one.

## Narrow scale: negative derivative

At small positive \(p\),
\[
K_a(p)=K_a(0)-\frac{(1-a/2)^4}{3}\,p+o(p).
\]
Indeed the unweighted two-sided \(f_0\) density has right slope \(-1/3\) at zero, from the exact rational law of MIXED_EAR_DN_CUSP_RATIONAL_LAW_AND_COMPACT_CURVATURE.md (there the averaged two-sided density \(g\) has \(g'(0+)=-1/6\)). Subtract \(F(\theta=1)^4=(1-a/2)^4\) from the multiplier of that density. The residual carries an extra factor \(m\) and is differentiable-even at zero. To justify differentiation, for \(m\le1/2\) use \(m\sup_s|f_0'(s)|\le\mathrm{const}\cdot m/\sigma^2\le2\,\mathrm{const}\); for \(m\ge1/2,\ |p|\le1/4\) the arguments \(p\pm m\) stay bounded away from zero and the Student derivative formula is then uniformly bounded independently of \(\sigma\). The primitive term is also differentiable-even with zero derivative at zero: its differentiated integrand is the difference of \(f_1\) values, each bounded by \(3/(4\sigma)\), and \(1/\sigma\le[m(1-m)]^{-1/2}\) is integrable. The expansion and dominated differentiations are uniform in \(a\) on compact source intervals by their polynomial dependence.

For logistic \(Z\) of density \(\tfrac12 H(z)\), \(\mathcal C(a,\Delta)/\Delta=\mathbb E K_a(\Delta|Z|)\). Differentiation after changing variables to the fixed passive argument gives
\[
\partial_\Delta(\mathcal C/\Delta)
=\Delta^{-1}\mathbb E[(2|Z|\tanh|Z|-1)K_a(\Delta |Z|)].
\]
The score has mean zero; its product with \(|Z|\) has mean \(\mathbb E|Z|=\log2\), both by integration by parts in the logistic density. The expansion at zero therefore gives the exact small-scale derivative limit
\[
\lim_{\Delta\downarrow0}\partial_\Delta(\mathcal C(a,\Delta)/\Delta)
=-\frac{(1-a/2)^4\log2}{3}.
\]
For exchanging the limit, split \(|Z|\le\varepsilon/\Delta\) from its complement. The local \(o(p)\) contributes a vanishing bound with the integrable moment of the score times \(|Z|\); the other portion is exponentially small even after \(1/\Delta\) by global boundedness of \(K_a\). The same reasoning applies uniformly to polynomial source coefficients.

Let \(a_0\) be the unique simple narrow limiting root of \(G_0(a)=K_a(0)\). Its physical bracket was independently certified in the narrow theorem, and simplicity also follows from the projective sign proof applied to the normalized radial-marker limits. Since \(G_0'(a_0)<0\), the implicit finite tuning equation gives
\[
\lim_{\Delta\downarrow0}a'(\Delta)=
\frac{(1-a_0/2)^4\log2}{3\,G_0'(a_0)}<0 .
\]
This proves the sign on sufficiently small positive finite scales, not just at the singular limiting profile.

## Broad scale: positive derivative

For \(d>0\) fixed, substitute \(r=d u/p^2\) in the Beta mixture of \(f_0(p+s)\), \(f_1(p+s)\). For a fixed bounded shift \(s\) (uniformly for \(|s|\le1\)), this yields
\[
p^2\mathbb E_r f_0(p+s)\longrightarrow \sqrt d/\mathcal B,\qquad
p^2\mathbb E_r f_1(p+s)\longrightarrow \sqrt d/(2\mathcal B).
\]
Indeed the prefactors before the integrals of \((1+u)^{-3/2}\) and \((1+u)^{-5/2}\) are respectively \(\sqrt d/(2\mathcal B)\) and \(3\sqrt d/(4\mathcal B)\); their elementary integrals are 2 and \(2/3\). For \(p\ge2\), the same substitution bounds those integrands by powers of \(1+u/4\), uniformly in \(d,s\), since \(p+s\ge p/2\) and the remaining Beta factor is at most 1. Thus the tail limits are dominated in the split variable; the primitive interval has length \(2m\). The exact positive kernel tail is
\[
\lim_{p\to\infty}p^2 K_a(p)=
\lambda(a)=\frac{2(1-a/2)}{\mathcal B}\int_0^1\sqrt{m(1-m)}F^3\,dm
=\frac{64}{63}(1-a/2)(1+3a^2/16).
\]
Here \(F-am=1-a/2\), and the last integral is the symmetric Beta(3/2,3/2) moment. This also proves a uniform bound on \(p^2|K_a(p)|\) for all \(p\ge0\) and compact source ranges.

Differentiate the physical \(\mathcal C\) directly and use \(p=\Delta z\). Dominated convergence gives
\[
\lim_{\Delta\to\infty}\Delta^2\,\partial_\Delta\mathcal C(a,\Delta)
=\lambda(a)\,\mathcal J,\qquad
\mathcal J=\int_0^\infty \frac{2\,\mathrm{sech}^2 z\,\tanh z}{z}\,dz>0.
\]
The integrand after the tail bound is finite at the origin and exponentially small at infinity. The limit is uniform in compact source ranges. The broad limiting cusp is \(G_\infty(a)=1-a-a^3/4-a^4/80\), with simple root \(a_\infty\in(0,1)\) and \(G_\infty'(a_\infty)<0\). The exact implicit equation and coefficient convergence thus give
\[
\lim_{\Delta\to\infty}\Delta^2 a'(\Delta)
=-\frac{\lambda(a_\infty)\mathcal J}{G_\infty'(a_\infty)}>0 .
\]
Both limits apply to the unique physical tuner from the global projective proof. They certify opposite derivative signs without assuming a finite-interval numerical scan or the behavior of any other observable.

Since the unique finite tuner is real analytic on the positive scale axis and its derivative has strict prescribed signs near both ends, all critical points lie in one interior compact subinterval. The derivative is not identically zero, so isolated zeros on that compact subinterval are finite. Thus there are finitely many critical scales and an odd number of sign-changing critical scales; at least one is a strict local minimum of a (strict local maximum of gamma). The proof does not establish exactly one.

The positive broad constant is itself exact: \(\mathcal J=14\zeta(3)/\pi^2\). For \(\Re s>3\), the absolutely convergent exponential series for \(-(\mathrm{sech}^2 z)'=8\sum_{n\ge1}(-1)^{n-1}n^2e^{-2nz}\) gives Mellin transform \(2^{3-s}\Gamma(s)\eta(s-2)\), with \(\eta(u)=(1-2^{1-u})\zeta(u)\). The integral is holomorphic for \(\Re s>-1\) since the marker derivative is \(O(z)\) at zero and exponentially decaying at infinity. Evaluating the continuation at \(s=0\) gives \(8\eta'(-2)=-56\zeta'(-2)=14\zeta(3)/\pi^2\) by the zeta functional equation. This calculation is optional for the strict sign.
