# Nonidentical tangent sections: support-width maximum controls the integrated even angular log

For fixed smooth strictly convex planar tangent sections \(U,V\) containing the origin in their interiors, consider only
\[
 {\cal L}_{U,V}(\delta)=
 \int_{U\times V}C_{\rm e}(\delta|X-Y|)\,dX\,dY ,
\]
where \(C_{\rm e}\) is the true moved even angular logarithmic multiplier of canonical mixed \(K_5\). No physical hyperbolic geometry series, finite angular part, or full-period conclusion is made.

Let \(W(\phi)=h_U(\phi)+h_V(\phi+\pi)\) be the support function of \(U-V\). Put \(D=\max_\phi W(\phi)>0\). The directions of longest chords are exactly its maximizing directions: the support bounds every projection of \(X-Y\), and at a maximum \(W'=0\) the corresponding boundary difference is \(D e_\phi\). Assume positive curvature near each relevant supporting endpoint.

## Exact lens constant for nonidentical sections

Writing \(Z=X-Y\), the difference density is \(g(Z)=|U\cap(V+Z)|\). At an outward normal angle \(\phi_0\) realizing a longest chord, the two translated boundaries touch at opposite normals. If a radial point lies depth \(h\) inside the difference-body support at a neighboring direction, their graph separation in a common tangent coordinate \(p\) is
\[
 h\cos(\theta-\phi)-\tfrac12(\kappa_U+\kappa_V)p^2
          +O(|p|^3+h|p|+h^2).
\]
Here \(\theta\) is radial and \(\phi\) the support normal of its boundary point. The tangential part of the radial displacement is only \(O(h)\), already absorbed in the remainder. At the maximum \(\theta=\phi\). Uniformly as the radial direction approaches this maximum, the overlap area consequently has the leading density
\[
 g(Z)=\frac43\sqrt{\frac{2}{\kappa_U+\kappa_V}}\ h^{3/2}(1+o(1)).
\]
The statement follows by taking the positive part of the graph difference, integrating over \(p=O(\sqrt h)\), then rescaling \(p=\sqrt h\,q\); positive curvature controls the support and permits dominated convergence. The curvatures in this expression are evaluated at the two supporting endpoints. This is the local lens proof and does not assume the sections coincide.

## Finite-order support law

Suppose there are finitely many isolated maximizers, and at one of them
\(W(\phi_0+u)=D-c u^{2p}+o(u^{2p})\), \(c>0\), with the corresponding smooth finite-order expansion; \(p\) is a positive integer. The polar radius of the difference body is determined from its vector
\(W e_\phi+W'\tau_\phi\) and direction \(\theta=\phi+\arctan(W'/W)\).
Thus the corresponding radial radius deficit is \(c_{\rm rad}(\theta-\theta_0)^{2p}\) to leading, where
\[
 c_{\rm rad}=c\quad(p\ge2),\qquad
 c_{\rm rad}=\frac{cD}{D-2c}\quad(p=1).
\]
For \(p=1\), \(D-2c=W+W''\) is the positive sum of the two curvature radii. To check the conversion, the radial length is \(\sqrt{W^2+(W')^2}\), and the radial angle has derivative \((D-2c)/D\), giving the stated factor.

Using radial variable \(r=D(\theta)-h\), the integral
\(M_n=\int_{U\times V}|X-Y|^n dX\,dY\) is a polar Laplace integral of \(r^{n+1}g(r e_\theta)\). The normal lens scaling and the single maximizing angular variable give, per such direction,
\[
 M_n\sim
  D^n(D/n)^{5/2+1/(2p)}
  \,D\sqrt{\frac{2\pi}{\kappa_U+\kappa_V}}\,
     \frac{\Gamma(1/(2p))}{p\,c_{\rm rad}^{1/(2p)}} .
\]
To derive the exact constant, integrate \(h^{3/2}\) against the radial exponential (factor \(\Gamma(5/2)\)), and \(e^{-c_{\rm rad}u^{2p}}\) over the scaled angular coordinate (factor \(\Gamma(1/(2p))/(p c_{\rm rad}^{1/(2p)})\)). From the polar measure take \(D\), and simplify \((4/3)\Gamma(5/2)=\sqrt\pi\). Errors can be controlled by rescaling and domination using positive lower bounds for the radial and angular deficits near the maximizing direction; off those neighborhoods a strict distance gap makes contributions exponentially smaller. If different maximizing directions have different \(p\), the largest \(p\) dominates; sum the constants for directions of that highest order.

Multiplication by the established bare angular coefficient
\(c_n\sim(-1)^{n/2+1}\pi\pi^{-n}n^{-3}\), for even \(n\), gives sharp radius \(\pi/D\) and coefficient order
\[
 (D/\pi)^n n^{-(11/2+1/(2p))}.
\]
The corresponding tangent-integrated incoming singularity has exponent \(9/2+1/(2p)\): a logarithm at \(p=1\), otherwise a fractional power. For a direct exponent check, the local deficit density is proportional to \(h^{3/2+1/(2p)}\) by the same lens and angular rescaling, and the fifth derivative of the angular quadratic log behaves as a positive constant times \((z+h/D)^{-3}\) on incoming distance \(z\). Its endpoint integral gives the stated exponent after five integrations. At \(p=1\) the integral is logarithmic. The \(p=1\) Laplace constant also agrees with the two-boundary Hessian proof: \(\det H=(D-\rho_U-\rho_V)/(D\rho_U\rho_V)\) and \(\rho_U+\rho_V=D-2c\), so the constant reduces to \(2\pi/\sqrt{\det H}\) multiplying \(D^n(D/n)^3\).

## Fixed infinitely flat isolated maxima

A separate explicit family illustrates why finite-order smooth maxima do not exhaust the smooth case. Suppose in the same support setting
\[
 D-W(\phi_0+u)\sim c\exp(-q/u^2),\qquad c,q>0,
\]
and the first derivative is of the corresponding exponentially small order \(O(|u|^{-3}\exp(-q/u^2))\), as for the example below. The polar change of coordinates is exponentially close to the identity, and \((W')^2=o(D-W)\); hence the radial deficit has the same equivalent. Its angular Laplace mass at parameter \(k\to\infty\) is asymptotic to \(2\sqrt{q/\log k}\). For proof put \(u=v\sqrt{q/\log k}\): the exponent tends uniformly to zero on \(|v|\le1-\eta\), and beyond \(|v|\ge1+\eta\) on the fixed chart the exponential is negligible by the monotone comparison to its inner boundary (or the equivalent two-sided exponential bounds); then let \(\eta\to0\). This argument does not require guessing an effective finite \(p\).

The per-direction leading moment is therefore
\[
 M_n\sim
  2D\sqrt{\frac{2\pi q}{\kappa_U+\kappa_V}}\,
   D^n(D/n)^{5/2}(\log n)^{-1/2}.
\]
The integrated even angular coefficient has order
\((D/\pi)^n n^{-11/2}(\log n)^{-1/2}\); the extra logarithmic factor cannot be obtained by selecting a finite power exponent. An explicit strictly convex smooth centrally symmetric example takes identical sections of support \(h(\theta)=1-\epsilon\exp(-1/\sin^2\theta)\), extended smoothly at \(\sin\theta=0\), with sufficiently small \(\epsilon>0\). Its only maximizing directions are the antipodal zeros of the exponent, the curvature radius there is one, and the support deficit meets the condition with \(q=1\) (the harmless constant accounts for \(\sin^{-2}\theta=\theta^{-2}+1/3+O(\theta^2)\)). Likewise \(h=1-\epsilon\sin^{2p}\theta\) realizes every fixed finite type \(p\). This classifies the specified flat model and finite types only, not all possible smooth degeneracies.

