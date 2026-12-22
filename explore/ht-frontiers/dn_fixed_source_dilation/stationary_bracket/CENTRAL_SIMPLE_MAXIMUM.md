# One simple stationary width in the central DN band

Use the fixed reflected Gaussian with \(a=-1\) and define \(F(w)=w^2\mathcal A(w)\) with the repository's [fixed-source normalization](../README.md). The directed endpoint enclosures for \(F'(w)/w\) are positive at \(293/400=.7325\) and negative at \(321/400=.8025\). All seven closed panels between them have \(F''<-.7842\). Therefore there is exactly one simple stationary point in this band, a strict local maximum of \(F\), not of \(\mathcal A\) by inference.

The first and last panel lower bounds \(F''>-5.072\) and \(F''>-8.435\) propagate the two signs to \(.737\) and \(.7955\), respectively. The root is in \((.737,.7955)\). No count outside the central band is asserted.

Run `node check_central_endpoints.cjs` and `node check_central_curvature.cjs`. The cells enclose the fixed physical integrals, including the common shape pin. No sign is inferred from interpolating center values. The separate omitted small-width head budgets are \(.0011\) for the endpoint jet and \(.0064\) for the curvature (including the far tail). At either omitted radial cutoff \(4096\), the slope is damped at rate at least \((1-.8025)^2\), and the fixed-source analytic derivative majorant with a residual rate \(.005\) gives a tail smaller than \(10^{-20}\).

# Fused exact native F″ jet for a stationary-count certificate

Scope: actual fixed reflected Gaussian a=-1, \(H=e^{-p^2}\), normalized \(\mathcal A=(96\sqrt\pi/5)xF_H\), \(F=w^2\mathcal A\). This is the fused jet used in the accompanying connected stationary-point bracket.

## Cancel the physical exterior factors before bounding

At fixed original b,L use \(a=w^{-1}e^{-\alpha b}\), \(\alpha=(1-w)^2/w\), \(B=\mathcal B_w(b)>0\), \(v=b/w\), \(g=v/(v+L)\), and \(U\) the true signed active ear. Let
\[
 \tau=(1/w-w)b,\quad e=wB'/B,\quad f=w^2B''/B,\quad
 H_0=\tau^2-2wb+(2+2\tau)e+f,\quad H_1=2+2\tau+2e .
\]
The exact exterior jet is
\[
 F''=\int aB[H_0 U+H_1 wU'+w^2U'']\,db .
\]
For example let \(c=w a'/a=-1+\tau\). Then \(w^2a''/a=c^2-c+w c'\), \(w c'=-(1/w+w)b\); the coefficient \(2+3c+c^2+w c'\) reduces to \(\tau^2-2wb\), and \(4+2c=2+2\tau\). This cancellation is lost by computing independent whole-box 2A,4wA′,w²A″.

For the D/P rational active kernel and common damping, set \(K=v^4/(v+L)^m\), \(m=5\) (D) or \(m=4\) (P); \(E=e^{-(1-w)^2L}\). The logarithmic Euler slope is
\[
 k=-4+mg+2w(1-w)L,\qquad k_E=wk'=-mg(1-g)+2w(1-2w)L .
\]
In each signed ear cell the exact coefficient triple for intrinsic angular numerator \(X,X',X''\), after pulling the known conditional cell \(K E\), is
\[
 \left(H_0+(H_1-1)k+k^2+k_E,\quad w(H_1+2k),\quad w^2\right).
\]
Use the same already authenticated physical sign D minus P, actual damping, and prior rational K cell masses; the triple keeps common width and b information. The exact product expansion below checks the formula against 162 rational jets independently of its collection.

For an outward implementation angular \(\mu_\pm=1-\theta\pm w\theta\), \(q=L/(L+d)\), \(G_\pm=e^{-q\mu_\pm^2}\), \(h_\pm=\int_0^{\mu_\pm}e^{-q t^2}dt\) have \(G_\pm'=\mp2q\mu_\pm\theta G_\pm\), \(G_\pm''=(4q^2\mu_\pm^2-2q)\theta^2 G_\pm\), \(h_\pm'=\pm\theta G_\pm\), and \(h_\pm''=-2q\mu_\pm\theta^2G_\pm\). With \(R=e^{-4wL}\), the D second numerator is \(\tfrac12F_\theta^4[G_+''+R(G_-''-8LG_-'+16L^2G_-)]\). The signed P second numerator is
\[
-F_\theta^3[(1-w)h_+''-2h_+'+R((1+w)h_-''+2h_-'-8L((1+w)h_-'+h_-)+16L^2(1+w)h_-)].
\]
Angular endpoint regularization identical to the first-jet packet.

## Physical pinned f and feasible omitted endcaps

At fixed b the sole shape width dependence is the pin \(p=wbX\), hence \(w^2B''=-\sum_j\gamma_{2j}\int\rho_j\mathbb E[(pT)^2 e^{-pT}]\). Use same original positive native bins and scalar T halves as for e; the nonnegative magnitude score attains its unique maximum \(4e^{-2}<.542\) at x=2 and at x≥48 is <\(10^{-17}\). The compact ratio interval uses the same [B_l,B_u], no independent mixture. The safe fallback \(f\in[-1,0]\) follows \(x^2e^{-x}\le1-e^{-x}\) from \(e^x-1\ge x+x^2/2+x^3/6\ge x^2\). Above b=12 use unpinned mixture magnitude bound times .542, and the same B lower for division as the exact wB′ correlated certificate.

For the actual central boxes, the far radial tail uses the existing fixed-source derivative majorant and the damping peel described below. On a prospective central width panel \([.7,.82]\), truncate \(b<1/1024\) with explicit bound <.0063 for the entire F″:
- \(v=b/w<1/700\), \(B\le2\sqrt b\), \(|H_0|<2,\ |H_1|<4\), using \(\tau<.001\), \(0\le e\le1/2\), \(-1\le f\le0\).
- \(|k|\le4+.5L,\ |k_E|\le2+2L\), giving \(|k^2-k+k_E|\le22+6.5L+.25L^2\).
- Intrinsic D derivative bounds through order 2 are \(6,\ 12+12L,\ 36+48L+48L^2\); P are \(9,\ 18+34L,\ 36+103L+134L^2\), from angular masses and the true reflection attenuation. The integrand angular absolute polynomials after fusion are then at most \(420+255L+61.5L^2\) and \(612+605.5L+170.25L^2\). Exact kernel moments for \(L^{0,1,2}\) are \((1/4,v/12,v^2/12)\) and \((v/3,v^2/6,v^3/3)\), so the bound after L integration is \(<107\). The missing passive integral is at most \(107(2/.7)\int_0^{1/1024}\sqrt b\,db<.0063\).

