# Certified small-width left endcap for actual fixed Gaussian F

Use a=-1, \(H=e^{-p^2}\), \(\mathcal A=(96\sqrt\pi/5)xF_H\), and \(F_{\rm obs}(w)=w^2\mathcal A(w)\). Then \(F_{\rm obs}'(w)>0\) for \(0<w\le1/25000\). Combine with the independent negative chart [.9,1) in [SHOULDER_09.md](SHOULDER_09.md): every left stationary point lies in \((1/25000,.9)\). This is an explicit endpoint reduction, not a stationary census.

Use the original source-preserving small-width coordinate \(b=wz\) of [../../DN_FIXED_SIGNED_SOURCE_ELASTICITY_POLE.md](../../DN_FIXED_SIGNED_SOURCE_ELASTICITY_POLE.md). Write \(\mathcal A=\int B(w,z)W(w,z)\,dz\), \(W=e^{-(1-w)^2z}U_w(z)\); primes are total width derivatives **at fixed rescaled z**. The unchanged native shape \(B=\sum_{j\ge0}\gamma_{2j}(2wz)R_j(w^2z)\) has positive \(\Delta_j\), positive native pin density, and \(R_j\le1\). The native \(j=0\) has \(\Delta_0=0\) and \(\int\sqrt X\rho_0=256/525\), giving \(\eta=1024/(525\sqrt\pi)<1.2\). These are the normalization inputs of the old differentiated endpoint proof.

## Quantitative width derivative of the native shape

Let \(A(p)=\mathbb E(1-e^{-pT})\), \(G(p)=\mathbb E[pT e^{-pT}]\), where the exact score variable is \(T\sim\mathrm{BetaPrime}(3/2,1/2)\). Density is \((2/\pi)T^{-3/2}(T/(1+T))^2\). The untempered \(T^{-3/2}\) coefficient gives respectively \(4\sqrt{p}/\sqrt\pi\) and \(2\sqrt{p}/\sqrt\pi\). Since \(1-(T/(1+T))^2\le\min(1,2/T)\) and both test functions are ≤pT, respective nonnegative errors are ≤\((2/\pi)p\int T^{-1/2}\min(1,2/T)dT=(8\sqrt2/\pi)p<4p\). Integral convergence at each endpoint is immediate.

For \(p=w^2z\), \(0<w\le1/4\), use these at \(pX\) and \(\int X\rho_0\le1\). At mode zero the derivative is \(e^{-2wz}[2Q_0(p)/w-2zR_0(p)]\), \(Q_j=\int G(pX)\rho_j\). Its difference from \(\eta\sqrt z\) is at most \(w(8z+4\eta z^{3/2})\) by \(1-e^{-2wz}\le2wz\), \(R_0\le w\eta\sqrt z\). For positive modes put \(\lambda=2wz\): their sum of \(\gamma\)'s is ≤\(\lambda^2/2\), and sum of \(2j\gamma_{2j}\) ≤\(\lambda^2\), by the original Poisson second falling factorial. \(Q_j\le1\). The Euler derivative of every summand is \(\gamma_{2j}[(2j-\lambda)R_j+2Q_j]\). Thus their absolute derivative sum is ≤\((2\lambda^2+\lambda^3/2)/w\). Bounds \(\eta<1.2\), \(\sqrt z\le1+z\), \(z^{3/2}\le z+z^2\), \(w\le1/4\) now give
\[
 |B'-\eta\sqrt z|\le w(13z+13z^2+z^3),\qquad B/w\le1.2(1+z)+.5z^2.
\]

## Active signed ear and explicit moment budget

Use exact original angular Gaussians and primitives with \(\mu_\pm=1-\theta\pm w\theta,\ d=\theta(1-\theta),\ L/(L+d)\le1,\ F=1/2+\theta\). On the same interval \(|\mu_\pm|\le1\), \(|\mu_\pm'|\le1\), and the primitive magnitude and mean derivative are ≤1. Integrated unattenuated D and P absolute envelopes are 6 and 9 since \(\int F^4/\sqrt d=227\pi/128<6\) and \(\int F^3/\sqrt d=11\pi/8<4.4\). Their unattenuated derivative envelopes are \(12+12L\) and \(18+22L\): D Gaussian derivative at most 2 per ray, and the minus ray contributes the additional \(4L\) times half weight; P coefficient, primitive and phase derivatives cost respectively \(2,2,5L\) before the \(F^3\) angular integral. Include derivative of the common damping with factor ≤2L, giving \(e^{-9L/16}(12+24L)\) and \(e^{-9L/16}(18+40L)\). Use \(L e^{-9L/16}\le1\) and actual rational masses \(1/4,z/3\) to obtain \(|U|\le1.5+3z,\ |U'|\le9+20z\). Thus \(|W|\le e^{-z/2}(1.5+3z)\) and \(|W'|\le e^{-z/2}(9+23z+6z^2)\) uniformly, including the limit at zero for purposes of bounding differences.

The known \(c_L=\int\eta\sqrt z W(0,z)dz>.6355\). Apply the product rule under these integrable envelopes and the width integral bound for \(|W(w,z)-W(0,z)|\). Bounding \(|\mathcal A'-c_L|\) yields w times the moment of \(e^{-z/2}\) against
\[
(13z+13z^2+z^3)(1.5+3z)+(2.4+2.4z+.5z^2)(9+23z+6z^2)
=21.6+96.3z+132.6z^2+66.4z^3+6z^4.
\]
Using moments \(2^{n+1}n!\) gives exactly 13532.4. At \(w\le1/25000\), \(\mathcal A'(w)>.6355-13532.4/25000>.094\). Continuity and \(\mathcal A(0)=0\) imply positive \(\mathcal A\) on this endcap; hence \(F_{\rm obs}'=2w\mathcal A+w^2\mathcal A'>0\). No numerical kernel execution or GitHub change.
