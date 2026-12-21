# Actual equality-value reduction for distant translated physical markers

Use the normalized translated marker and unique tuned source of [the translated-marker theorem](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_TUNER_AND_PURE_EQUALITY_CUSP.md). Let \(S(b)=\mathcal B_1(b)\) be the exact covariance-weighted shape at observation ratio one in [the separated kernel](MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md). Then
\[
\lim_{P\to\infty} P^2 xF_{\rm DN,P}(1)=\frac{35}{1024}\int_0^\infty S(b)\left(\frac1b-\frac43\right)db.
\]
This is about the full equality amplitude, unlike the pure cusp coefficient. The remaining single signed shape integral is not evaluated here.

Change \(L=z/P^2\) in the separated physical kernel at \(w=1\). For fixed interior angular split, write \(d=\theta(1-\theta)\), \(m=1-\theta\), and \(g=\sqrt{z/(\pi d)}e^{-z/d}\). Then \(P\bar H_{z/P^2}(\mu_\pm)\to2g\) because the two derivative bands each have unit mass, whereas \(P\bar h_{z/P^2}(\mu_\pm)\to2\mu_\pm g\) by the exact paired Gaussian threshold integral. The means are \(\mu_+=1\), \(\mu_-=2m-1\). The primitive plus term vanishes identically at equality. For \(P\ge4\) and all these means, the threshold rays after shifting by the mean have absolute coordinate at least \(P-2\), giving the common bound \(C\sqrt{z/d}e^{-z/(4d)}\) for the two scaled convolutions, with extra factor \(|\mu_\pm|\) for the primitive. On writing \(t=b+L\), the derivative factor \(b^4/(b+L)^5\le1/b\), and the primitive factor \(b^4/(b+L)^4\le1\). Since \(S(b)=O(\sqrt b)\) at zero by the pin-deficit law and \(S(b)=O(b^{-3/2})\) at infinity by the exact shape bound, both \(|S|/b\) and \(|S|\) are integrable. The scaled \(z\) bound integrates against \(z^{-1/2}dz\) to \(C\sqrt d\); the source is bounded uniformly since \(a_P\to2\). Hence dominated convergence holds jointly, including the two degenerate angular endpoints.

Set \(J_j=\int_0^1 m^j\sqrt{m(1-m)}dm=\mathrm B(j+3/2,3/2)\). Now \(\int_0^\infty z^{-1/2}g\,dz=\sqrt d/\sqrt\pi\), \(J_4=21\pi/1024\), and \(J_4/J_3=3/4\). Thus the angular derivative factor is \(2(16J_4)/\sqrt\pi\); the primitive factor is \(8(8)(2J_4-J_3)/\sqrt\pi\), which is \(4/3\) times the derivative factor. Combining the outer normalization \(5/(96\sqrt\pi)\) yields \(35/1024\).


## Removing the last Laplace variable

For the active shape let \(Q\sim\mathrm{Beta}(3/2,7/2)\) and its independent fair ray rate be \(r=4Q\) or \(4(1-Q)\). For the exact native mixed \((V,z)\), use its independent fair ray \(v=4V\) or \(4(1-V)\), and set \(u=1/z\), \(s=v+u\), retaining native correlation. The physical Wick multiplier is \(\Phi(b/z)=(1-2bu)e^{-bu}\) before the native average. Therefore the signed integral is exactly
\[
\mathbb E_{\rm mixed}\left[\log s+\frac4{3s}+\frac{2u}{s}-\frac{8u}{3s^2}\right]-\frac{41}{20}.
\]
For the inverse-\(b\) part use Frullani with \(e^{-rb}-e^{-sb}\); its absolute \(b\)-integral is \(|\log s-\log r|\) conditionally. Both log moments are finite: active Beta rates have finite log, mixed \(s\le4+u\) and \(s\ge v\), with strictly positive mixed inverse moments of \(V,1-V\) from the native shape proof and positive moments of \(u\) of order less than \(1/2\) from the exact marginal. The remaining terms use positive inverse powers and \(u\le s\), with \(E[1/s]\le E[1/v]<\infty\). Integration gives \(E(e^{-sb})\mapsto E[1/s]\) and \(bu e^{-sb}\mapsto E[u/s^2]\). The active constants are \(E[\log r]=9/20\) and \(E[1/r]=6/5\), from the half-integer Beta derivatives. This makes the residual equality-value sign a single explicit, log-plus-rational expectation over the true mixed shape, with no radial scan.


## Fixed finite ratio and a positive sequential large-ratio limit

The same joint convergence is valid at each fixed \(w>0\); the only changes are that the means are \(m\pm w(1-m)\), which remain bounded for fixed \(w\), and the shape is \(S_w(b)=\mathcal B_w(b)\). For \(w\ne1\), the explicit radial exponential suffices at infinity; the pin deficit remains \(O(\sqrt b)\) at zero. The primitive scaled angle is \(4[(1-w)\mu_++(1+w)\mu_-]F_\theta^3g=8[m-w^2(1-m)]F_\theta^3g\). Consequently its ratio to the derivative angular factor is \(2(1-w^2/3)\), and
\[
G(w):=\lim_{P\to\infty}P^2xF_{\rm DN,P}(w)
=\frac{35}{1024}\int_0^\infty S_w(b)e^{-(w-1)^2b/w}
\left[\frac1b-\frac2w+\frac{2w}3\right]db .
\]
As \(w\to\infty\), put \(b=\beta/w\). Then \(S_w(\beta/w)\to1-E\Phi(\beta/z)\) by bounded convergence, and the last differential becomes \((1/\beta+2/3-2/w^2)d\beta\). For \(w\ge2\) the radial exponential is bounded by \(e^{-\beta/4}\). At \(\beta\le1\), using the exact pin deficit \(1-E\Phi(\beta/z)=O(\sqrt\beta)\), \(|\Phi|\le1\), and the paired phase rates in \([0,4]\), gives the uniform \(O(\sqrt\beta)\) bound on \(S_w(\beta/w)\); elsewhere an absolute bound 2 suffices. Hence
\[
\lim_{w\to\infty}G(w)=\frac{35}{1024}\int_0^\infty e^{-\beta}
(1-E\Phi(\beta/z))(1/\beta+2/3)d\beta>0.
\]
Strictness holds since \(\Phi(q)<1\) for \(q>0\). Thus for every sufficiently large **fixed** finite \(w\), the actual translated-marker value at its exact tuner is positive for all sufficiently large \(P\) (threshold may depend on \(w\)). This does not interchange the two limits, or assert a sign at \(w=1\).


See the [rigorous positive equality certificate](MIXED_EAR_DN_REMOTE_EQUALITY_VALUE_POSITIVE.md) and the [separate positive slope margin](MIXED_EAR_DN_REMOTE_EQUALITY_CUSP_LINEAR_DRIFT.md) for directed conclusions at equality itself.
