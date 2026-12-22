# Improve the small-width scaled derivative endcap to .027

Same actual compensated reflected Gaussian a=-1; \(\mathcal A=(96\sqrt\pi/5)xF_H\) and \(F=w^2\mathcal A\). We show \(F'(w)/w^2>.062\) throughout \(0<w\le27/1000\). With the certified .9 shoulder, every left stationary point lies in (.027,.9); no count there. No numerical kernel replay.

Reuse the exact even active phase regrouping, positive actual ear on \(0<w\le.1\), and pinned passively resummed \(M=e^{-(1+w^2)z}S\) from [ENDCAP_015.md](ENDCAP_015.md). The latter gives
\[
 F'(w)/w^2\ge 2\mathcal A(w)/w-w^2\int(M/w)(96+213z+6z^2)\,dz.
\]
Its previous crude constants bounding the value \(\mathcal A/w\) and the last moment can be improved without changing the active ear envelopes.

The exact physical zero-mode density \((12/5)(1-X)^2(1+X)\) has first moment \(7/25\) by integrating \(X-X^2-X^3+X^4\). Therefore the untempered positive pin error \(4p\) from the established BetaPrime comparison improves the zero-mode pin error to \(0\le\eta\sqrt z-R_0(w^2z)/w\le(28/25)wz\), where \(\eta=1024/(525\sqrt\pi)\). Retain the same exact radial moments instead of replacing \(\sqrt z\) by \((1+z)/2\). The three losses comparing \(\mathcal A/w\) to \(c_L>.6355\) are bounded by:
- pin error \((28/25)w\int e^{-z}z(1.5+3z)\,dz=8.4w\);
- passive damping error \(w^2\eta\int e^{-z}z^{3/2}(1.5+3z)\,dz=(1024/525)(27/4)w^2\);
- active evenness error \((w^2/2)\eta\int e^{-z}\sqrt z(96+210z)\,dz=(1024/525)(411/4)w^2\).
Together these give \(\mathcal A/w>.6355-8.4w-(1024/525)(219/2)w^2\).

For the derivative loss, use \(M/w\le e^{-\beta z}[\eta\sqrt z+2wz^2]\), \(\beta=1-2w\) by the same positive higher-mode Poisson tail. Integrating and rounding the factor \(\beta^{-1/2}\le\beta^{-1}\) gives the rational upper
\[
 \frac{1024}{525}\left[\frac{48}{\beta^2}+\frac{639}{4\beta^3}+\frac{45}{4\beta^4}\right]
 +2w\left[\frac{192}{\beta^3}+\frac{1278}{\beta^4}+\frac{144}{\beta^5}\right].
\]
Every term is nondecreasing in w. At \(w=27/1000,\ \beta=473/500\), exact integer cross multiplication bounds this strictly by 609. The resulting last lower bound is \(2[.6355-8.4(.027)-(1024/525)(219/2)(.027)^2]-609(.027)^2>.062\), again exact rational (truncated display .062043525). This uses the same physical source throughout, with no grid, broad scan, or GitHub write.
