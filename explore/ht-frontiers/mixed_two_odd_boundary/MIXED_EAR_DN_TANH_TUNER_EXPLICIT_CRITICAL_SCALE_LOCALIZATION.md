# Explicit finite localization of all tuner critical scales

For the two named physical DN labels and the unique pointwise cusp tuner in the established orientation, write \(a(\Delta)=-\gamma_*(\Delta)\), \(\Delta=B/x\). The logistic scale formulas and the exact finite source brackets give the explicit derivatives
\[
a'(\Delta)<0\quad(0<\Delta\le1/1100),\qquad
a'(\Delta)>0\quad(\Delta\ge2048).
\]
Thus every critical point and every turning point lies in the explicit finite open interval \((1/1100,2048)\), and at least one interior strict minimum occurs there. The result does **not** prove that there is only one critical point, or that the displayed localization is close to optimal. The sign pertains to the pointwise tuner, not common tuner variation across an arbitrary old0 band.

All kernel definitions, the exact two-sided unweighted Student law, and the implicit derivative convention are as in MIXED_EAR_DN_TANH_TUNER_NONMONOTONE_SCALE.md. Set \(G=\mathcal C/\Delta\). The sign of \(a'(\Delta)\) at the root equals the sign of \(\partial_\Delta G\), or of \(\partial_\Delta\mathcal C\), since the source derivative is strictly negative.

## Narrow derivative with explicit error

For \(\Delta\le1/1100\) the certified low bridge has \(a\in[.4,.6]\). With \(F_0=1-a/2\), split the weighted \(\mathcal C\) density term into \(F_0^4\) times the unweighted folded density and a residual weighted by \(F^4-F_0^4\). On the source bracket \(|F^4-F_0^4|\le(53/10)m\) and \(|2aF^3|\le27/10\).

For \(0\le p\le1/10\) we show \(|K_a''(p)|<28\) for positive \(p\), using these weights after subtracting the sloped unweighted density. The centered Student dispersions \(\sigma^2=m(1-m)/r\) satisfy
\[
\sup |f_0''|\le 3/(2\sigma^3),\qquad \sup |f_1''|\le15/(4\sigma^3).
\]
These follow by differentiating the displayed Student formulas; the elementary ratios \(|4u-1|/(1+u)^{7/2}\) and \(|6u-1|/(1+u)^{9/2}\) are at most 1 for \(u\ge0\), using the quadratic Taylor lower bound of the denominators for their positive-numerator ranges. On \(m\le1/2\), the primitive \(f_1\) interval contributes second derivative bounded by \(2m\sup|f_1''|\). Also \(\int_{m\le1/2}m\,\mathbb E_r(\sigma^{-3})\,dm\le4\mathbb E(r^{3/2})<4(19/500)\), using \(\mathbb E(r^{3/2})=4/(143\mathcal B)\) and \(\mathcal B>3/4\). Thus the total narrow-source residual on \(m\le1/2\) contributes in absolute value at most
\[
(53/10\cdot3+27/10\cdot15/2)\cdot4(19/500)<5.5.
\]
On \(m\ge1/2\), the endpoint arguments \(p+m\) and \(p-m\) have magnitudes at least \(m\) and \((4/5)m\). Uniform Student tail bounds are \(|f_0''(u)|\le(6/5)|u|^{-3}\), \(|f_1'(u)|\le(2/5)|u|^{-2}\). Indeed in their scaled expressions the remaining positive factors are bounded by \(6z/(1+z)^{5/2}\) and \((15/4)z^2/(1+z)^{7/2}\), with \(z=\sigma^2/u^2\); maximize at \(z=2/3\) and \(4/3\). The \(m\)-integral \(\int_{1/2}^1 m^{-2}\,dm=1\). The high-\(m\) residual contributes at most
\[
(53/10)(6/5)(1+125/64)+(27/10)(2/5)(1+25/16).
\]
The unweighted two-sided density equals \(2g(p)\) in the rational cusp law; its second derivative on this interval is at most \(32(6/5)\mathbb E r^2\le32(6/5)/56\). The rational sum of these bounds is less than 28. This also justifies the differentiated integrals by the explicit dominating estimates. Therefore the exact first derivative at zero from the nonmonotonicity proof gives
\[
|K_a(p)-K_a(0)+F_0^4p/3|\le14 p^2,\qquad 0\le p\le1/10.
\]

For positive logistic \(Z\) with density \(H=\mathrm{sech}^2\), put \(S(Z)=2Z\tanh Z-1\). Its weighted absolute second moment is bounded by \(\mathbb E(|S| Z^2)\le4\), from \(|S|\le2Z+1\) and \(H(Z)\le4 e^{-2Z}\). The normalized derivative error after subtracting the exact leading derivative \(-F_0^4\log2/3\) is therefore at most \(56\Delta\) on \(Z\le1/(10\Delta)\). On the complementary logistic tail use \(|K_a|\le5\) globally (bounded unweighted folded density and primitive interval at most 1), \(F_0^4/3\le1/3\), and \(\Delta\le1\). With \(\tau=1/(10\Delta)\ge110\), the resulting tail error is bounded by \(240\tau^3 e^{-2\tau}<1/1000\). For \(\Delta\le1/1100\), the total \(56/1100+1/1000\) is strictly below \((7/10)^4(69/100)/3\le F_0^4\log2/3\). Hence \(\partial_\Delta G<0\) on the asserted finite range.

## Broad derivative with explicit tail correction

For \(\Delta\ge2048\), the broad source bracket has \(a\in(0,1)\). In the notation of the nonmonotonicity proof, for \(p\ge4\), shifts \(|s|\le m\le1\), and \(z=p+s\), one has \(|z|\ge3p/4\), \((p/z)^2\le16/9\) and \(|(p/z)^2-1|\le4|s|/p\).

The substitution \(u=z^2 r/d\) gives elementary uniform approximations
\[
\left|z^2\mathbb E_r f_0(z)-\sqrt d/\mathcal B\right|\le\frac{11 d}{2\mathcal B |z|},\quad
\left|z^2\mathbb E_r f_1(z)-\sqrt d/(2\mathcal B)\right|\le\frac{21 d^{3/2}}{4\mathcal B z^2}.
\]
To see this, write \(U=z^2/d\). The respective positive integrals have factor \((1-u/U)^{9/2}\) on \(0<u<U\); replacing it by 1 and extending to infinity incurs error at most \(11/\sqrt U\) for exponent \(3/2\), and \(7/U\) for exponent \(5/2\). Use \(1-(1-v)^{9/2}\le(9/2)v\), the elementary tails of \((1+u)^{-3/2}\), \((1+u)^{-5/2}\), and the latter finite first moment \(4/3\).

After converting \(z^2\) to \(p^2\), the prefactor errors for \(f_0,f_1\) are bounded respectively by
\[
\frac{(352/27)d+4|s|\sqrt d}{\mathcal B p},\qquad
\frac{(112/27)d^{3/2}+2|s|\sqrt d}{\mathcal B p}.
\]
The primitive interval in \(s\) has length \(2m\). Using \(|F^4|\le6,\,|2aF^3|\le7\), integrating the corresponding elementary split moments gives
\[
|p^2K_a(p)-\lambda(a)|
\le\frac{12[(352/27)/6+\pi/4]+7[(224/27)(3\pi/256)+4(5\pi/128)]}{\mathcal B p}
<\frac{56}{p}\qquad(p\ge4).
\]
For all \(p\le4\) one has \(|p^2 K_a(p)-\lambda(a)|<46\): use \(|K_a|\le6(130/252)+7\) on \(p\le2\), and on \(p\ge2\) the density beta majorants \(p^2\mathbb E f_0(p+s)\le4\sqrt d/\mathcal B\), \(p^2\mathbb E f_1(p+s)\le2\sqrt d/\mathcal B\). In both cases \(|p^2K_a|<44,\ \lambda(a)<2\).

In the exact differentiated formula, write \(W(z)=2H(z)\tanh z/z\); \(W(z)\le2\) and \(\int_1^\infty W(z)/z\,dz\le2\). Split its error against the positive tail limit \(\lambda(a)\mathcal J\) at \(z=4/\Delta\) and \(z=1\). This gives total error at most \((480+112\log\Delta)/\Delta\) for \(\Delta^2\partial_\Delta\mathcal C\). This bound decreases for \(\Delta\ge2048\) and is already strictly less than \(7/10\) there by \(\log 2<7/10\). The main limit satisfies \(\lambda(a)\mathcal J>(1/2)(14/10)=7/10\), using the exact \(\mathcal J=14\zeta(3)/\pi^2\). Therefore the actual finite broad derivative is positive as asserted.
