# First far-width correction for the actual fixed reflected Gaussian DN amplitude

**Result.** Keep the original connected compensated Gaussian, fixed signed source \(a=-1\), and unsubtracted normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\). As \(w\to+\infty\),
\[
 {\cal A}(w)=-\frac{1283\pi}{17920w^2}
 -\frac{719\sqrt\pi}{277200}\big(e^{-1}+\sqrt\pi\,\operatorname{erf}(1)\big)\frac1{w^3}
 +o(w^{-3}).
\]
The first correction in \(I(t)=t^{-2}\mathcal A(1/t)\), \(t=1/w>0\), is linear with strictly negative coefficient, not a leading \(t\log t\) term. The symmetric formal extension is even in \(t\), so the linear term is a boundary-generated \(|t|\) cusp, not an ordinary bulk Taylor term. Nothing here excludes nonanalytic terms at higher order, and no derivative asymptotic for this subleading term is claimed.

## 1. Exact bulk cancellation before differentiation

Use the same published [reciprocal transform](../../certificates/ht-dn-minus-one-full-positive-width-root/FAR_COMPACTIFICATION.md) as in the [leading-coefficient calculation](DN_GAUSSIAN_MINUS_ONE_EXACT_FAR_COEFFICIENT.md): \(b=tz,L=t^2y\). The two rational active kernels are \(K_D=z^4/(z+y)^5, K_P=z^4/(z+y)^4\). In the angular integral let \(d=\theta(1-\theta)\), \(F=1/2+\theta\), \(a_\theta=1-\theta\), \(\epsilon=t^2y\), \(D=d+\epsilon\), \(q=y/D\), \(m_\pm=t a_\theta\pm\theta\). After absorbing the passive carrier attenuation and the Poisson common factor, the exterior shape is
\[
 M(t,z)=e^{-(1+t^2)z}\sum_{j\ge0}(2tz)^{2j}R_j(z)/(2j)!.
\]
Thus it is even in t, has value \(e^{-z}R_0(z)\) at zero, and satisfies
\[
 |M(t,z)-M(0,z)|\le C t^2(z+z^2)e^{-z/2},\quad
 |M(t,z)|\le e^{-z/2},\qquad 0<t\le1/4,
\]
using \(0\le R_j\le1\) and the elementary cosh remainder. In particular the exterior factors have no first-order term.

Similarly absorb the active attenuation into the two phases to replace their weights by \(e^{-(1+t^2)y} e^{\pm2ty}\). The derivative-Gaussian angular density after this change is exactly
\[
 F^4 e^{-(1+t^2)y}\,D^{-1/2}
   \exp[-(y\theta^2+\epsilon a_\theta^2)/D]
     \cosh(2t^3y^2/D).
\]
Indeed the cross term in \(m_\pm^2\) combines with \(e^{\pm2ty}\) into \(2ty(1-d/D)=2t^3y^2/D\). The density is even in t before the singular angular integration.

The signed primitive density is
\[
 F^3 e^{-(1+t^2)y}\big[(t-1)e^{2ty}H_+(t)+(t+1)e^{-2ty}H_-(t)\big],\quad
 H_\pm(t)=D^{-1/2}\int_0^{m_\pm}e^{-qs^2}ds,
\]
also even in t because \(H_+(-t)=-H_-(t)\). Thus the coefficient cannot be found by retaining an uncancelled bulk derivative of either damping factor or either Gaussian phase.

## 2. Primitive term has no first-order boundary layer

For each fixed \(y>0\) put \(\Phi(x)=\int_0^x e^{-r^2}dr\) and \(k=m_\pm\sqrt y/\sqrt D\). Then \(H_\pm=y^{-1/2}\Phi(k)\), and
\[
 \partial_t H_\pm=e^{-k^2}\left[\frac{a_\theta}{\sqrt D}
          -\frac{m_\pm t y}{D^{3/2}}\right].
\]
The first term is dominated by \(d^{-1/2}\) and has its ordinary common pointwise derivative at t=0. For the second use \(|k|e^{-k^2}\le C\), obtaining the bound \(C|t|\sqrt y/(d+t^2y)\). The integrated bound tends to zero for each fixed \(y>0\): with \(a=|t|\sqrt y\), it is at most \(4Ca\log(1+1/(4a^2))\), uniformly bounded for \(a>0\). The primitive itself has \(|H_\pm|\le d^{-1/2}\) in this t range. Differentiated phase prefactors cost at most \(C(1+y)e^{-y/2}\). It follows that the integrated primitive has a continuous angular derivative at t=0, and its evenness gives derivative zero. Its angular difference quotient is uniformly bounded by \(C(1+y)e^{-y/2}\). No formal exchange using an unbounded bare derivative near \(\theta=0\) is needed.

## 3. Gaussian layer at the single surviving endpoint

In the D density the change from the prefactor \(e^{-(1+t^2)y}\cosh(2t^3y^2/D)\) to \(e^{-y}\) contributes an angular difference \(O(t^2(y+y^2)e^{-y/2})\), since \(2t^3y^2/D\le2ty\) and the angular majorant has finite \(d^{-1/2}\) mass. It suffices to compare
\[
 X_t=D^{-1/2}e^{-(y\theta^2+\epsilon a_\theta^2)/D},\qquad
 X_0=d^{-1/2}e^{-y\theta^2/d}.
\]
A uniform majorant for the difference is
\[
 |X_t-X_0|\le C\,d^{-1/2}\min(1,\epsilon/d).
\]
To prove this, split the measure-factor change, the change in the first exponent from d to D, and the extra exponent \(\epsilon a_\theta^2/D\). The middle change for \(\epsilon/d\le1\) uses the uniformly bounded derivative \(x e^{-x}\) against the logarithmic denominator; each part is bounded trivially for \(\epsilon/d\ge1\). Hence the angular difference quotient is bounded by \(C\sqrt y\), uniformly in t, by comparison to \(\theta\) and \(1-\theta\) separately.

For fixed \(y>0\), rescale \(\theta=\epsilon x\) on the left half and \(1-\theta=\epsilon x\) on the right, each extending by zero after its moving cutoff. In both limits the displayed majorant becomes an integrable constant times \(x^{-1/2}\min(1,1/x)\). At the left, the scaled difference tends to \((1+x)^{-1/2}e^{-1/(1+x)}-x^{-1/2}\). At the right, both Gaussians tend to zero for every finite \(x>0\) because their exponents contain \(y\theta^2/D\to+\infty\). Thus only \(\theta=0\) contributes:
\[
 \lim_{t\downarrow0}\frac{D_{\rm ang}(t,y)-D_{\rm ang}(0,y)}t
 =e^{-y}F(0)^4\sqrt y\,J,\qquad
 J=\int_0^\infty\left[\frac{e^{-1/(1+x)}}{\sqrt{1+x}}-\frac1{\sqrt x}\right]dx .
\]
Here \(D_{\rm ang}\) includes the active damping. Integration by parts after \(u=1+x\) gives \(J=-2e^{-1}-4\int_0^1e^{-r^2}dr=-2[e^{-1}+\sqrt\pi\,\mathrm{erf}(1)]\).

All resulting difference-quotient majorants are exponentially integrable in y,z. In particular one may absorb polynomial y factors into an exponential or use the full positive y kernel masses \(1/4,z/3\); there is no simultaneous small-y or small-z exception when passing through the outer integral. Dominated convergence now gives the sole first-order correction
\[
 c_1=(J/16)\int_0^\infty\!\!\int_0^\infty
 e^{-z-y}R_0(z)\sqrt y\,\frac{z^4}{(z+y)^5}\,dy\,dz .
\]

## 4. Exact rational evaluation of the remaining radial factor

If \(Z\sim\mathrm{Exp}(1),G_5\sim\mathrm{Gamma}(5,1)\) are independent, the y integral gives
\[
 \Gamma(3/2)\,\mathbb E\big[R_0(Z) Z^{1/2}/(Z+G_5)^{3/2}\big].
\]
Set \(v=Z/(Z+G_5)\sim\mathrm{Beta}(1,5)\), independent of the total \(U=Z+G_5\sim\mathrm{Gamma}(6,1)\). The factor becomes \(\sqrt v/U\); integration against \(U^{-1}\) reduces its law to Gamma(5,1) with factor \(1/5\). The remaining pin equals \(1-S_5(\sqrt{vX})\) where
\[
 S_5(r)=(64+69r+30r^2+5r^3)/[64(1+r)^6].
\]
This is the exact same BetaPrime pin as in the leading-coefficient calculation. Under \(x=\sqrt X,\ s=\sqrt v\) the polynomial weights are \(\frac{24}{5}(x-x^3-x^5+x^7)\) and \(10s^2(1-s^2)^4\). Using the unequal-power product rule \(\int_{[0,1]^2}x^a s^b f(xs)=\int_0^1 f(r)(r^b-r^a)/(a-b)\,dr\) yields the ascending polynomial coefficients
\[
 (0,2048/105,-512/5,6144/35,0,-2048/5,3072/5,-2048/5,4096/35,0,-512/105).
\]
Its integral is \(256/693\). Multiplying by \(S_5\), substituting \(u=1+r\), and writing the denominator as \(u^6\), the ascending numerator coefficients are
\[
 (8192/21,-237568/105,161792/35,-63488/15,23552/15,0,
 -4864/35,8704/35,-13344/35,25888/105,-200/3,8/5,8/3,-8/21).
\]
The \(u^5\) coefficient is exactly zero. The rational integral of the product is \(17/105\), leaving \(719/3465\). Consequently the double radial integral equals \((\sqrt\pi/10)(719/3465)\) and \(c_1=719\sqrt\pi J/554400\), as stated. All coefficient substitutions and integrations were separately replayed with exact integer fractions.

This is a one-sided expansion at \(t=0\), not an equality expansion at w=1 and not a statement about other signed sources. This is an analytic endpoint calculation; no extrapolation from finite-width numerical data is used.
