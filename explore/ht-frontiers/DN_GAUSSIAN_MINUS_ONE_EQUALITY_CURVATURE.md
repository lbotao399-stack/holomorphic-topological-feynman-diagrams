# Equality curvature of the actual fixed a=−1 Gaussian DN amplitude

**Theorem.** Keep the original unsubtracted physical normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\), same compensated Gaussian and fixed signed source \(a=-1\). Let \(\delta=w-1,\ s=|\delta|\), \(L_s=\log(1/s)\). Then on the punctured equality collar,
\[
 \mathcal A''(1+\delta)=\frac{2k}{\delta}+\Gamma_{\rm eq}L_s+O(1),\qquad
 2k=\frac{5\pi}{16}\operatorname{erf}(1),\quad
 \Gamma_{\rm eq}=\frac{15\pi}{16}\operatorname{erf}(1)-\frac{263\sqrt\pi}{160e}>0 .
\]
In particular the value is strictly concave just below equality and strictly convex just above it. For the even observable \(S(s)=\mathcal A(1+s)+\mathcal A(1-s)-2\mathcal A(1)\),
\[
 S''(s)=2\Gamma_{\rm eq}L_s+O(1)>0,\qquad
 S'(s)=\frac{16}{5}P_\infty+2\Gamma_{\rm eq}sL_s+O(s)
\]
for all sufficiently small positive s (no explicit new collar radius claimed). The curvature theorem is proved by differentiating the exact components under controlled integrals; **it is not obtained by differentiating the previously established \(O(s^2)\) value error**.

Use the physical principal decomposition and definitions in [the principal decomposition](DN_GAUSSIAN_MINUS_ONE_NEXT_EQUALITY_LOG.md). The finite slope constants \(C_\pm\) come from the original published finite-constants and explicit-log-Lipschitz source notes. Here \(P_\infty=-U_0^-(1)>0\) is the actual equality plateau, evaluated in [the exact plateau evaluation](DN_GAUSSIAN_MINUS_ONE_EQUALITY_PLATEAU.md). We retain \(c=4/(5\sqrt\pi)\), \(K_0=B(1/2,7/2)=5\pi/16\), \(k=cK_0H(1)\), \(\alpha=\delta^2/w\). The following estimates apply on compact punctured collars and extend as stated by uniform domination.

## 1. Bounded second derivatives of all omitted sectors

The integral of the exact residual \(R_w(b)U_w(b/w)\) with passive attenuation, the native \(b<1\) part, the plus-Gaussian smoothing and minus-Gaussian term, and the reflected minus-primitive difference from its plateau have uniformly bounded second derivatives on the punctured collar. The preceding exact decomposition gives the actual bounds, not just their value consequence: the shape residual and its first two w derivatives are O\((b^{-9/4})\), ear bounds are \(O(1),O(\sqrt b),O(b)\), and passive derivatives can be bounded by \(O((1+b)e^{-c_0s^2 b})\) at order two. The D smoothing ear bounds are \(O(b^{-1}),O((1+\log b)/b),O(b^{-1/2})\); the minus plateau errors are \(O(b^{-1}+s^2),O(b^{-1}+s),O(b^{-1}+1)\) and multiply the actual attenuation factors. Thus none contributes logarithmic curvature.

For the remaining plus smoothing, write the actual omitted value as \(-\delta F(w)\) with
\(F(w)=c\int_1^\infty a_w(b)b^{-3/2}E_w(b)\,db\), \(a_w=w^{-1}e^{-\alpha b}\).
The true smoothed-minus-unsmoothed angular primitive difference, including its derivatives before radial weights, is bounded by \(CL^{-1/2}\min(1,L^{-1})\) up to order two. The radial derivatives \(|W'|\le C\sqrt L,|W''|\le CL\) and bounded relative derivatives of \(K_P\) give
\[
 |E_w|=O(1),\quad |E'_w|=O(1+\log b),\quad |E''_w|=O(\sqrt b).
\]
For the last bound use \(\int_1^\infty L^{-1/2}K_PdL=O(\sqrt b)\). Keep the precise passive derivative bounds
\[
 |a_w'|\le C(1+s b)e^{-c_0s^2b},\qquad
 |a_w''|\le C(1+b+s b+s^2b^2)e^{-c_0s^2b}.
\]
They show \(F'=O(1)\): the only growing power is controlled by \(s\int_1^\infty b^{-1/2}e^{-c_0s^2b}db=O(1)\). For \(F''\), the terms with \(b,s^2b^2\) cost \(O(1/s)\); the cross term with \(s b(1+\log b)\) costs \(O(1+L_s)\), and the \(E_w''\) term costs \(O(1+L_s)\). Hence \(F''=O(1/s)\), and the exact derivative \((-\delta F)''=-2F'-\delta F''\) is bounded. This is the extra bound needed for curvature, beyond the earlier Lipschitz control of \(F\).

## 2. Differentiate each principal expression directly

**Minus plateau.** Its value is \(cU_0^-(w)w^{-1}Q_1(\rho)\) with \(\rho=s/\sqrt w\),
\[
 Q_1(\rho)=\int_1^\infty b^{-3/2}e^{-\rho^2b}db
      =2e^{-\rho^2}-2\sqrt\pi\,\rho\,\operatorname{erfc}(\rho).
\]
The smooth prefactor has bounded derivatives, and \(Q_1,Q_1',Q_1''\) and the one-sided derivatives through order two of \(\rho(w)\) are bounded. Thus the ordinary punctured second derivative is \(O(1)\), despite the cusp jump at the missing point.

**Plus primitive.** The exact scalar factor is
\[
 I_P(\alpha)=\int_0^\infty p(r)\,E_1(\alpha(1+r))\,dr,\qquad
 p(r)=r^{-1/2}(1+r)^{-4},
\]
and the actual term is \(-\delta\,c\,g(w)I_P(\alpha)\) with \(g(w)=H(w)w^{-3/2}\). For \(Q(x)=E_1(x)+\log x+\gamma\), use
\[
 Q'(x)=\frac{1-e^{-x}}x=\int_0^1 e^{-\tau x}d\tau,\qquad
 Q''(x)=-\int_0^1\tau e^{-\tau x}d\tau.
\]
The first two derivatives are bounded, and \(\int p(r)(1+r)^2dr<\infty\). Thus
\(I_P(\alpha)=-K_0\log\alpha+\mathrm{const}+R_P(\alpha)\) with \(|R_P|\le C\alpha\), \(|R_P'|+|R_P''|\le C\), and the ordinary second w derivative of the corresponding \(-\delta c g R_P\) is bounded. Substituting \(\log\alpha=-2L_s-\log w\), the singular terms in the **exact** twice-differentiated principal are
\[
 \frac{2cK_0g(1)}{\delta}-4cK_0g'(1)L_s+O(1).
\]
Here \(g'(1)=H'(1)-(3/2)H(1)\), \(H'(1)=71/(80e)\), \(H(1)=(5/4)h(1)\). The Taylor remainder in \(g\) is smooth; derivatives of its product with \(\delta L_s\) are \(O(sL_s)\) at order two, so no generic value error is differentiated.

**Plus Gaussian.** Write its exact scalar as
\[
 I_D(\alpha)=\int_0^\infty q(r)\int_1^\infty b^{-2}e^{-\alpha b(1+r)}db\,dr,
 \qquad q(r)=r^{-1/2}(1+r)^{-5}.
\]
The smooth prefactor is \(c\,a_D(w)w^{-1/2}\), with \(a_D(1)=121/(160e)\). Inside \(\alpha>0\) direct differentiation gives
\[
 I_D'(\alpha)=-\int q(r)(1+r)E_1(\alpha(1+r))dr
              =K_0\log\alpha+O(1),\qquad
 I_D''(\alpha)=\frac1\alpha\int q(r)(1+r)e^{-\alpha(1+r)}dr
              =K_0/\alpha+O(1).
\]
The errors follow from the same \(Q\) bound and the finite second r moment. Since \(\alpha''=2+O(s)\) and \((\alpha')^2/\alpha=O(1)\), the actual second w derivative is
\(-4cK_0a_D(1)L_s+O(1)\). The first-derivative cross terms of the smooth prefactor are \(O(s L_s)\) and the value term is bounded.

Summing gives the announced coefficients. In particular the cancellation of \(2k/\delta\) in \(S''(s)\) is exact. Integrating \(S''\) from the already established finite limit \(S'(0+)=C_+-C_-=(16/5)P_\infty\) gives the stated first-derivative law.

## 3. Distributional form (optional exact consequence)

Locally across \(w=1\), as distributions, writing \(d_1\) for the Dirac mass at 1,
\[
 D_w^2\mathcal A
 =2k\,\mathrm{pv}\frac1{w-1}
   +\frac{16}{5}P_\infty\,d_1
   +\Gamma_{\rm eq}\log\frac1{|w-1|}+R(w),\qquad R\in L^\infty_{\rm loc}.
\]
To see there is no further atom, subtract the exact \(-2k L_s\) from \(\mathcal A'\) and its finite jump \(C_+-C_-\) as a step. The remaining function has equal finite one-sided limits and integrable classical derivative \(\Gamma_{\rm eq}L_s+O(1)\), hence is locally absolutely continuous. The logarithm differentiates to the displayed principal value. This distinguishes the actual derivative’s delta cusp from the unknown finite-part convention: the atom weight is the physical plateau jump, not J.

The result is local and does not use a numerical width atlas.

A further direct consequence is the shape of the physical signed log-absolute elasticity \(\mathcal E=w\mathcal A'/\mathcal A\) near equality, where \(\mathcal A(1)<0\) keeps the denominator away from zero. The differentiated ratio gives \(\mathcal E'(1+\delta)=2k/(\mathcal A(1)\delta)+O(L_s^2)\): substitute the actual curvature formula, \(\mathcal A'=O(L_s)\), and \(\mathcal A(1+\delta)-\mathcal A(1)=O(sL_s)\). Consequently its second singularity at equality is approached strictly increasingly on the left and left strictly decreasingly on the right, not just divergent in value. This does not extend those monotonicities away from a sufficiently small collar.
