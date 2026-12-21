# Enlarged finite negative ratio window for the physical tuned DN pair

For the same actual labels, oriented density, and tanh marker as [MIXED_EAR_DN_TUNED_FINITE_RATIO_INTERVAL.md](MIXED_EAR_DN_TUNED_FINITE_RATIO_INTERVAL.md), take 99/100 ≤ Δ=B/x ≤ 101/100 and the unique exact physical cusp tuner. Then
\[
x F_{\rm DN}(w;x)<0 \qquad (0<w\le1/2600).
\]
This improves the previously certified near-unity interval by a factor greater than 100. The same constant holds for the common integrated tuner over a positive compact old0 band of near-unity scales if |x1|/min x ≤ 1/2600. Neither intermediate monotonicity nor any narrower localization of a zero is asserted.

**Exact pin majorants.** Write \(\ell(b)=L(b)/M\), \(m=1-\theta\), and use the exact native scale law \(p_z(z)=(\pi\sqrt z)^{-1}E[\sqrt X/(1+zX)]\) from [MIXED_EAR_DN_MIXED_PIN_EXACT_NATIVE_SCALE_LAW.md](MIXED_EAR_DN_MIXED_PIN_EXACT_NATIVE_SCALE_LAW.md). Put \(g(u)=1-(1-2u)e^{-u}\ge0\). For all \(b\ge0\),
\[
0\le\ell(b)\le\frac4{\sqrt\pi}E\sqrt X\,\sqrt b,\qquad
0\le \ell(b)-\frac4{\sqrt\pi}E\sqrt X\,\sqrt b+3EX\,b
 \le\frac{16}{3\sqrt\pi}E X^{3/2}\,b^{3/2}.
\]
In fact \(p_z(z)-z^{-1/2}E\sqrt X/\pi\) is nonpositive, has absolute value at most \(z^{1/2}EX^{3/2}/\pi\), and its integral divided by z is \(-EX=-7/25\). Pair it with \(g(b/z)-3b/z\le0\), and substitute \(u=b/z\). The remaining integral \(\int_0^\infty(3u-g(u))u^{-5/2}du=(16/3)\sqrt\pi\) follows by integration by parts: \((2/3)\int [3(1-e^{-u})+2u e^{-u}]u^{-3/2}du\). Here \(E\sqrt X=256/525\) and \(EX^{3/2}=(12/5)(2/5-2/7-2/9+2/11)\), from the polynomial density. The pin expectation does not require covariance independence.

**Angular and radial constants.** In the normalized regular folded ray use \(t\sim\Gamma(1/2,1)\) and \(R\sim\mathrm{Beta}(1/2,5)\), independent of t and θ (uniform). The exact regular exponent is \(-tw^2+2tw[(1-R)c\,\eta+R\tau]\), where \(|c|\le1\). The mixed loss argument is \(b=w^2 t(1-R)\). The factor \(F=1+a(1/2-\theta)\) obeys \(F\le f(\theta)=1.34-.68\theta\) on \([0,1/2]\) and \(F\le f(\theta)=1.25-.50\theta\) on \([1/2,1]\), since the existing directed source bracket is .50<a<.68. Let \(T_{p,j}=\int_0^1 f(\theta)^p\theta^j\,d\theta\). Rational polynomial integration gives the strict upper rows for j=0,1,2:
\[
T_{4,j}<(1.282,.413,.217),\qquad T_{3,j}<(1.160,.420,.236).
\]
These rationals can be checked directly by expanding each affine power; each monomial on [s,t] contributes \((t^{j+k+1}-s^{j+k+1})/(j+k+1)\).

For the Gaussian-averaged marker, real bounds are \(|h|\le U=101/100,\ |H|\le1,\ |H'|\le H_1=(39/25)/(99/100),\ |H''|\le H_2=2/(99/100)^2\). These follow by differentiating \(\sech^2\) (in particular \(8/(3\sqrt3)<39/25\)). The θ-integrated absolute bounds for the first three unfurled marker Taylor coefficients are \(A+DU t,\ L_0+L_1t,\ J_0+J_1t\), respectively, with the following rational definitions:
\[
\begin{array}{lll}
 A=1.282, & D=1.36(1.160),\\
 L_0=.413H_1, & L_1=1.36(.420+1.160U),\\
 J_0=.217H_2/2, & J_1=1.36(.236 H_1/2+.420).
\end{array}
\]
They follow from the exact ray marker \(F^4\bar H(m+\tau\theta w)-2atF^3(1-\tau w)\bar h(m+\tau\theta w)\). The θ-integrated absolute folded coefficient \(f_2\) is at most
\[
J_0+J_1t+2tR(L_0+L_1t)
 +[t+2t^2((1-R)^2+R^2)](A+DUt).
\]
Here the two independent signs eliminate the mixed cross term and only \(R\tau\) multiplies the odd first-order marker.

Use \(G_j=4j!/7\) as an upper bound for \(E[t^{j+1/2}]=j!/\sqrt\pi\), and the exact Beta moments \(E R=1/11,\ E R^2=3/143,\ E(1-R)^2=120/143\) (the last is 30/( (11/2)(13/2))=120/143). Bounding all square-root attenuation factors \(1-R\) by 1, the physical, pre-normalization coefficients of the two cubic errors are bounded by the exact rationals
\[
\begin{split}
P&=\frac{64}{21}EX^{3/2}(A G_1+DU G_2),\\
Q&=\frac{16}{7}\frac{256}{525}
 [J_0G_0+J_1G_1+\tfrac2{11}(L_0G_1+L_1G_2)
  +A G_1+DU G_2+\tfrac{246}{143}(A G_2+DU G_3)].
\end{split}
\]
Indeed the pure pin remainder multiplies \(f_0\); the mixed cross term uses \(g\ge0\), so the nonnegative pin marginal bound applies when multiplying a uniform-in-shape bound for \(|f_2|\), without factoring an actual joint expectation. Direct rational arithmetic gives \((8/189)(P+Q)<4/5\).

**Even fourth-order remainder.** For complex \(|w|=1/4\) the argument of tanh, including its real Gaussian fluctuation, has imaginary part at most \(25/99\). Thus \(|\tanh|\le1,\ |\sech^2|\le11/10\), the last by \(\cos y\ge1-y^2/2\). The θ-integrated ray modulus is at most \(e^{9t/16}[(11/10)A+(5/4)DUt]\). Evenness and Cauchy's coefficient bound give a factor \(256/(1-16w^2)<257\) multiplying this bound times \(w^4\) on the stated real interval. Both charts have this bound, and \(|\Phi|\le1\) for physical \(b/z\ge0\). Tilted Gamma integration and \(\sqrt7>21/8\) give the total physical fourth-order constant at most
\[
\frac8{189}2\cdot257\left[\frac{11}{10}A\frac{4}{21/8}
  +\frac54 DU\frac{32}{7(21/8)}\right]<125.
\]
Thus \(|xF-Cw-D_{\rm physical} w^2|<(4/5)w^3+125w^4\). At the exact tuner \(C=0\); the [separately verified intermediate tanh certificate](MIXED_EAR_DN_TUNED_QUADRATIC_INTERMEDIATE_TANH.md) gives \(D_{\rm physical}<-1/(960\pi)\) uniformly throughout the source bracket. Since
\[
\frac{4/5+125/2600}{2600}<\frac7{21120}<\frac1{960\pi},
\]
the sign follows. For a positive compact near-unity old0 band using the common tuner, the right-hand bound and quadratic domination are uniform pointwise and the correctly weighted first-order coefficient cancels only after integration. This uses the entire bracket bound, not an identification of the different pointwise tuners.

Run the [exact leading-bound arithmetic](verify_dn_negative_window_constants.py) in Python 3 with no dependencies.
