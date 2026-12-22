# Third exact term of the native Gaussian equality J tail

**Result.** Fix the original compensated Gaussian with signed source a=−1 and actual normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\). Let \(j(b)=\partial_w f_w(b)|_{w=1}+k\,\mathbf1_{b\ge1}/b\) be the **unit-cutoff renormalized native density for J**, not the actual width derivative. Then
\[
 j(b)=cQ_\infty b^{-3/2}
       +\beta_J b^{-2}+O(b^{-2-1/100}),\qquad
 \beta_J=\frac{95\pi}{512}\operatorname{erf}(1)
           -\frac{5117\sqrt\pi}{10240e}>0 ,
\]
where \(c=4/(5\sqrt\pi)\) and \(Q_\infty=(U_0^-)'(1)-U_0^-(1)-G_h\) is the exact scalar in [the exact plateau derivative calculation](DN_GAUSSIAN_MINUS_ONE_EXACT_J_TAIL_COEFFICIENT.md). The coefficient is approximately .1653874. In particular the integrated tail has the constructive expansion
\[
 \int_B^\infty j(b)\,db=\frac{2cQ_\infty}{\sqrt B}+\frac{\beta_J}{B}
     +O(B^{-1-1/100}).
\]
The rate is intentionally loose; the proof below gives a bounded-error prescription from positive coefficient, Chernoff and endpoint estimates rather than a fit. No explicit optimized onset or improved complete J interval is claimed.

## 1. Exact next linked shape term at equality

Write \(B(b)=\mathcal B_1(b)\) for the actual pin-weighted positive shape, \(B'=\partial_w\mathcal B_w|_{w=1}\) at **fixed b**. The native source pins give
\[
 B=A_{\rm act}-M,\quad
 A_{\rm act}=\tfrac12\mathbb E[e^{-4bq}+e^{-4b(1-q)}],
 \quad q\sim {\rm Beta}(3/2,7/2),
\]
\[
 M=e^{-2b}\sum_{j\ge0}\frac{(2b)^{2j}}{(2j)!}
           \int_0^1 [1-A_{\rm pin}(bX)]\rho_j(X)dX .
\]
These are the actual related terms, not independent rate/pin draws. Sources: the published [all-mode pin certificate](../../certificates/ht-dn-analytic-positive-deficit-all-native-modes/README.md) and [Poisson fixed-source pin calculation](../../certificates/ht-dn-analytic-positive-deficit-all-native-modes/ht-dn-Poisson-linked-fixed-source-mixture.md); the exact fair active rates also appear in `MIXED_EAR_DN_GAUSSIAN_J_EXACT_SHAPE_MELLIN_REDUCTION.md`. Watson expansion of \(q^{1/2}(1-q)^{5/2}\) through its linear correction at 0 (split at 1/2; remaining endpoint first contributes \(O(b^{-7/2})\)) gives
\[
 A_{\rm act}=c b^{-3/2}-(15/16)c b^{-5/2}+O(b^{-7/2}).
\]
The coefficient ratio is \(-(5/2)\Gamma(5/2)/(4\Gamma(3/2))=-15/16\).

To evaluate M, let \(J_b\) be half of a Poisson\((2b)\) count conditioned to be even. Its conditioning probability \(e^{-2b}\cosh(2b)\) tends to \(1/2\); its \(J_b/b\) concentrates at 1, with \(E|J_b/b-1|\le b^{-1/2}\) and exponentially small probability outside \([b/2,2b]\). Split the native density at \(X=z/b\). The [exact native left scaling theorem](../../certificates/ht-dn-analytic-positive-deficit-all-native-modes/ht-dn-native-left-scaling-profile.md) and positive uniform mode envelope yield
\[
 b^{3/2}\mathbb E\,\rho_{J_b}(z/b)\longrightarrow c\,\phi(z),
 \qquad \phi(z)=e^{-z}(1+2z).
\]
On the good count event the left-hand side is dominated by \(C(1+z)e^{-z/2}\) on \(0\le z\le b\), by the explicitly positive all-mode envelope; the other modes have exponentially small probability times a uniform density bound. Consequently
\[
 M=(c/2)b^{-5/2}\int_0^\infty\phi(z)[1-A_{\rm pin}(z)]dz+o(b^{-5/2}).
\]
The exact original pin law \(T\sim{\rm BetaPrime}(3/2,1/2)\) has survival \(1-A_{\rm pin}(z)=\mathbb E e^{-zT}\). Integrating z first yields \(S_1(1)+2S_2(1)=1/4+2/8=1/2\), using \(S_m(r)=\mathbb E(1+r^2T)^{-m}\), \(S_1(r)=(1+r)^{-2}\), \(S_2(r)=(1+r)^{-3}\). Thus M has coefficient \(c/4\). The fixed-b shape width derivative replaces the bounded survival by the bounded \(G_{\rm pin}\), so \(B'=O(b^{-5/2})\).

For the displayed rate, the same published native left profile proof gives the effective family bound, with a fixed C for \(j\ge3,\ 0\le y\le j/4\),
\[
 |\rho_j(y/j)-c j^{-3/2}\phi(y)|
 \le C j^{-2}(1+y)^3e^{5y}.
\]
Indeed use its positive Catalan representation \(C_j[s^{-5}A_j(s,y)+s^{-4}B_j(s,y)]\) in the \(q\)-coefficient, \(s=\sqrt{1-q}\). On \(|s|=2\), \(N=2j+3\le3j\) gives \(|A_j|+|B_j|\le C(1+y)e^{5y}\) directly from \(|1-y(1+s)/(2j)|^N\le e^{(9/2)y}\). Cauchy in s bounds each coefficient by this times \(2^{-m}\); the finitely many negative q exponents after removing the \(s^{-5}A_j(0,y)\) term are at most \(O(j)\), and the remaining Taylor powers sum to \(O(1)\) on the circle \(|q|=1-1/j\) exactly as in that theorem (ratio \(\sqrt2/2<1\)). The leading binomial factor times \(C_j\) is \(2c j^{-3/2}(1+O(1/j))\). Finally \(A_j(0,y)-e^{-y}(y+1/2)=O(j^{-1}(1+y)^3e^{-y})\), using the elementary logarithm bounds at \(u=y/(2j)\le1/8\) and the explicit two powers \(2j+2,2j+3\). These yield the displayed uniform family, not merely an unspecified compact convergence.

Split z at \(R=(\log b)/25\); for \(J_b\) in the good event, \(y=J_b z/b\le2R\le J_b/4\) for large b. On \(z\le R\) the error after integration is \(O(b^{-1/2}e^{10R}(1+R)^4)\), plus \(O(b^{-1/2})\) from the mean count shift (the derivative of \(\ell^{-3/2}\phi(\ell z)\) for \(\ell\in[1/2,2]\) is bounded by \(C(1+z)^2e^{-z/2}\)). On \(z>R\) the true positive envelope gives \(O((1+R)e^{-R/2})\); the bad Poisson event is exponentially negligible over the full length b. Multiplying by either bounded scalar pin does not change these bounds. Both errors are \(O(b^{-1/100})\) after absorbing powers of log b. Hence
\[
 B(b)=c b^{-3/2}-\tfrac{19}{16}c b^{-5/2}
          +O(b^{-5/2-1/100}),\qquad B'=O(b^{-5/2}).
\]

## 2. Next physical ear coefficient

Use the true fixed-b equality ear in `MIXED_EAR_DN_GAUSSIAN_RENORMALIZED_J_SECOND_TAIL.md`:
\[
 Q(b)=\dot U_1(b)-U_1(b)+H_1K_0\sqrt b,\quad
 H_1=(5/4)h(1),\quad K_0=5\pi/16.
\]
The minus primitive approaches its analytic plateau in value and derivative with \(O(1/b)\) error because it retains \(e^{-4L}\); the minus Gaussian likewise contributes \(O(1/b)\). The physical plus Gaussian value is led by \(a_D(w)L^{-1/2}\), \(a_D(w)=\frac12\int_0^1F^4 e^{-\mu_+^2}d\theta\). Its integrated leading factor is \(a_D(w)v^{-1/2}K_D^0\), with \(v=b/w\), \(K_D^0=B(1/2,9/2)=35\pi/128\). At equality the common attenuation derivative vanishes at fixed b,L. The smoothing error before radial integration and after its first width derivative is bounded by \(CL^{-1/2}\min(1,L^{-1})\), so its integral against \(K_D\) or \(\partial_w K_D\) is \(O(1/b)\). Therefore the Gaussian contribution to \(\dot U_1-U_1\) has leading coefficient \((a_D'(1)-a_D(1)/2)K_D^0/\sqrt b\). The actual moments are \(a_D(1)=121/(160e)\), \(a_D'(1)=-547/(480e)\), giving \(-1457K_D^0/(960e\sqrt b)\).

For the plus primitive at equality, retain its original negative width derivative. The smoothed-minus-unsmoothed L density is
\[
 g(L)=L^{-1/2}\int_0^1F^3[h(\sqrt{L/(L+d)})-h(1)]d\theta
      =-C_g L^{-3/2}+O(L^{-5/2}),\qquad
 C_g=\frac1{2e}\int F^3d=\frac{23}{240e}.
\]
Subtracting the complete constant \(G_h=\int g\,dL\), the approach under \(K_P=(1+L/b)^{-4}\) is
\[
 \int_0^\infty (K_P-1)g(L)dL
   = C_g b^{-1/2}\int_0^\infty
       [1-(1+r)^{-4}]r^{-3/2}dr+O(1/b)
   =8 C_g K_D^0 b^{-1/2}+O(1/b).
\]
For the error, use \(|K_P-1|\le4L/b\): for \(L\le1\) the difference from the model \(-C_gL^{-3/2}\) is \(O(L^{-3/2})\), and for \(L\ge1\) it is \(O(L^{-5/2})\). Integration by parts in the displayed r integral gives \(8K_D^0\). The physical signed width derivative places a **minus** before this smoothing correction. Thus
\[
 Q(b)=Q_\infty-\frac{731K_D^0}{320e}\,b^{-1/2}+O(b^{-1}).
\]

## 3. Assembly and scope

At \(b\ge1\) the exact renormalized density satisfies
\[
 j=B' U_1+BQ-H_1K_0\sqrt b(B-c b^{-3/2}).
\]
Here \(U_1\) is bounded; all subtractions use the actual physical Gaussian and the unit b cutoff. Inserting the shape and ear expansions gives
\[
 \beta_J=-c\frac{731K_D^0}{320e}+\frac{19}{16}cH_1K_0
         =-\frac{5117\sqrt\pi}{10240e}+\frac{95\pi}{512}\operatorname{erf}(1).
\]
Its sign is strict, e.g. \(\operatorname{erf}(1)>.84\), \(\pi>3.14\), \(\sqrt\pi<1.773\), \(e^{-1}<.368\) suffice. The remainder integrates absolutely at the stated improved power. This tightens the asymptotic tail of the actual J density; it does not independently determine the compact J integral or give a finite-width derivative sign. No physical-width atlas is used.

## Exact ear algebra check

```python
import sympy as s
t=s.symbols('t')
F=t+s.Rational(1,2)
I=lambda p:s.integrate(p,(t,0,1))
assert I(F**4)/2==s.Rational(121,160)
assert I(t*F**4)==s.Rational(547,480)
assert I(F**3*t*(1-t))/2==s.Rational(23,240)
assert s.Rational(547,480)+s.Rational(121,320)+8*s.Rational(23,240)==s.Rational(731,320)
assert s.Rational(4,5)*s.Rational(731,320)*s.Rational(35,128)==s.Rational(5117,10240)
assert s.Rational(19,16)*s.Rational(4,5)*s.Rational(5,4)*s.Rational(5,16)/2==s.Rational(95,512)
assert s.Rational(95,512)*s.Rational(314,100)*s.Rational(84,100)-s.Rational(5117,10240)*s.Rational(1773,1000)*s.Rational(368,1000)>0 
print('PASS exact actual-ear moments and next J-tail coefficient')
```
