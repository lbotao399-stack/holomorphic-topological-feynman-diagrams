# Exact reflected plateau derivative and eventual sign of the native J tail

**New exact scalar.** In the original unsubtracted fixed reflected Gaussian (\(a=-1\)) normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\), the actual equality minus-ray plateau derivative combination is
\[
 D_\infty=(U_0^-)'(1)-U_0^-(1)
 =-\frac{257\pi}{4096}\operatorname{erf}(1)
   -\frac{335\sqrt\pi}{6144e}
   +\frac{203\pi}{768}\operatorname{erfc}(1).
\]
It is about \(-.0710426\). Thus the previously unevaluated scalar \(Q_\infty=D_\infty-G_h\) in the published second-tail theorem for J becomes
\[
 Q_\infty=D_\infty+\frac{19\pi}{64e}\int_0^1e^{q^2}dq>.4285 .
\]
The shape residual \(j(b)\) of that theorem has the genuinely positive eventual sign
\(j(b)>.02\,b^{-3/2}\) for \(b\ge40^4\); this concerns the **unit-cutoff renormalized native equality density**, not the actual unrenormalized derivative or the whole finite part J. No numerical atlas is needed.

## Normalization and angular reduction

Use the exact \(I_-(w,L)=\int_0^1F^3 h(\sqrt{L/(L+d)}\,(1-\theta-w\theta))d\theta\), \(h(x)=\int_0^x e^{-r^2}dr\), \(F=1/2+\theta,\ d=\theta(1-\theta)\) in the published [second-tail theorem for J](mixed_two_odd_boundary/gaussian_radius_covariance/MIXED_EAR_DN_GAUSSIAN_RENORMALIZED_J_SECOND_TAIL.md). The actual physical combination is
\[
 D_\infty=\int_0^\infty\frac{e^{-4L}}{\sqrt L}
 \big[(-1-8L)I_-(1,L)+2\partial_w I_-(1,L)\big]dL .
\]
This differentiates the plateau at its original fixed native L, and retains the derivative of the signed mean. Set \(m=|2\theta-1|\), \(y=4L\). From the reflection in the [previous exact plateau note](DN_GAUSSIAN_MINUS_ONE_EQUALITY_PLATEAU.md),
\[
 I_-(1,L)=-\tfrac12P(y),\quad
 P(y)=\int_0^1(3m+m^3/4)\,
 h\!\left(m\sqrt{y/(y+1-m^2)}\right)dm.
\]
The first term in \(D_\infty\) equals \(P_\infty/2+\tfrac12\int_0^\infty e^{-y}y^{1/2}P(y)dy\). The minus-mean derivative keeps the reflected **sum** of angular weights:
\[
 \theta F(\theta)^3+(1-\theta)F(1-\theta)^3
 =1+\tfrac94m^2+\tfrac18m^4.
\]
When changing \(m\) to \(r=m\sqrt{y/(y+1-m^2)}\), one has
\[
 m^2=\frac{r^2(y+1)}{y+r^2},\qquad
 \frac{dm}{\sqrt{y+1-m^2}}=\frac{\sqrt y}{y+r^2}\,dr.
\]
The second term in \(D_\infty\) is therefore the negative of
\[
 \frac12\int_0^1 e^{-r^2}\int_0^\infty
 \frac{e^{-y}\sqrt y}{y+r^2}\left(1+\tfrac94m^2+\tfrac18m^4\right)dy\,dr .
\]
All integral manipulations are justified by the positive/negative separation of the two angular contributions and absolute exponential integrability.

## Elementary resolvents and exact polynomial audit

Write \(a=r^2,\ v=1-a,\ E=e^{r^2}\operatorname{erfc}(r)\). Let
\[
 J_{n,p}=\int_0^\infty e^{-y}y^{p-1/2}(y+a)^{-n}dy .
\]
Swapping the primitive in \(P(y)\) as in the leading plateau evaluation gives the radial expression \(P(y)=\int_0^1 e^{-r^2}[(13/8)B-B^2/16]\,dr\), \(B=yv/(y+a)\). Thus the \(P_\infty/2\) and \(yP\) pieces use \(J_{1,1},J_{2,2}\) and \(J_{1,2},J_{2,3}\), respectively. For the mean derivative write
\[
 1+\tfrac94m^2+\tfrac18m^4
 =W_0+\frac{W_1}{y+a}+\frac{W_2}{(y+a)^2},
\quad W_0=1+\tfrac94a+\tfrac18a^2,\quad
 W_1=av(9+a)/4,\quad W_2=(av)^2/8.
\]
It uses \(W_0J_{1,1}+W_1J_{2,1}+W_2J_{3,1}\). From the elementary resolvent \(J_{1,0}=\pi E/r\) and its first two derivatives in a, the substitutions are
\[
\begin{array}{c|cc}
 & \text{coefficient of }\sqrt\pi & \text{coefficient of }\pi E\\\hline
 J_{1,1}&1&-r\\
 J_{1,2}&1/2-r^2&r^3\\
 J_{2,2}&1+r^2&-3r/2-r^3\\
 J_{2,3}&1/2-2r^2-r^4&5r^3/2+r^5\\
 J_{2,1}&-1&1/(2r)+r\\
 J_{3,1}&1/(4r^2)+1/2&1/(8r^3)-1/(2r)-r/2 .
\end{array}
\]
The apparent singularities at r=0 in the last two rows cancel under the \(W_1,W_2\) factors. Combining the exact three pieces yields
\[
 D_\infty=\sqrt\pi\int_0^1e^{-r^2} A(r)dr
            +\pi\int_0^1\operatorname{erfc}(r)B_1(r)dr,
\]
where \(A=(9-49r^2-11r^4-3r^6)/32\) and \(B_1=(-29r+106r^3+25r^5+6r^7)/64\). These polynomials were checked by exact integer-fraction arithmetic. Integrating the second term by parts, its antiderivative \(V(0)=0,V'=B_1\) has \(V(1)=203/768\); the Gaussian polynomial \(A+2V\) is
\[
 9/32-(127/64)r^2+(31/64)r^4+(7/192)r^6+(3/128)r^8 .
\]
The exact Gaussian recurrence \(I_n=(2n-1)I_{n-1}/2-1/(2e)\), \(I_n=\int_0^1r^{2n}e^{-r^2}dr\), gives its integral \(-(257/2048)I_0-335/(6144e)\). Since \(I_0=\sqrt\pi\,\operatorname{erf}(1)/2\), this proves the formula.

## Consequence for the actual native J subtraction

The known smoothing scalar \(G_h=-(19\pi/(64e))\int_0^1e^{q^2}dq\) and the exact expression above imply \(Q_\infty>.4285\). A rational bracket uses \(\operatorname{erf}(1)<.843,\operatorname{erfc}(1)>.157\), \(3.14<\pi<22/7,\ \sqrt\pi<1.773,\ .367<e^{-1}<.368\), and \(\int_0^1e^{q^2}dq>1+1/3+1/10+1/42+1/216\). The error-function guard follows from its alternating series and a rational \(\sqrt\pi\) bound; all inequality signs use the true signs of the three terms of \(D_\infty\).

The published second-tail estimate (same physical shape and unit-cutoff J convention) is
\[
 |j(b)-cQ_\infty b^{-3/2}|
 \le 6.25 b^{-7/4}+146 b^{-9/4}+220 b^{-11/4}
          +75 b^{-13/4}+20 b^{-2}+7 b^{-5/2}.
\]
For \(b\ge40^4\), multiply by \(b^{3/2}\); the exact upper at b=\(40^4\) is below .172, and all terms decrease beyond it. Since \(c>.451\), the leading coefficient exceeds .193, proving \(j(b)>.02 b^{-3/2}\). It also makes the integrated tail coefficient exact: \(\int_B^\infty j=2cQ_\infty/\sqrt B+O(B^{-3/4})\) with the already published directed absolute error envelope. This does not constrain the remaining compact integral well enough to replace the existing J enclosure. No numerical width atlas is used.

## Standalone exact arithmetic audit

```python
import sympy as s
r,m=s.symbols('r m')
a=r**2;v=1-a
th=(1+m)/2
assert s.expand(th*(s.Rational(1,2)+th)**3+(1-th)*(s.Rational(3,2)-th)**3)==1+s.Rational(9,4)*m*m+m**4/8
J11=s.Matrix([1,-r]);J12=s.Matrix([s.Rational(1,2)-r*r,r**3])
J22=s.Matrix([1+r*r,-3*r/2-r**3]);J23=s.Matrix([s.Rational(1,2)-2*r*r-r**4,5*r**3/2+r**5])
J21=s.Matrix([-1,1/(2*r)+r]);J31=s.Matrix([1/(4*r*r)+s.Rational(1,2),1/(8*r**3)-1/(2*r)-r/2])
W0=1+9*a/4+a*a/8;W1=a*v*(9+a)/4;W2=(a*v)**2/8
H=(s.Rational(13,8)*v*J11-v*v*J22/16)/4+(s.Rational(13,8)*v*J12-v*v*J23/16)/2-(W0*J11+W1*J21+W2*J31)/2
A=(9-49*r*r-11*r**4-3*r**6)/32
B=(-29*r+106*r**3+25*r**5+6*r**7)/64
assert s.simplify(H[0]-A)==s.simplify(H[1]-B)==0
V=s.integrate(B,r)
assert V.subs(r,1)==s.Rational(203,768)
I=s.symbols('I'); einv=s.symbols('einverse')
P=[I]
for j in range(1,5):P.append(s.Rational(2*j-1,2)*P[-1]-einv/2)
assert s.expand(sum(c*P[k//2] for (k,),c in s.Poly(A+2*V,r).terms()))==-s.Rational(257,2048)*I-s.Rational(335,6144)*einv
from fractions import Fraction as F
low=-F(257,4096)*F(22,7)*F(843,1000)-F(335,6144)*F(1773,1000)*F(368,1000)+F(203,768)*F(314,100)*F(157,1000)+F(19,64)*F(314,100)*F(367,1000)*(1+F(1,3)+F(1,10)+F(1,42)+F(1,216))
assert low>F(4285,10000)
E=F(625,100)/40+F(146,40**3)+F(220,40**5)+F(75,40**7)+F(20,40**2)+F(7,40**4)
assert E<F(172,1000) and F(451,1000)*low-E>F(2,100)
print('PASS exact plateau-derivative and J-tail margins',float(low),float(E))
```
