# A nonzero finite ratio interval at the near-unity tanh marker scale

In the same physical two competing DN labels, original exterior, compensated source, and established common folded orientation, take \(99/100\le \Delta=B/x\le101/100\). At the unique exact pointwise cusp tuner, the oriented density is strictly negative on the explicit finite interval
\[
0<w=|x_1/x|\le2^{-18}.
\]
In particular this holds at \(B=x\). No assertion beyond that interval is made. The interval is conservative: the proof is a direct explicit cubic remainder, not a measured numerical onset.

## Uniform native pin-loss bounds

Use the mixed native \(z,\chi\) and pin law of MIXED_EAR_DN_TUNED_SOURCE_NEXT_ORDER_CLASSES.md, with \(M=\int W=5\pi/(192\sqrt2)\) and \(m_0=\int W_0=\sqrt8/315\). Thus \(1/18<M<3/50\) and \(m_0<9/1000\). Put \(n=mD_0/(4ce)\) and \(z=n(1+\alpha n+\beta n^2)\). The normalized shape coefficient from that exact law has the form
\[
W_\chi(z)=z^{-1/2}W_{0,\chi}\Psi_\chi(z),\qquad
\Psi_\chi=\frac{(1+p n)(1+k n+\ell n^2)^{3/2}}
{(1+\alpha n+\beta n^2)^{9/2}(1+2\alpha n+3\beta n^2)} .
\]
For clarity the following bounds follow directly in reciprocal strong coordinates \(S=(1/c+1/e)/(1+1/c+1/e)\) and \(j=(1/c)/(1/c+1/e)\), with \((u_1,u_2,u_3)\) the weak simplex:
\[
\begin{split}
p&=4Sj(1-j)u_2u_3/(u_2+j u_3)\le1,\\
k&=4[S(1-S)(u_2+j u_3)+u_3 S^2 j(1-j)]\le2,\qquad
\ell=16u_2u_3 S^2(1-S)j(1-j)\le1,\\
\alpha&=4[S(1-S)(u_1u_2+j u_1u_3+(1-j)u_2u_3)+(u_1+u_2)u_3S^2j(1-j)]
\le7/12,\qquad \beta=u_1\ell\le1 .
\end{split}
\]
All are nonnegative. These formulas are obtained from the explicit native \(P,K,D\) coefficients by substituting \(m=4n(1-S)\). Since \(n\le z\), for \(z\le1\) the numerator excess above 1 is at most \((1+n)^4-1\le15n\). The deficit of the reciprocal denominator below 1 is at most \((9/2)(\alpha n+\beta n^2)+2\alpha n+3\beta n^2\le14n\). Therefore \(|\Psi_\chi-1|\le15z\) there.

Set \(g(u)=1-(1-2u)e^{-u}\), \(L(b)=\int W_\chi(z)g(b/z)\,dz\,d\chi\), and \(J=\int(W_\chi-z^{-1/2}W_{0,\chi})\,dz\,d\chi/z\). The exact finite part and pin terms are those of the preceding coefficients. For \(u\ge0\),
\[
0\le g(u)\le\min(3u,3/2),\qquad 0\le3u-g(u)\le\min(3u,5u^2/2).
\]
Indeed \(g\) has maximum at \(u=3/2\), and \([u-(1-e^{-u})]+2u(1-e^{-u})\le(5/2)u^2\). Using the exact leading integral \(4\sqrt\pi\,m_0\sqrt b\), the preceding local shape bound and a split at \(z=b\) give
\[
|L(b)-4\sqrt\pi\,m_0\sqrt b-3Jb|
\le(165m_0+3(M+m_0))b^{3/2}<2b^{3/2}\qquad(b\ge0).
\]
In detail, on \(z\le1\) extend the majorant \(15m_0z^{1/2}\min(3b/z,(5/2)(b/z)^2)\) to all \(z>0\), whose integral is \(165m_0 b^{3/2}\). On \(z\ge1\) use \(\min(3u,(5/2)u^2)\le3u^{3/2}\) and the masses of the two tails. Separately, \(g(u)\le(9/4)\sqrt u\) and the shape bound imply
\[
L(b)\le[4\sqrt\pi m_0+(9/4)(15m_0+M)]\sqrt b<(13/25)\sqrt b.
\]
The latter uses the exact leading term on \(z\le1\), its \(15m_0 z^{1/2}\) deviation there, and the true \(W\) only on the high tail.

## Folded regular ray bounds

Use \(t=\kappa v\), with \(t\) unit-scale Gamma shape \(1/2\) in both normalized charts and \(v\le t\), and the exact normalized pin mass \(8/189\). The dimensionless folded coefficient takes the form \((8/189)[\mathbb E f_E(w)-\mathbb E(\Phi(b/z)f_P(w))]\), where \(b=w^2v\), the mixed old shape law is \(W/M\), and \(f\) is the regular four-ray average after factoring the pin \(e^{-t}\). Each ray has exponential \(\exp(-t w^2+2tkw)\), \(|k|\le1\), and marker factor
\[
Q_\tau(w)=F_\gamma^4\,\overline H(m+\tau\theta w)
    +2\gamma t F_\gamma^3(1-\tau w)\,\overline h_d(m+\tau\theta w),\qquad
h_d(u)=\Delta\tanh(u/\Delta),\ H=h_d'.
\]
Arguments here are dimensionless, with the dimensionless Gaussian average understood. \(m\) is the pin mean, and the two independent ray signs imply that the full average \(f\) is even in \(w\). Use \(|\gamma|\le1\), hence \(|F_\gamma|\le3/2\). At these marker scales \(|h_d|\le1.01\), \(H\le1\), \(|H'|,|H''|\le3\) on real arguments; the second bound follows from \(\partial_z^2 \mathrm{sech}^2 z=-2+8\tanh^2z-6\tanh^4z\), whose absolute value is at most 2. Thus, with \(f=f_0+w^2 f_2+\cdots\), the pin and quadratic bounds are
\[
|f_0|\le6+8t,\qquad |f_2|\le9+60t+50t^2+16t^3.
\]
Explicitly, the corresponding marker coefficients have bounds \(6+8t,\ 18+15t,\ 9+18t\), and the regular ray exponent adds at most \(2t|Q_1|+(2t^2+t)|Q_0|\).

For complex \(|w|\le1/4\), the imaginary parts of the normalized tanh arguments are smaller than \(\pi/4\). The real Gaussian displacement does not affect this bound. Then \(|\tanh|\le1,\ |H|\le2\), and \(|f|\le e^{9t/16}(12+9t)\). By the even Cauchy series, for real \(|w|\le1/8\),
\[
|f-f_0-w^2f_2|\le342\,e^{9t/16}(12+9t)w^4 .
\]
The constants apply to both charts and both signs. Also \(|\Phi|\le1\) on the physical nonnegative argument, so this regular remainder bound remains valid in the mixed chart.

## Physical sign and explicit denominator

The pure pin loss error after the already known \(w,w^2\) coefficients is bounded by \(2|w|^3t^{3/2}|f_0|/M\). The mixed cross term multiplying \(w^2f_2\) is bounded by \((13/25)|w|^3\sqrt t\,|f_2|/M\), because the total pin loss \(L\) has that square-root bound. There is no need to bound the exact finite part \(J\) itself. The Gamma moments give
\[
\mathbb E[t^{3/2}(6+8t)]<14,\quad
\mathbb E[\sqrt t(9+60t+50t^2+16t^3)]<159,\quad
\mathbb E[e^{9t/16}(12+9t)]<42 .
\]
Consequently, for either actual label in the common orientation and the stated marker scales,
\[
|\,x F_{\rm DN}(w;x)-Cw-Dw^2\,|
< \frac8{189}\left(2\cdot18\cdot14+\frac{13}{25}\cdot18\cdot159\right)|w|^3+1216w^4
<86 |w|^3
\]
whenever \(0<w\le2^{-18}\). The first two Gamma bounds use \(1/\sqrt\pi<3/5\); the tilted Gamma integrals are bounded with rate \(7/16\).

By the earlier exact intermediate tanh certificate, the dimensionless \(D<-1/(960\pi)\) throughout its entire certified source bracket \(.50<a=-\gamma<.68\), not merely at the exact tuner: the auxiliary upper is less than \(-1/200\) and the physical normalization factor is \(5/(24\pi)\). At the exact pointwise tuner \(C=0\). Since \(86/2^{18}<7/21120<1/(960\pi)\) by \(\pi<22/7\), the quadratic strictly dominates the explicit remainder on the claimed entire positive ratio interval.

For a fixed positive compact old0 band wholly satisfying the same marker-scale condition, the common integrated cusp tuner lies within this bracket as in the intermediate theorem, and the same finite sign holds if \(|x_1|/\min x\le2^{-18}\). Although the local \(C\) need not vanish at that common gamma, its correctly weighted integrated term is zero by definition, while \(D\) and its explicit remainder have uniform domination pointwise on the band at this gamma. This statement still uses the common oriented positive old0 weight and does not equate the pointwise tuning parameters.
