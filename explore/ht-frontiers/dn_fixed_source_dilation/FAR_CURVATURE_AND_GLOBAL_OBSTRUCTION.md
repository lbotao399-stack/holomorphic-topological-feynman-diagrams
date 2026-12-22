# Direct far second derivative and obstruction to global log curvature

Keep actual fixed reflected Gaussian a=-1 and normalized \(\mathcal A=(96\sqrt\pi/5)xF_H,\ F(w)=w^2\mathcal A(w),\ I(t)=F(1/t)\). The exact previous linear derivative endpoint gives \(|I'(t)-c_1|<4000t,\ c_1<-.008\) for 0<t≤1/4. Here we directly prove \(|I''(t)|<33000\) in that same range, avoiding formal differentiation of the first-order remainder. Thus \(F''(w)=w^{-3}(2I'(1/w)+I''(1/w)/w)<0\) for w≥2,600,000 and \(\frac{d^2}{dx^2}F(e^x)<0\) for e^x≥4,700,000. Compare the already strict F′>0 for w≥500000. These are far bounds, not global ordinary or log-coordinate concavity.

## Gaussian cancellation at differentiated order 2

Previous paired chart: \(d=\theta(1-\theta)\), \(a=1-\theta,\epsilon=t^2y,D=d+\epsilon,\rho=\epsilon/D,R=(y\theta^2+\epsilon a^2)/D,X=D^{-1/2}e^{-R}, f=(1/2+\theta)^4\). Set \(\ell(R,\xi)=e^{-R}[-1+2(R-\xi)]\). Directly
\[
 X''=yD^{-3/2}B(R,\rho,a^2),\quad B=(1-3\rho)\ell+2\rho(a^2-R)\ell_R .
\]
In the definition of B treat the second occurrence of a² as its third argument \(\xi\). On the domain \(R\ge0,0\le\rho,\xi\le1\), the exponential times polynomial gives \(|B|\le (16+18R+4R^2)e^{-R}\le40e^{-R/2}\), \(|B_R|\le50,\ |B_\rho|\le30,\ |B_\xi|\le22\). For example R differentiation bounds the polynomial derivative by \(18+8R\), yielding \((34+26R+4R^2)e^{-R}\); the two other polynomials are bounded by \(19+20R+4R^2\) and \(18+8R\), respectively.

Set \(D_0=\theta+\epsilon,\ R_0=\rho_0=\epsilon/D_0\), freeze f=f(0), and extend the left reference to θ≥0. The reference **second** derivative integrates to zero: its first derivative integral \(ut\)-scaled via \(\theta=\epsilon x\) is exactly \(f(0)\sqrt y J\), independent of t>0, and differentiating this reference valid by direct \(\theta^{-3/2}\) large-angle domination locally in t. On left half, \(D_0/D\) power 3/2 ≤3 and difference from 1 ≤9θ, \(|R-R_0|\le(2y+6)\theta,\ |\rho-\rho_0|\le2\theta,\ |a^2-1|\le2\theta,\ |f-f(0)|\le14\theta\). Difference between weighted actual and reference second derivative is at most \((2444+100y)\theta yD_0^{-3/2}\), hence integrated ≤\((3500+150y)y\). Reference tail θ≥1/2 costs <120y. On the right half \(u=1-\theta\), \(D\in[u/2+\epsilon,u+\epsilon]\), \(R\ge y/[4(u+\epsilon)]\); bound right actual integral by \(6\cdot3\cdot40\, y\int_0^\infty v^{-3/2} e^{-y/(8v)}dv<3700\sqrt y\). Thus \(|\int f X''|<(3620+150y)y+3700\sqrt y\) after the genuine layer cancellation.

Prefactor \(E=e^{-(1+t^2)y}\cosh V,\ V=2t^3y^2/D\). Retain previous \(|E-e^{-y}|\le t^2(y+2y^2)e^{-y/2}\), \(|E'|\le t(2y+12y^2)e^{-y/2}\), \(\int f|X'|\le192\sqrt y\), and now \(\int f|X''|\le1920\sqrt y/t\) by direct absolute integration. Here \(|V'|\le6y,\ V''=V[(3-2\rho)(2-2\rho)-4\rho(1-\rho)]/t^2\) gives \(|V''|\le20y/t\). In E″ this is multiplied by \(\sinh V\le2ty e^{2ty}\), so \(|E''|\le(2y+83y^2)e^{-y/2}\). Also \(\int fX<6\) by exact angular F⁴ moment. Expanding \((EX)''\) and using \(\sqrt y\le(1+y)/2\) gives integrated Gaussian second derivative absolute polynomial \(e^{-y/2}(1850+5818y+2040y^2+1056y^3)\). For the ordinary first derivative use the prior envelope \(e^{-y/2}[192\sqrt y+t(38y+228y^2)]\le e^{-y/2}(96+106y+57y^2)\).

## Primitive second derivative

Write \(m=ta\pm\theta,\ H=y^{-1/2}\Phi(m\sqrt{y/D})\), \(\Phi'(s)=e^{-s^2}\). Differentiating exact \(H'=e^{-R}(a/\sqrt D-mtyD^{-3/2})\) here with \(R=ym^2/D\) gives the explicit absolute envelope
\[
 |H''|\le yD^{-3/2}e^{-R}[(2+4R)t+(6+2R)|m|].
\]
This combines \(|R'|\le2y|m|/D+2tyR/D\) and \(\rho\le1\). The t part integrates to ≤32√y using \((2+4R)e^{-R}<4\). On the left, \(|m|\le\theta+t\) and \((6+2R)e^{-R}<7\) give ≤28y+28√y, using \(\int_0^{1/2}\theta D^{-3/2}\le4\) and \(\int_0^{1/2}D^{-3/2}\le4/(t\sqrt y)\). On the right \(|m|\ge3/8\), \((6+2R)e^{-R}\le8e^{-R/2}\), and \(D^{-3/2}\le3(u+\epsilon)^{-3/2}\); exact Gamma integral gives ≤\(24\sqrt{128\pi/9}\sqrt y<162\sqrt y\). Therefore \(\int|H''|\le225\sqrt y+28y\).

Prior bounds \(\int|H|\le4,\int|H'|\le16(1+y)\) and phase \(|L|\le2e^{-y/2},|L'|\le(1+6y)e^{-y/2},|L''|\le(16y+14y^2)e^{-y/2}\) are unchanged. Full paired primitive second derivative angular bound, multiplied by the two angular weights bounded by 4, is
\[
8e^{-y/2}[2(225\sqrt y+28y)+32(1+6y)(1+y)+4(16y+14y^2)]
\le e^{-y/2}(2056+4552y+1984y^2).
\]
The analogous first derivative is ≤\(e^{-y/2}(288+448y)\).

## Exact radial moments and consequence for slopes

Outer M of previous proof has \(|M''|\le(2z+\tfrac{25}{4}z^2)e^{-z/2}\), by differentiating e^−(1+t²)z and bounding S, S′, S″ by cosh, 2z sinh, 4z² cosh. Also \(|2M'|\le(z+2z^2)e^{-z/2}\) for t≤1/4, M≤e^-z/2; undifferentiated angular D/P bounds \(6,9\) times e^-y/2 are known. Hence use exact actual joint moments \(J(s,q,j)=\Gamma(s+q+1+j)2^{s+q+1+j}B(q+1,s+5)\), j=0 D and 1 P. Gaussian/primitive second derivative totals 229808/105, 123616/21; exterior cross term total 488588/21; exterior M″ term 6392/7. Sum \(3386708/105=32254.36\ldots<33000\). Applies by dominated differentiation for each t>0; no claim on \(I''(0)\).

Then \(2I'+t I'' < 2c_1+41000t<0\) for w≥2,600,000, and for \(f(x)=F(e^x)\), \(f''=t(I'+tI'')<t(c_1+37000t)<0\) for w≥4,700,000. The right equality collar has \(F<0,F'<0\), and \(F''\sim2k/(w-1)>0\) because old exact equality curvature dominates the logarithmic terms. Neither \(F\) nor \(F(e^x)\) is globally concave/convex on the whole right side. Even its log magnitude cannot furnish a universal curvature sign: \((\log(-f))''=f''/f-(f'/f)^2<0\) sufficiently near equality, but at infinity it is \((c_1/c_R)t+O(t^2)>0\) by bounded I″ and exact negative c_R,c_1. These are rigorous curvature obstructions, not counterexamples to a unique right stationary point; the intermediate sign competition remains open.

Exact integer Gamma/rational checks:


Replay the stated rational moment totals with `node check_far_curvature_moments.cjs`.
