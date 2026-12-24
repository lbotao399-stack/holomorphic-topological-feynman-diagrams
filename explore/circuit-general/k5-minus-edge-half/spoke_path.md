# A Dirichlet-beta boundary period for the mixed-spoke core

For the scalar \(K_4\) period at \(q=3/2\), give the three edges of a spanning path index \(1/2\), and its three complementary edges index 1. Let \(\beta(s)=\sum_{n\ge0}(-1)^n/(2n+1)^s\) be the Dirichlet beta function. Then the exact path period is
\[
P_{\rm path}=128\beta(4)+\frac{16}{3}\pi^2\beta(2).
\]
In the [boundary identity](boundary.md) for \(K_5-e\), use lower index \(1/2\) at \(02\), zero at the marked edge, and 1 elsewhere. Marking \(13\) or \(14\) gives 40 convergent terms (each margin at least \(1/2\)) at upper pole \(5/2\) in the mixed-spoke sector. Each contraction creates two parallel pairs of unit indices, each giving beta-integral factor \(\pi\) and reduced index \(1/2\). These two edges together with \(02\) form a path in the resulting graph, not a star. Thus either indexed upper sum is exactly
\[
\frac23\pi^2P_{\rm path}
=\frac{256}{3}\pi^2\beta(4)+\frac{32}{9}\pi^4\beta(2).
\]
Cotree shifts transport this direction to every half-integer pole \(q\ge5/2\). There are no positive mixed-spoke inputs at smaller half-integer poles because \(5q\ge 8+1/2\). The beta combination lies in the actual global span, not merely in its one-variable fibres. We do not claim its rational independence from \(\pi^2,\pi^4,\pi^6\), or a classification of the span.

## Position normalization and positive angular expansion

Choose the two inner path vertices at 0 and \(e\) with \(|e|=1\), and its endpoints at \(x,y\) with \(x\) next to 0. By the [time-to-position normalization](k5_complete.md#time-to-position-normalization-and-a-gauge-check), the product of gamma factors is \(\pi^{3/2}\) and the fixed angular factor is \(2/\sqrt\pi\). After writing both integrated position measures as ordinary Lebesgue measures the prefactor is \(2/\pi^2\). The fixed edge has unit length, and the spatial integrand is
\[
\frac{1}{|x|^2|x-e|\,|x-y|\,|y|\,|y-e|^2}.
\]

Let \(r=|x|,\ s=|y|\), and define \(a_l(r)=\min(r,1)^l/\max(r,1)^{l+1}\). The standard Legendre generating function gives \(a_l(r)\) as the \(P_l(\widehat x\cdot e)\) coefficient of \(1/|x-e|\), and gives \(c_l(r,s)=\min(r,s)^l/\max(r,s)^{l+1}\) as the internal Coulomb coefficient. The coefficient of \(P_l(\widehat y\cdot e)\) in \(1/|y-e|^2\) is \((2l+1)Q_l((s+s^{-1})/2)/(2s)\), using
\(Q_l(z)=\tfrac12\int_{-1}^1 P_l(v)/(z-v)\,dv\).
Two independent angular integrations give \((4\pi)^2/(2l+1)^2\). These expansions and orthogonality are valid at positive radii away from \(r=s,\ r=1,\ s=1\); uniform absolute convergence at such fixed radii follows from the geometric decay of the Legendre coefficients. The exceptional radii have measure zero. The surviving scalar terms are nonnegative: \(Q_l(z)>0\) follows by integrating its defining moment by parts \(l\) times with the Rodrigues formula. Therefore Tonelli applies to the radial integrations and summation.

The radial integral \(\int_0^\infty a_l(r)c_l(r,s)\,dr\) is
\(\min(1,s)^l/\max(1,s)^{l+1}\) times \(2/(2l+1)+|\log s|\), as follows by splitting at 1 and \(s\). Invert \(s\mapsto 1/s\) on the upper interval. Including the normalization, the resulting expression is
\[
16\int_0^1 (1+1/s)\sum_{l\ge0}s^l Q_l((s+s^{-1})/2)
\left[\frac{2}{(2l+1)^2}-\frac{\log s}{2l+1}\right]ds .
\]

## Collapse to one variable

For \(0<t<s<1\), write \(z=(s+s^{-1})/2\) and \(G(z,t)=\sum_l Q_l(z)t^l\). The generating function and the substitution \(y=\sqrt{1-2tv+t^2}\) in the defining Legendre moment give
\[
G(z,t)=\int_{1-t}^{1+t}\frac{dy}{y^2+2tz-1-t^2}.
\]
Represent the bracket in the previous formula as \(\int_0^1 u^{2l}(-2\log u-\log s)\,du\), then set \(t=su^2\). On interchanging \(t,s\), set \(h=1/\sqrt{s}-\sqrt{s}\) in the inner integral, so \((1+1/s)ds/\sqrt{s}=-2\,dh\) and the denominator in \(G\) becomes \(y^2-(1-t)^2+th^2\). Integration in \(h\) from 0 to \((1-t)/\sqrt t\) gives
\[
\frac{\arctan((1-t)/\sqrt{y^2-(1-t)^2})}{\sqrt{t}\sqrt{y^2-(1-t)^2}}.
\]
Now put \(y=(1-t)\cosh v\), with \(0\le v\le2\operatorname{arctanh}\sqrt t\). The result is
\[
16\int_0^1\frac{-\log t}{t}dt
\int_0^{2\operatorname{arctanh}\sqrt t}\arctan(1/\sinh v)\,dv.
\]
Swap the positive integrals and set \(w=\tanh(v/2)\). This proves
\[
P_{\rm path}=64\int_0^1\frac{\log^2 w}{1-w^2}
(\pi/2-2\arctan w)\,dw .
\]

## Exact contour evaluation

For real \(|t|<1\), define
\[
F(t)=\int_0^\infty\frac{x^t(\pi/2-2\arctan x)}{1-x^2}\,dx.
\]
The apparent singularity at 1 is removable. Along the first quadrant, use the principal logarithms in
\(2\arctan z=-i[\log(1+iz)-\log(1-iz)]\).
The small and large arcs vanish for \(-1<t<1\); an indentation at \(i\) vanishes because the singularity is logarithmic. The boundary value on the positive imaginary axis is
\[
\pi/2-2\arctan(iy+0)=A(y)-iL(y),\quad
A(y)=\frac\pi2\operatorname{sgn}(1-y),\quad
L(y)=\log\frac{1+y}{|1-y|}.
\]
Rotation gives \(F(t)=e^{i\pi t/2}(B+i C)\), where \(B\) and \(C\) are the real Mellin integrals of \(L(y)/(1+y^2)\) and \(A(y)/(1+y^2)\). Since \(F(t)\) is real, eliminating \(B\) gives
\[
F(t)=-\frac\pi2\csc(\pi t/2)
\int_0^1\frac{y^t-y^{-t}}{1+y^2}\,dy .
\]
For the last step in \(C\), invert \(y\mapsto1/y\) above 1. The integral on the right is \(-2\beta(2)t-2\beta(4)t^3+O(t^5)\) by differentiation under the integral sign and elementary log moments. Thus
\(F(t)=2\beta(2)+(2\beta(4)+\pi^2\beta(2)/12)t^2+O(t^4)\).
The integrand defining \(F''(0)\) has equal contributions below and above 1 by inversion on the positive real axis. The single-variable formula is therefore \(P_{\rm path}=32F''(0)\), proving the claimed value.

Run `python -B explore/circuit-general/k5-minus-edge-half/spoke_path.py` (optionally with `--schwinger`) to verify strict graph margins and compare the last single integral with the beta-value formula; its optional Schwinger-sector calculation checks the normalization without using the position transformation or contour proof.
