# Reciprocal chart: exact Gaussian angular derivative comparison

The reciprocal transform is for the same [physical far-width expansion](FAR_DERIVATIVE.md). The variable (t=1/w) is reciprocal width. The following bounds supply the Gaussian block of [the linear endcap](LINEAR_DERIVATIVE_ENDCAP.md).

## Full left layer comparison and exact right endpoint integration

Use the exact right transform \(b=tz,L=t^2y\), angular \(d=\theta(1-\theta), a=1-\theta,\epsilon=t^2y,D=d+\epsilon,R=(y\theta^2+\epsilon a^2)/D,\ X=D^{-1/2}e^{-R}\) and source \(f=(1/2+\theta)^4\). The paired Gaussian prefactor is \(E=e^{-(1+t^2)y}\cosh V\), \(V=2t^3 y^2/D\). As in the prior derivative-layer proof,
\[
 X'=tyD^{-3/2}\ell(R,a^2),\quad
 \ell(R,\xi)=e^{-R}[-1+2(R-\xi)],
\quad |\ell|\le4,\ |\ell_R|\le6,\ |\ell_\xi|\le2.
\]
Additionally \(|\ell|\le5e^{-R/2}\) for \(R\ge0,\xi\in[0,1]\).
On the **entire** half \(0\le\theta\le1/2\), set \(\tilde D=\theta+\epsilon,\ \tilde R=\epsilon/\tilde D\). Then \(D=\tilde D-\theta^2\), \((\tilde D/D)^{3/2}\le3\), and \(|(\tilde D/D)^{3/2}-1|\le9\theta\) by the derivative of \((1-\theta)^{-3/2}\) on [0,1/2]. Direct substitution gives \(|R-\tilde R|\le(2y+6)\theta\), \(|a^2-1|\le2\theta\). Also \(|f-f(0)|\le14\theta,\ f(0)=1/16\). Therefore the pointwise difference between the weighted actual derivative \(f X'\) and left reference \(f(0)ty\tilde D^{-3/2}\ell(\tilde R,1)\) is bounded by
\[
 (244+12y)\theta\,ty(\theta+\epsilon)^{-3/2}.
\]
Integrating uses \(\int_0^{1/2}\theta(\theta+\epsilon)^{-3/2}d\theta\le\sqrt2\). The reference tail past θ=1/2 is ≤\(8\sqrt2\,ty<12ty\). Thus the entire left comparison error is <\((360+18y)ty\), without a t-dependent angular split. The full reference integral is \(f(0)\sqrt y J\), \(J=-2e^{-1}-4\int_0^1 e^{-s^2}ds\), as before.

On the right half put \(u=1-\theta\); \(D\in[u/2+\epsilon,u+\epsilon]\) and \(R\ge y/[4(u+\epsilon)]\). Thus \(|f X'|\le90ty(u+\epsilon)^{-3/2}e^{-y/[8(u+\epsilon)]}\), whose integral is ≤\(90ty\int_0^\infty v^{-3/2}e^{-y/(8v)}dv=90\sqrt{8\pi}\,t\sqrt y<460t\sqrt y\). In particular this deals with y small without losing a power of t.

The prefactor estimates from the previous proof are \(|E-e^{-y}|\le t^2(y+2y^2)e^{-y/2}\), \(|E'|\le t(2y+12y^2)e^{-y/2}\), \(\int f|X'|\le192\sqrt y\), \(\int fX<19\). Combining these with the two angular comparisons gives
\[
 \left|\int f(E X'+E'X)d\theta - e^{-y}f(0)\sqrt y J\right|
 \le1000t(1+y)^3 e^{-y/2}.
\]
For the arithmetic check, absorb t≤1/4 and \(\sqrt y\le1+y\) in the E-error, \(\sqrt y\le(1+y)/2\) in the right angular term, and bound the resulting polynomial by \(1000(1+y)^3\).

