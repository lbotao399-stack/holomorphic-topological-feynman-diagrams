# Correlated negative-ray cutoff s≥320 on a physical ratio patch

On physical \(11/10\le b\le6/5\), \(0<q\le1/2\), the exact corrected normalized negative source satisfies \(S(s)=sA(-s)<C<0\) for **every \(s\ge320\)**. In this patch \(t\le3/8\), so negativity of the limiting finite part C follows directly from [the pinned quartic sign proof](CUTOFF_32.md). This excludes roots on the outer negative ray only; bounded negative phases and positive-phase earliest fold remain open. Here \(-s\) is actual phase, not the moving near-one scale.

In the established notation let \(z=1/b\), \(d\mu=dx/(\pi\sqrt{x(1-x)})\), \(g_j=f_j/(1-qx)^{3/2}\), and \(a=f_0(0)=32(z-1)(z+1-2q)\le-80/33\). The exactly checked jets give
\[
f_j=c_ja(1-2qx)+x^2p_j(x,z,q),\qquad (c_0,c_1,c_2,c_3)=(1,2,0,0).
\]
As before subtract \(c_ja(1-qx/2)\) from \(g_j\), leaving \(r_j\). Use \(\left|(1-y/2)(1-y)^{3/2}-(1-2y)\right|\le(9/8)y^2\) for \(0\le y\le1/2\), \(|a|\le32/3\) and \((1-qx)^{-3/2}\le17/6\). The exact single Bernstein box \(x\in[0,1],z\in[5/6,10/11],q\in[0,1/2]\) bounds the four \(\|p_j\|_\infty\) by
\[
(31993/1296,7007/216,37/108,11/162).
\]
It follows that \(|r_j|\le M_j x^2\) for \(M=(79,109,1,1/5)\), using the individual inequalities \((17/6)(\|p_j\|_\infty+3c_j)<M_j\). These bounds account for the x=0 endpoint exactly before any square-root estimate.

For \(J=\int e^{-sx}d\mu\), \(I=-2sJ'\), the exact integrated subtraction identity from the gamma criterion gives
\[
S(s)-C=a[(1-q/2)I-(q/2)J]
-\int_0^1\!e^{-sx}\sum_{j=0}^3(-1)^j j!r_j(x)\sum_{m=0}^j\frac{(sx)^m}{m!}\frac{d\mu(x)}{x}.
\]
Indeed \(\gamma_j(sx)=j![1-e^{-sx}\sum_{m=0}^j(sx)^m/m!]\), so the regular remainder tends to the corresponding full moment; the baseline tends to \(aq/2\). This is an exact correlated identity, not the previously failed max-envelope criterion.

For s≥8, use increasing reweighting \((1-x)^{-1/2}\) relative to the truncated Gamma measure proportional to \(x^{-1/2}e^{-sx}\). It can only raise the mean of x. The truncated mean after \(u=sx\) integration by parts yields
\[
 I/J\ge1-\frac{2\sqrt{s}e^{-s}}{\int_0^s u^{-1/2}e^{-u}du}\ge 503/512 .
\]
For the final inequality the denominator is at least \(4/3\) and \(\sqrt{s}e^{-s}\le3/256\). Also \(J>1/(2\sqrt{s})\): in the lower integral substitute u=sx and integrate \(1-u+u^2/2-u^3/6\) times \(u^{-1/2}\) on [0,1], and the lower constant \(1/(\sqrt{2}e^2)\) on [1,2]. Their sum is at least \(52/35+32/363>11/7>\pi/2\). Thus the baseline is at most \(-(4985/8448)s^{-1/2}\).

For the absolute integral remainder, on x≤1/2 use \(\sqrt 2/\sqrt\pi<1\) and the exact Gamma moments to obtain the upper coefficient
\[
s^{-3/2}\sum_j M_j\sum_{m\le j}\frac{j!\,\Gamma(m+3/2)}{m!\sqrt\pi}=(2945/16)s^{-3/2}.
\]
On x≥1/2, \(\pi^{-1}\int_{1/2}^{1}\sqrt{x}/\sqrt{1-x}\,dx<1\), and the residual polynomial is bounded by \(956/5+(561/5)s+(8/5)s^2+(1/5)s^3\le s^3/4\) for s≥100. Since \(e^{-s/2}\le9!2^9/s^9\), this contributes at most \(9!2^7/s^6<(1/20)s^{-3/2}\). Consequently
\[
S(s)-C\le -\frac{4985}{8448\sqrt s}+\frac{14729}{80s^{3/2}}<0\qquad(s\ge320).
\]
Final strict inequality is exact rational multiplication at the endpoint.

The source polynomial reconstruction and the one-box exact Bernstein computation ran once (CPU6, cap 30 s, EXIT 0). The portable replay adds exact norm and rational cutoff asserts; the full Bernstein box and scalar cutoff were subsequently rerun independently. Replay SHA \(`22aba3a5c97355f00e67f910bf2db0ae5608f15d9c10f24978c491e330cb4f72`\), author Bernstein receipt SHA \(`81e7e05da8f78c7a75947b7fb4d65aa3c51d454358dc800466cb8a8fba3f18e3`\). No broad source graph, phase grid, or additional full calculation.
