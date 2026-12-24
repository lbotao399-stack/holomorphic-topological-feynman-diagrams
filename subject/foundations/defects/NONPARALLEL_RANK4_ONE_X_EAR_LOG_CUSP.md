# One x-ear waveform: exact reduced integral and a stronger full-amplitude logarithmic cusp

Use the independent five-profile formula with \(H_x(x)=\cos(kx)\) and \(F,G,H_y,H_z\equiv1\). This is a different ear from the z-return-profile example: x lies on the two-ear star remaining in singleton c. Let \(v=A|k|\). The full unwindowed amplitude at positive A is
\[
K_x(v)=-\frac{4\pi^2}{9}\cos v-\frac{2\pi^2}{3}U(v)-8 S_x(v)
\]
with \(S_x(v)=\mathcal S_1[1,\cos(vx),1]\) (exact radial scaling). The star term below is an absolutely integrable real three-variable reduction. Its actual leading low-frequency correction is logarithmic:
\[
S_x(v)=\frac{\pi^2}{12}-\frac{\pi^3}{60}v\log(1/v)+O(v),
\qquad
\boxed{\displaystyle K_x(v)=-\frac{16\pi^2}{9}+
\frac{2\pi^3}{15}v\log(1/v)+O(v)} .
\]
Thus an x ear, unlike the z ear, exhibits a full \(|k|A\log(1/(|k|A))\) cusp, not merely a local contact log or a Hölder estimate. The y-ear conclusion is identical by the exact x/y involution.

## Reduction of the weighted singleton star

Keep A in the formulas below and put \(d_\tau=A-\tau u,\ m_\tau=(1-s)A+s\tau u,\ D_\tau^*=d_\tau^2+h\), with \(\tau=\pm1\), \(0<s<1\), \(h>0\). The symbol \(D_\tau^*\) here is the squared residual plus the Laplace variable, not the heat function \(D_T(z)\). Set \(B_-(h,u)=d_+/\sqrt{D_+^*}-d_-/\sqrt{D_-^*}\) where subscript signs in this paragraph are the **image signs** (\(d_+=A-u,d_-=A+u\)). Then
\[
\begin{split}
\mathcal S_A[1,\cos(kx),1]
={}&\frac{A\pi^2}{16}
\int_{\mathbb R}du\int_0^\infty dh\int_0^1 ds\,
\frac{B_-(h,u)}{(D_+^*D_-^*)^{3/2}}\\
&\quad\times
\sum_{\tau=\pm1}\frac{\tau\,e^{-|k|\sqrt{s(1-s)D_\tau^*}}}{\sqrt{D_\tau^*}}
\left[
h(s+\tfrac12)d_\tau\cos(km_\tau)
-\frac{k h^2}{4}(s^2+s+\tfrac13)\sin(km_\tau)
\right].
\end{split}
\]
At \(k=0\) the s integral of \(s+1/2\) is one, so the exact \(V_A\) density and integral \(\pi^2/12\) are recovered.

For the sign of the new term, let \(t\) be the y split; since its real path form has no dt component, its hol row must supply \(Y\,dt\). Write \(\ell_X=dX/X-db/b,\ \ell_0=db/b-de/e\) and \(\phi=(s+t)/G_*\). Ordinary x slots thus use the averaged \(\phi=(s+1/2)/G_*\), while the real x-ds term needs the hol base row \(\phi\ell_X\), so \(\phi^2\) averages to \((s^2+s+1/3)/G_*^2\). For that second case, the real x term is \(K\,ds\) with \(K=D_X N/[2s(1-s)]\). Pulling ds ahead of \(P_b\) changes sign once and applying \(\iota_{\partial_u}\) changes it back. In the hol wedge \(\ell_X\wedge dt\wedge \ell_0\), moving dt first is negative, which cancels the sign from moving the real ds past those three hol differentials. Since no dX is supplied on the real side, only \(dX/X\) from \(\ell_X\) contributes. In the remaining two spatial alternatives b/e the base contraction is proportional to \(z_e-\sigma z_b=A(1-\sigma)\), giving only reflected e, with the same base sign as the ordinary slot. Finally \(N=-kX s(1-s)e^{-k^2Xs(1-s)/4}\sin(km_\tau)/2\), yielding the minus sign in the reduced second term.

For explicit time integrations, in each chosen x image the pre-Laplace core is
\[
\frac{A\,D_b(A-u)D_e(A+u)\,F_Y^{D}}{4b^2 e^2 G_*^2}
\frac{\tau D_X(d_\tau)}{X}
e^{-k^2Xs(1-s)/4}
\left[(s+\tfrac12)d_\tau\cos(km_\tau)
-\frac{k(s^2+s+1/3)}{2G_*}\sin(km_\tau)\right],
\]
summed in \(\tau\). Here \(F_Y^D=F_Y(A-u)-F_Y(A+u)\). Laplace parameters for \(G_*^{-2},G_*^{-3}\) are \(h\) and \(h^2/2\). The b,e integrals contribute respectively \(\Gamma(3/2)/(D_+^*)^{3/2}\), \(\Gamma(3/2)/(D_-^*)^{3/2}\); Y contributes \(\sqrt\pi B_-\); X contributes \(\sqrt\pi e^{-|k|\sqrt{s(1-s)D_\tau^*}}/\sqrt{D_\tau^*}\). This gives exactly the displayed integral and factor \(A\pi^2/16\). The ordinary term is L1 after absolute D folding by the same \(V_A\) envelope. The second term's split exponential has \(\int_0^1e^{-a\sqrt{s(1-s)}}ds\le C/(1+a^2)\), using either endpoint square-root variable. This and its sine factor give L1 at fixed k in the estimates below. No polynomial approximation under divergent time integrals is assumed.

## Exact marginal logarithm and error control

Set A=1 and \(v=|k|\). The expression is even in k. For \(R=|u|\ge2\), set \(W=R^2+h\); then \(D_\tau^*\asymp W,\ |B_-|\le C R/\sqrt W,\ |d_\tau|\le C R,\ |m_\tau|\le C R\), uniformly in the split. The ordinary-term absolute h integrand is bounded by \(C h R^2/W^4\), with h integral \(O(R^{-2})\).
* Replacing the ordinary cosine by one costs at most this bound times \(\min(1,v^2R^2)\), hence total \(O(v)\) over \(R\ge2\).
* On \(2\le R\le1/v\), expand only the damping exponential to first order, with global error \(|e^{-a}-1+a|\le a^2/2\), \(a=v\sqrt{s(1-s)D_\tau^*}\). The h error is \(C v^2 h R^2/W^3\), giving \(O(v^2)\) per R, hence \(O(v)\) over that interval. This does not assume h small. For \(R>1/v\) the unexpanded difference is \(O(R^{-2})\) after h, hence \(O(v)\).
* The weighted split-slot term retains \(\min(1,vR)\) from its sine and the split damping bound. Its far absolute mass after h is at most
\[
C\,\frac{v\min(1,vR)}{R(1+v^2 R^2)} .
\]
Its integral is \(O(v)\) by splitting at \(1/v\). For bounded u it is \(O(v^2)\): the numerator \(h^2\) cancels the worst \((d_\tau^2+h)^{-2}\) at a shifted anchor, and the large-h tail is integrable.
* On bounded u the ordinary difference is \(O(v)\) by \(|e^{-a}-1|\le a\) (the square root cancels) and the regular local \(h^{-1/2}\) envelope at \(|u|=1\). All these bounds hold before relying on a cancellation between the two star slots.

The remaining linear damping term on \(2<|u|<1/v\) is \(v L(u)\), where
\[
L(u)=\frac{\pi^3}{64}\,u\int_0^\infty
\frac{h B_-(h,u)}{[(1-u)^2+h]^{3/2}[(1+u)^2+h]^{3/2}}\,dh .
\]
Indeed \(\int_0^1(s+\tfrac12)\sqrt{s(1-s)}ds=\pi/8\), and \(\sum_\tau \tau d_\tau=-2u\). For large \(|u|\), scaling \(h=u^2 y\) and using the even, dominated expansion in \(1/|u|\) of the scaled kernel gives
\[
L(u)=-\frac{\pi^3}{120|u|}+O(|u|^{-3}),
\]
since the leading signed B factor is \(-2\,\mathrm{sgn}(u)/(1+y)^{1/2}\) and \(\int_0^\infty y/(1+y)^{7/2}dy=4/15\). Integrating both signs of u produces \(-(\pi^3/60)v\log(1/v)\). This proves the full stated logarithm with explicit controlled remainder, rather than asserting the pointwise first frequency derivative can be inserted under the integral. The ordinary term's such derivative would fail by the displayed marginal \(1/|u|\) tail.

At high \(v\), the star's x marginal is absolutely continuous and L1 by the contracted affine-measure argument (the singleton normal collapses w, not x); therefore \(S_x(v)\to0\) by Riemann–Lebesgue. The independent outer bubble \(U(v)\to0\) as already evaluated, leaving \(K_x(v)=-4\pi^2\cos v/9+o(1)\) as its exact leading atomic oscillation. A subleading large-v rate for this star is not claimed.
