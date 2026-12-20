# A separated incoherent two-loop face: exact kernel, rate, and collision

This example uses the same coupled five-edge graph 01,02,03,12,23 as [the coherent channel calculation](COHERENT_IMAGE_TWO_LOOP_PERIOD.md). Vertex 0 is fixed with holomorphic coordinate zero and real height A; vertices 1,2,3 are integrated in both directions. Set integrated antiholomorphic sources and real momenta to zero and use holomorphic divergence \((\lambda_1,\lambda_2,\lambda_3)\), with no current word. Consider a single unfolded **real signed channel**: edges 12 and 23 are reflected, all other edges direct. Consider only the inward lower Schwinger face of edge 02. All results below use that channel's fixed normalized row orientation and are before any constant external image/folding multiplier. This is not an evaluation of the full image sum or of the other lower faces.

## Literal face kernel

Write \(b=t_{02}=\varepsilon\), \(X=t_{01}+t_{12}\), \(Y=t_{03}+t_{23}\), \(r=t_{01}/X\), \(s=t_{03}/Y\). Let
\[
w=2A,\qquad \Delta=XY+b(X+Y),\qquad f=\Delta/(XY),\qquad u=1/X+1/Y.
\]
The same holomorphic cycle basis as before gives \(dr\wedge ds\) coefficient \(-\lambda_1\lambda_3XY/\Delta\). The real cycle basis is
\[
C_R=\begin{pmatrix}1&1&0&1&0\\0&1&1&0&1\end{pmatrix}.
\]
Then \(M_R=\begin{pmatrix}X+b&b\\ b&Y+b\end{pmatrix}\), the fixed relative voltage is \((w,w)\), and the relative current is \(\ell_R=(wY,wX)/\Delta\). The real Gaussian energy is \(E=w^2(X+Y)/\Delta=w^2u/f\). On this face the real normalized mean wedge is \(\ell_{R,1}\ell_{R,2}\,dX\wedge dY/\sqrt\Delta\), since at fixed b the Jacobian of \(\ell_R\) is \(\ell_{R,1}\ell_{R,2}/\Delta\). The covariance term from the rank-two formula is \(b\,dX\wedge dY/(2\Delta^{3/2})\); it has the opposite sign to the unsigned channel's covariance. Both real terms depend only on X,Y, so only the holomorphic split coefficient contributes. The time Jacobian in order (b,X,Y,r,s) is \(-XY\); the inward radial orientation is therefore the negative of \(dX\wedge dY\wedge dr\wedge ds\). Combining these signs yields the exact cutoff integral
\[
K_{\varepsilon,L}
=\lambda_1\lambda_3\int_{2\varepsilon}^{2L}\!\!\int_{2\varepsilon}^{2L}
W_{\varepsilon,L}(X)W_{\varepsilon,L}(Y)\frac{e^{-w^2u/f}}{(XY)^{3/2}}
\left[\frac{w^2}{f^{7/2}}+\frac{\varepsilon}{2f^{5/2}}\right]\,dX\,dY,
\]
where \(W_{\varepsilon,L}(X)=\max(0,\min(1-\varepsilon/X,L/X)-\max(\varepsilon/X,1-L/X))\) is the split-interval length. Thus this is a genuine coupled mean-and-covariance kernel at positive cutoffs, not a product assumption.

## Separated limit and uniform error

For w>0 put \(W_{0,L}(X)=1\) on (0,L], \(2L/X-1\) on (L,2L), and zero outside. The UV limit at finite L is
\[
K_{0,L}=\lambda_1\lambda_3\left[w\int_0^{2L}
W_{0,L}(X)X^{-3/2}e^{-w^2/X}\,dX\right]^2.
\]
The factorization emerges only in the limit, as the central short edge pins the junction at the positive height while both branches connect to the negative lift. The quantitative estimate
\[
|K_{\varepsilon,L}-K_{0,L}|\le 33\pi|\lambda_1\lambda_3|\frac{\varepsilon}{w^2}
\]
is uniform for \(0<\varepsilon<L<\infty\). To prove it, on the positive support \(X,Y\ge2\varepsilon\) one has \(1\le f\le2\). With the common factor \((XY)^{-3/2}\) omitted, the derivative in b of the mean factor is bounded by
\[
w^2 e^{-w^2u/2}\bigl((7/2)u+w^2u^2\bigr).
\]
The covariance is bounded by \((\varepsilon/2)e^{-w^2u/2}\). The split-width change (including the newly opened range \(X<2\varepsilon\) or \(Y<2\varepsilon\)) is at most \(2\varepsilon u\) in the product of the widths; apply this to the limiting mean density. For every \(c>0\) and integer n≥0,
\[
\int_0^\infty\!\int_0^\infty (XY)^{-3/2}u^ne^{-cu}\,dX\,dY=\pi n!/c^{n+1}.
\]
This follows from \(v=1/X,z=1/Y\) and the beta integral on their ratio. The derivative, covariance, and split-width estimates then give respectively \(30\pi\varepsilon/w^2,\pi\varepsilon/w^2,2\pi\varepsilon/w^2\). No subtractions are used. The finite-L limit tends to \(\pi\lambda_1\lambda_3\) as L→∞ by the elementary half-Gaussian integral; the uniform error above gives the same simultaneous limit for this particular separated signed face.

## Sharp collision order in the same two-loop face

At any fixed finite L, take w↓0 in \(K_{0,L}\) using \(X=w^2/z\). The factor in brackets tends to \(\sqrt\pi\), so \(K_{0,L}\to\pi\lambda_1\lambda_3\). In contrast, at w=0 before taking the cutoff away the mean wedge is exactly zero. Scale \(X=\varepsilon x,\ Y=\varepsilon y\) in the covariance term and use its positive integrable bound. The limit is
\[
\frac{\lambda_1\lambda_3}{2}\int_2^\infty\!\int_2^\infty
\frac{(x-2)(y-2)}{(xy+x+y)^{5/2}}\,dy\,dx
=\lambda_1\lambda_3\,\frac{2}{3}
\left[\sqrt8-7\arctan(1/\sqrt8)\right].
\]
To evaluate it, integrate \(y-2\) first after shifting y by two, then substitute \(z=\sqrt{3x+2}\). The remaining integral is \((4/3)\int_{\sqrt8}^\infty (z^2-8)/(z^2+1)^2\,dz\). The bracketed coefficient is about 0.2997125, strictly different from π. At every positive cutoff taking w→0 directly is continuous in the original integral. The noncommutation is therefore between endpoint height and the UV limit in this one genuinely coupled channel and face. It does not assert that the full image sum or combined face chain has the same discontinuity.

## Replay

Three exact rational dense-Gaussian controls evaluate the exponent, mean term, covariance term, and time-chart orientation separately. Deterministic quadratures at 24 separated cutoff settings then check the derived explicit rate without being used to prove it. An independent numerical integration checks the collision constant.

Run `python -B subject/foundations/defects/check_incoherent_signed_two_loop_face.py`.
