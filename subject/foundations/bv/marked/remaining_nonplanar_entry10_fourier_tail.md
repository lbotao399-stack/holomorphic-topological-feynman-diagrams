# Entry 10: a diagonal-inclusive, certified Fourier truncation on compact focal-trimmed charts

Use the four-variable chart and normalization in [the entry-10 chart](remaining_nonplanar_entry10_four_variable.md). This is a quantitative improvement over cutting out the diagonal before taking the spectral limit. It does not supply a rigorous interval for the full amplitude.

Write the rotationally averaged numerator as \(\sum_{m=-M_0}^{M_0}f_m e^{im\phi}\) with the complex Fourier convention (for the previous finite polynomial, \(M_0\le16\) suffices). The coefficients are algebraic functions of the retained shape. Define
\[
d=\sqrt{(\rho_u-\rho_v)^2+(s_u-s_v)^2},\quad
D=\sqrt{(\rho_u+\rho_v)^2+(s_u-s_v)^2},\quad
h=(D+d)/2,\qquad r=(D-d)/(D+d).
\]
Then \(A-B\cos\phi=h^2(1-re^{i\phi})(1-re^{-i\phi})\). Off the shape diagonal, multiply the two binomial series. The \(m\)-th complex Fourier coefficient of \(1/\sqrt{A-B\cos\phi}\) is
\[
b_m=\frac1h\sum_{j\ge0}c_jc_{j+|m|}r^{2j+|m|},\qquad
c_j={2j\choose j}/4^j .
\]
It is nonnegative. The shape diagonal is null, so values there need not be assigned. In particular truncation for \(j\le N\) gives the pointwise upper error \(r^{2N+2+|m|}/(h(N+2)(1-r^2))\). Indeed \(c_j\) is decreasing and \(c_j^2\le1/(j+1)\) by induction: \(((2j+1)/(2j+2))^2\le(j+1)/(j+2)\).

Let \(\mathcal D\) be any measurable subset of \(0\le\rho_u,\rho_v\le R,\ |s_u|,|s_v|\le R\), whose two distances from each of \(u,v\) to either fixed focus are bounded below by a positive constant. No gap in \(d\) is needed, and neither axial endpoint is cut. Fix a bound \(C_\Sigma\ge \sup_\mathcal D\sum_m |f_m|\). It is finite from explicit star formulas, since only distances to the separate fixed foci occur in shape denominators after averaging. One may bound it by the sum of individual coefficient bounds after expanding the polynomial in \(\cos\phi,\sin\phi\), each having complex Fourier absolute coefficient sum 1. No estimated Fourier coefficient or QMC quantity should enter \(C_\Sigma\).

For \(D\le L=3R\), \(r\le e^{-2d/D}\le e^{-2d/L}\), by integrating the logarithmic derivative of \((1-\alpha)/(1+\alpha)\) with \(\alpha=d/D\). Also \(\rho_u\rho_v/h\le2\rho_u\rho_v/(\rho_u+\rho_v)\le R\). For fixed \(u\), enlarge the two difference coordinates to \(\mathbb R^2\), where the radial integral of \(e^{-4jd/L}\) is \(2\pi(L/(4j))^2=\pi L^2/(8j^2)\). The possible \(u\) rectangle has area \(2R^2\). Thus the integrated tail in the affine amplitude of the earlier chart (azimuth prefactor \(2\pi/(256\pi)=1/128\)) is at most
\[
\frac{C_\Sigma\pi L^2R^3}{512}\sum_{j>N}j^{-3}
\ \le\ \frac{C_\Sigma\pi L^2R^3}{1024 N^2},\qquad N\ge1.
\]
The bound controls the sum of absolute integrated tails, including diagonally touching pieces. Constants can be localized to boxes using their own \(C_\Sigma\), measure of the first shape projection, maximum \(D\), and maximum \(\rho_u\rho_v/h\). For separated boxes the pointwise geometric error is often much tighter. Note that the finitely many signed numerator modes are not thereby monotone; if needed, apply positive and negative parts separately.

Every retained summand is algebraic and has only removable measure-weighted axis coincidences away from the foci, with \(\rho_u\rho_v/h\) explicitly bounded. Thus a strict interval on a compact trimmed domain needs only finite algebraic cubature and this explicit error. This does not quantify the missing focal/outer contributions. The termwise bound is not a global tail estimate with \(R\) sent to infinity: \(C_\Sigma\) and the displayed prefactor need not remain bounded. The earlier local/large-position proof still gives the order of limits, but must be made quantitative (or an independent interval certificate provided) before claiming a sign.

The [Python replay](remaining_nonplanar_entry10_fourier_tail.py) compares 68 coefficients to direct independent quadrature over four shapes, including a near-coincident and an axis-endpoint shape, and checks the pointwise finite-prefix enclosure numerically. The integrated error estimate above is analytic, not inferred from the comparison.
An independent periodic trapezoid replay on five shapes also agrees with the coefficient series; worst absolute residual is below 5e-13, including a near-diagonal distance 0.0003. The inequality itself is analytic and does not rely on numerics.

## Faster bound using the normal numerator (entry 10 specifically)

The estimate improves to order \(N^{-3}\) without changing the truncation. Assume \(C_1\) bounds the numerator at zero azimuth in the form \(|\sum_m f_m|\le C_1d\), and \(C_M\ge\sup\sum_m |m f_m|\). The former bound holds here directly: the explicit normal numerator at \(\phi=0\) is the projection of the difference of two vectors at distance \(d\); the remaining numerator is bounded uniformly in orientation on every compact focal-trimmed chart. No smoothness across an axial endpoint is needed.

For each \(j\), subtract the coefficient with \(m=0\) before bounding the signed sum. The elementary inequalities
\[
0\le c_j-r^m c_{j+m}\le c_j\,m\bigl(1-r+1/[2(j+1)]\bigr),\qquad m\ge0,
\]
follow by telescoping the \(m\) factors \(c_{j+k+1}/c_{j+k}=1-1/(2(j+k+1))\) and bounding \(1-r^m\le m(1-r)\). Consequently, denoting \(W=\rho_u\rho_v/h\), the affine tail integrand before the factor \(1/128\) is bounded at order \(j\) by
\[
c_j^2 e^{-4jd/L}\{(RC_1+C_M)d+RC_M/[2(j+1)]\}.
\]
Here \(W\le D/2\) by \(\rho_u\rho_v\le D^2/4\) and \(h\ge D/2\); hence \(W(1-r)\le d\) even as \(D\to0\). The two-plane integral of \(d\,e^{-4jd/L}\) is \(\pi L^3/(16j^3)\). Together with the previous two-plane integral without \(d\), and with \(c_j^2\le1/(j+1)\) and \(\sum_{j>N}j^{-4}\le1/(3N^3)\), this gives the stronger affine remainder
\[
\frac{\pi R^2}{3072N^3}\left[(RC_1+C_M)L^3+RC_M L^2\right].
\]
This bound uses the signed combination of Fourier modes at *each common* truncation index, not separate tolerances on differently truncated modes.
