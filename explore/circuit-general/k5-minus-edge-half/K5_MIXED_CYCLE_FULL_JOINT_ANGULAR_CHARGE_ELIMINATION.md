# Eliminate both remaining planar angles by joint Fourier--S³ charge contraction

For the full physical mixed spherical norm, not just a one-high family, all azimuths and transverse directions can be integrated by an exact coupled spectral identity at fixed three planar radii. The resulting representation leaves only those three radii. It differs from the common-azimuth Parseval reduction: relative-angle charges are now contracted as well, at the cost of a convergent multi-index series rather than a single classical elliptic evaluation. A uniform controlled truncation is proved on every interior radius annulus, including equal-radius chord collisions. No full numerical bound is claimed without a separate radial-rim estimate.

## The exact three-charge formula

At fixed planar radii \(r_i\in(0,1)\), let \(R_i=\sqrt{1-r_i^2}\). The edge variable is
\[
 z_{ij}=\tfrac12+\tfrac12r_i r_j\cos(\phi_i-\phi_j)
                      +\tfrac12R_iR_j\ell_{ij},
 \qquad \ell_{ij}=n_i\cdot n_j,\ \ n_i\in S^3 .
\]
The physical moving powers are \(a_{ij}=b_{ij}/2\in\{1,1,1/2\}\). The positive anchor site weights \(W_i(r_i,\phi_i)\) and their Fourier coefficients are exactly those in the planar azimuth notes. For a damping parameter \(0<\zeta<1\) expand
\[
 (1-\zeta z_{ij})^{-a_{ij}}
   =\sum_{m\in\mathbb Z,\,n\ge0} C_{ij}(m,n;\zeta)
       e^{im(\phi_i-\phi_j)}U_n(\ell_{ij}).
\]
These coefficients are nonnegative and symmetric in \(m\). Indeed, expand the physical binomial in \(z_{ij}\); multiplication by \(z_{ij}\) is a nonnegative finite shift operator in the product Fourier--Chebyshev basis. The constant shift has weight \(1/2\), the \(\pm1\) Fourier shifts each have weight \(r_i r_j/4\), and the two Chebyshev shifts each have weight \(R_iR_j/4\), with the negative Chebyshev mode omitted. Thus coefficients can be obtained via a simple lattice recurrence. For \(\zeta<1\) the wave expansion is absolutely uniform, since \(|U_n|\le n+1\) and the sum of weighted absolute coefficients of each \(z^k\) is its value \(1\) at coincident angular directions with the radii replaced by their actual positive correlations (at most \(1\)). No signed subtraction of endpoint powers is required.

Orthogonal projector composition on \(S^3\) forces the three indices \(n\) to agree and contributes \(1/(n+1)\). Integrating the three physical site azimuths independently then gives the exact angular contraction, before the known positive fixed radial factors:
\[
 \sum_{n\ge0}\frac1{n+1}
 \sum_{m_{12},m_{13},m_{23}\in\mathbb Z}
 C_{12}(m_{12},n;\zeta) C_{13}(m_{13},n;\zeta) C_{23}(m_{23},n;\zeta)
 \widehat W_1(-m_{12}-m_{13})
 \widehat W_2(m_{12}-m_{23})
 \widehat W_3(m_{13}+m_{23}).
\]
Here \(\widehat W_i(k)=\int W_i(\phi)e^{-ik\phi}d\phi/(2\pi)\); the signs are just phase conservation at each vertex. Each site Fourier coefficient is an exact rational differential integral on its single elliptic quartic (or can be enclosed by the earlier positive/analytic circle method). Conjugate charges ensure a real answer. No statement of absolute positivity of this final signed contraction is needed. For an independent convention check, with all site weights constant the ordinary angular monomial \(\prod_{\rm triangle}\cos(\phi_i-\phi_j)\) integrates to \(1/4\) from the two Fourier loop charges. Likewise \(\prod_{\rm triangle}\ell_{ij}\) integrates to \(1/16\) from the common \(U_1\) projector and the three factors of \(1/2\).

## Removal of damping and uniform interior truncation

Fix any interior annulus \(r_i,R_i\ge\kappa>0\). Let \(d_{ij}=(\theta_{ij}^2+\psi_{ij}^2)^{1/2}\) be product geodesic distance on \(S^1\times S^3\), with both component distances in \([0,\pi]\). The exact physical chord inequality
\[
 1-z_{ij}\ge\frac{\kappa^2}{2}[(1-\cos\theta_{ij})+(1-\cos\psi_{ij})]
                 \ge\frac{\kappa^2}{\pi^2}d_{ij}^2
\]
is uniform across equal planar radii and simultaneous angular collision. The normalized product sphere has ball probability \(\le2r^4/(3\pi^2)\) for \(r\le1\): use the circle arc length and \(\sin^2\psi\le\psi^2\) for the transverse cap.

For completeness, the three-edge angular singular product with exponents \(d_{ij}^{-b_{ij}}\) has a finite explicit bound whenever each \(b_{ij}<4\) and the total is below eight. Order its three distances; the largest is at least the second and the smallest two distances share a vertex. Conditional on that vertex, their radial distance laws are independent. For smallest distance \(u\le v\le1\) and exponent \(b<4\), dyadic shells give
\[
 \mathbb E[u^{-b}\mathbf1_{u\le v}]\le
 \frac{(2/(3\pi^2))\,2^b}{1-2^{b-4}}\,v^{4-b}.
\]
The second distance then has effective exponent \(\sum b_{ij}-4<4\), so another finite shell sum bounds its integral. For \(v>1\) the two larger-distance factors are at most one and the same one-distance bound suffices. Sum over the six orderings. This argument applies with an additional \(1/2\) exponent on any one edge and with the bounded physical site weights on the annulus.

For \(a\in\{1,1/2\}\),
\[
 0\le(1-z)^{-a}-(1-\zeta z)^{-a}
 \le (1-\zeta)^{1/4}(1-z)^{-a-1/4},
\]
by \(1-(1+x)^{-a}\le\min(1,x)\le x^{1/4}\) and \(z\le1\). Telescope the three factors and use the above shell bounds, giving a uniform, finite \(O_\kappa((1-\zeta)^{1/4})\) exact-angular damping error. At fixed damping, truncate each binomial at degree \(K\); since all \(c_l^{(a)}\le1\), the product error is bounded pointwise by \(3\zeta^{K+1}/(1-\zeta)^3\). Its finite spectral contraction then contains only \(|m|,n\le K\), so the displayed formula gives a certified finite reduction on the annulus. This estimate is conservative but handles a genuine equal-radii angular collision with no hidden cut on the directions.

The unregulated spectral formula itself is absolutely convergent at fixed interior radii. To see it, replace the site's Fourier coefficients by their absolute values. They sum finitely for \(r_i<1\) by circle analyticity, giving bounded functions \(\widetilde W_i\) with these modified coefficients. At each \(\zeta<1\) the absolute spectral sum is exactly the angular integral of the positive damped edge product times \(\prod_i\widetilde W_i\), by the same contraction. Its nonnegative termwise sum is bounded by \(\prod_i\|\widetilde W_i\|_\infty\) times the unweighted angular kernel integral, uniformly as \(\zeta\uparrow1\) by the shell argument. The nonnegative \(C_{ij}(m,n;\zeta)\) increase coefficientwise with \(\zeta\), giving absolute convergence in the limit. For the actual site phases, positive dominated convergence of the physical integrand identifies this sum with the full undamped angular value.

No division by a planar or transverse radius is used in the finite spectral identity itself, but the uniform damping bound deteriorates toward \(r_i=0\) or \(R_i=0\). Because the original full physical period is known finite, the exact identity holds almost everywhere in the radii and can be integrated as an exact remaining **three-radius** representation. It does not justify interchanging an uncontrolled signed spectral sum with the radial boundary integration, nor does it claim a certified numerical upper with a chopped rim. The full numerical bracket is unchanged.
