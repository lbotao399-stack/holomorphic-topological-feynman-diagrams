# All central holomorphic derivative orders on the mixed multi-theta family

For \(H=T=1\), take one central edge \(x\) and \(m\ge1\) two-edge paths through distinct vertices \(y_i\). In the ordered heat-kernel primitive of [the first-derivative calculation](holomorphic_multitheta_oriented_sum_exact.md), replace the fixed central factor with \(\partial_{z_x}^{\,k}P_a(x)\), \(k\ge0\), and take the exterior \(d'\) of the entire primitive, including the holomorphic volume placed on its left. The resulting signed heat-mark sum converges on all compact smooth tests as **all cutoffs go to zero at arbitrary independent rates**. Its support is total coincidence. For odd \(m\) it is zero. For even \(m\), let \(c_{\boldsymbol\ell,n}\) denote the Taylor coefficient of \(z_x^n\prod_i z_{y_i}^{\ell_i}\). Then its pairing equals
\[
C_{m,k}\sum_{\substack{n+\sum_i\ell_i=m+k\\ n\ge0,\ \ell_i\ge1}}c_{\boldsymbol\ell,n},\qquad
C_{m,k}
=(-1)^{k+1}i^{m+1}2^{1-m/2}k!(m-1)!!
\,\pi^{2m+3/2}\frac{\Gamma(k+3/2)}{\Gamma(k+(m+3)/2)}.
\]
If the sign convention applies \(d'\) only to the propagator product before wedging the holomorphic volume, multiply by \((-1)^{m+1}\). This is a scalar ordered-graph calculation, not a claim about the color-, vertex-, or operator-summed physical quantum differential.

## Uniform branch-jet expansion to arbitrary finite order

Write \(r=|x|\). Angular weight is the exponent of common complex rotation of \(x\) and the side variables being integrated; coefficients of the spectator variables can be fixed. A full branch \(I_x\) has kernel \(R_b(|y|)R_c(|x-y|)J(x,y)\), with \(J=u_y\bar z_x-u_x\bar z_y\). A partial branch \(K_{ab,x}\) has product of the indexed coefficients in \(P(y)P(x-y)\), one index \(a\) at \(y\), one \(b\) at \(x\); its coefficient weight is \(-\delta_a-\delta_b\), where \(\delta_{\mathrm{real}}=1\) for a \(du\) leg and \(\delta_{\mathrm{complex}}=0\) for \(d\bar z\). The full coefficient weight is \(-1\).

Expand side tests into monomials of degree \(\ell\) times a fixed radial bump and a Taylor remainder. The full constant branch moment vanishes exactly by radial covariance and the alternating factor. The following bounds are uniform in all positive heat times:

* On a monomial jet of degree \(\ell\ge2\), subtract the integrated \(x\)-Taylor terms of degrees \(0\le n\le\ell-2\) from either branch kernel. Each such coefficient is finite; the remainder is \(O(r^{\ell-1}(1+|\log r|))\). For \(\ell=0,1\) retain the exact branch moment, which is \(O(r^{\ell-1}(1+|\log r|))\) except for the exactly zero full constant moment. A full or partial local-jet term, including the Taylor-subtracted remainder, has angular weight at most \(\ell-1\) or \(\ell-\delta_a-\delta_b\), respectively. The exact moment transformation law under rotation gives this, and the integrated \(x\)-Taylor subtraction preserves that law.
* An integrated \(x\)-Taylor term of degree \(n\) has weight at most \(n-1\) for the full branch (its alternating factor is already linear in \(x\) with angular weight 0 or \(-1\)), and at most \(n\) for the partial branch. The same bounds hold when integrating against any fixed, non-polynomial branch test.
* On a Taylor remainder of order \(\ell_0\), one can keep all integrated \(x\)-Taylor terms through degree \(\ell_0-2\), with an \(O(r^{\ell_0-1}(1+|\log r|))\) remainder and with the same Taylor-term weight bounds.

For the estimates split at \(|y|=2r\). Near the origin, the product of propagators is bounded by \(|y|^{-2}|x-y|^{-2}\); scaling with \(|y|^\ell\) gives \(r^{\ell-1}\), uniformly in the cutoffs. Each retained Taylor term has the same integrated bound in this inner region. Outside, every \(n\)th \(x\)-derivative of the kernel is bounded by \(C_n |y|^{-4-n}\) with \(x\) on the segment from zero to its target, by the heat radial representation. The coefficient times a degree-\(\ell\) test is integrable for \(n\le\ell-2\); the radial Taylor remainder of order \(\ell-1\) contributes at most the stated logarithm. These estimates use only uniform bounds on finitely many compact test derivatives. Taylor projections can be applied in each branch variable in turn, with multilinear seminorm bounds in the remaining variables.

## Convergence of the full \(d'\)-sum

Pair the signed sum against a compact smooth test by Stokes on the primitive. The central derivative coefficient is bounded by \(C_k r^{-2-k}\), with angular weight \(-k-\delta_{\rm central}\). This holds since \(\partial_{z_x}^k R_a\) supplies \(\bar z_x^k\) times a radial function, whereas the propagator numerator is untouched. Require only side jets through degree \(k+1\) and \(x\)-jets through degree \(k\) from \(d'\) of the test; use the preceding expansions.

If the test derivative is at \(x\), all side projections are full. A term with radial branch and test order \(q\) (ignoring logarithms) has angular weight at most \(q-k\) by the full branch bounds. The radial volume with the central factor is \(r^{q-k}dr\), so the only potentially nonintegrable orders are \(q\le k-1\). Every such term has strictly negative angular weight and vanishes after angular integration at each fixed radius and every finite cutoff. The higher-order remainders are integrable.

If the test derivative is at a side site, exactly that path supplies one side leg and one \(x\) leg via \(K\); all other branches are full. For an analytic \(K\) term its weight is at most its radial order, so the same bound \(q-k\) holds. For a local \(K\) term of monomial degree \(\ell\), its radial order is \(\ell-1\) and the weight bound is that order plus \(1-\delta_a-\delta_b\). But the \(x\)-wedge requires exactly one \(du_x\) between the central factor and the partial path's leg, so \(\delta_b+\delta_{\rm central}=1\). The total bound is again \(q-k\), or smaller. The smallest radial order of any partial branch is \(-1\), explaining why keeping jets through \(k+1\) leaves only integrable remainders. Thus all potentially nonintegrable terms again vanish shellwise. No parity or equality of heat times is used here.

For fixed \(r>0\), all branch integrals converge by local integrability: the two singularities in a path are separated. The finite integrated Taylor terms also converge since their time-zero bounds are integrable. This gives pointwise shell convergence and a uniform integrable radial majorant after the exact angular cancellations, proving unconditional rate-independent distributional convergence. Tails separated from \(x=0\) are already ordinarily integrable.

## Reduction to the central mark and exact pairing

Rate independence permits all side times \(b=a^{k+3}\). For a side heat mark, changing its selected displacement to \(y\), the scalar integral in that branch is \(G_b(y)R_b(|x-y|)J(x,y)\), multiplying \(\partial_{z_x}^kR_a(|x|)\) and the other full branches, with a fixed sign not needed for the estimate. Its constant jet is zero, and its first-order absolute remainder is \(O(\min(r/\sqrt b,b/r^2))\) as proved for \(k=1\) (the marked branch itself has not changed). The central scalar derivative is \(O(\min(r^{-3-k},r^k a^{-3/2-k}))\). Integrate in \(r\), splitting at \(\sqrt b\) and \(\sqrt a\), to obtain \(O(b\,a^{-(k+2)/2})\). This tends to zero on the chosen path for all \(k\ge0\). Therefore only the central mark survives.

Its heat factor is \(\partial_{z_x}^kG_a=(-\bar z_x/(4a))^kG_a\). It is concentrated on \(x=0\). If any side site is separated from zero, that branch has an ordinary \(x\)-Taylor expansion starting at degree 1, whose terms have weight at most degree minus one. In the other branches use the jet expansion just proved. Any term of radial order \(q\le k\) now has strictly negative total angular weight, so vanishes exactly. The rest is \(O(a^{1/2}(1+|\log a|)^p)\) by heat centering. Thus there is no surviving contribution away from complete coincidence. The rate-independent limit has exact homogeneity: its scalar density scales with degree \(-(4m+3+k)\) in \(3m+3\) real dimensions by the finite-cutoff scaling (heat times scale quadratically). Being supported at one point, it acts on Taylor jets of degree \(m+k\) only. Its angular weight is \(-(m+k)\), so these jets must be entirely holomorphic. On those jets real reflection of all \(u\) coordinates gives parity \((-1)^m\), so odd \(m\) vanishes.

For even \(m\) test each holomorphic monomial times a Gaussian, which does not change its homogeneous jet. Gaussian tails satisfy the same separated-variable estimates; alternatively insert a large compact cutoff and use support and the heat estimates in the separated tails. Condition on \(x\) in the Schwinger Gaussian and write \(z_{y_i}=\alpha_i z_x+\xi_i\), with independent centered complex residuals. The branch alternating factor contributes only its \(-u_x\bar \xi_i\) part. If \(\ell_i=0\) the residual cannot be paired and the coefficient is zero. Otherwise the residual pairing picks \(\ell_i\alpha_i^{\ell_i-1} z_x^{\ell_i-1}\), with \(2S_i\) for the complex residual variance. The central complex moment is \(k!(2V_x)^k\), and the real moment is \((m-1)!!V_x^{m/2}\). Here \(S_i\) and \(V_x\) are scalar conditional and central variances. Along the side-first profile the auxiliary fractions \(r_i\) occupy their full uniform intervals and \(\alpha_i=1-r_i\); thus each \(\ell_i\alpha_i^{\ell_i-1}\) averages to 1. The radial/conductance integral is
\[
\int_{(0,\infty)^m}
\frac{d^mp}{\sqrt{\prod_i p_i}\,(1+\sum_i p_i)^{k+(m+3)/2}}
=\pi^{m/2}\frac{\Gamma(k+3/2)}{\Gamma(k+(m+3)/2)} .
\]
Dominated convergence is justified by the same monotone rescaled Schur majorant as for the real central marks, and \(0\le\alpha_i\le1\). Finally combine the orientation factor \((-2i)^{m+1}\), the heat and branch wedge factors, \((-1)^k\) from the derivative of the heat, and \((-1)^{m+1}\) from moving \(d'\) across the holomorphic volume. The prefactor before the conductance integral is \((-1)^{k+1}i^{m+1}2^{1-m/2}k!(m-1)!!\pi^{3(m+1)/2}\), giving the asserted coefficient. For \(k=1\) this reduces to the previously derived \(6i^{m+1}\pi^{2m+3/2}/[(m+1)(m+3)]\).

## Equal-cut diamond replay for k=0–5

For \(m=2\) use \(z_x^k z_y z_z\) times the same symmetry-invariant Gaussian as in the \(k=1\) replay. Divide by the common prefactor \((-1)^{k+1}i^3 k!\pi^{9/2}\). The central piece is the shifted-square integral \(I_k=J_{2,k+5/2}(2,2)\). In each oriented side piece, differentiating the central unmarked radial kernel supplies \(S^k\) instead of \(S\); Wick replaces the central complex moment by \(k!(2V_x)^k\). The Schur exponent is \(k+5/2\). Integrating the central Schwinger variable \(S\) yields
\[
S_k=\frac1{k+3/2}\int_0^{1/2}\!\int_0^{1/2}
\frac{\sqrt v(1-2p)}{\sqrt p(v+p)(1+v+p)^{k+3/2}}\,dv\,dp.
\]
As before, it is enough to compute one side due to the reflection and path-exchange symmetry, and the extra reflected term \(z_x^{k+1}z_z\) has no corresponding \(y\) residual and pairs to zero. Thus independently check \(I_k+4S_k=\pi/(k+3/2)\) by numerical polar quadrature. The right side is exactly the coefficient obtained by eliminating the side marks along the side-first profile.

Run `python -B subject/foundations/bv/marked/verify_holomorphic_multitheta_all_derivatives.py` for the independent equal-cut replay.
