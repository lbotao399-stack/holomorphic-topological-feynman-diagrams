# Exact zero of the aligned opposite-cut collision master, including polynomial numerators

For the physical two-star diagonal collision and **positive real detuning** \(T\), scale \(w=Tz\) at fixed trimmed longitudinal parameter \(s\). The linearized bright and dark stars in the scaled plane are positive factors times \(s+z\) and \(1-s-z\). After translating \(u=z+s\), model principal powers therefore have opposite real cuts, \(u\le0\) and \(u\ge1\). This note evaluates the **whole transverse tangent model**, not the actual nonlinear, parameter-dependent wheel.

Let \(f_{\alpha,\beta}(u)=D_\alpha(u)D_\beta(1-u)\) with the fixed principal entire transverse distributions. Their endpoints and cuts are disjoint, and the other factor is smooth near either endpoint, so the local product is unambiguous. If \(\Re(\alpha+\beta)>d+2\), then for every polynomial \(P(u,\bar u)\) of degree at most \(d\) the integral at infinity converges and the local finite parts yield
\[
 \boxed{\displaystyle\int_{\mathbb C} P(u,\bar u)\,
                    f_{\alpha,\beta}(u)\,d^2u=0.}
\]
In particular, at physical \(\alpha=\beta=11/2\) all polynomial tangent-model insertions of degree at most eight have zero complete normal integral, including the possibly singular constant and linear collision jets. This is not a statement that the truncated local chart or the full wheel contributes zero.

## Constant model by the two Ward rays

Initially take \(1<\Re\alpha<2\), \(0<\Re\beta<1\), and \(\Re(\alpha+\beta)>2\); this is a nonempty region. In this range the constant plane integral is already locally integrable at the endpoints. Integrate \(\partial_{\bar u}(\bar u f_{\alpha,\beta})\) with increasing smooth compact cutoffs. Its boundary term at infinity vanishes. On the left ray \(u=-r\), the Ward term of the first factor is \(+\sin(\pi\alpha)r^{-\alpha}\delta(\Im u)\). On the right ray \(u=1+r\), the chain rule gives the second term with sign \(-\sin(\pi\beta)r^{-\beta}\delta(\Im u)\). Multiplication by \(\bar u\) improves the left near-endpoint power and the remaining other factor is positive-real-argument on each ray. With \(S=\alpha+\beta\), the exact identity is therefore
\[
 I_{\alpha,\beta}=
 \sin(\pi\alpha) B(2-\alpha,S-2)
 +\sin(\pi\beta) B(1-\beta,S-2).
\]
The reflection formula makes the first term
\(\pi(1-\alpha)\Gamma(S-2)/[\Gamma(\alpha)\Gamma(\beta)]\), and the second its exact negative. Hence \(I_{\alpha,\beta}=0\). Because products of the two entire local distributions are well-defined at separated endpoints and the infinity tail is uniform on compact parts of \(\Re S>2\), the model integral is holomorphic on that connected domain. The identity continues there, including the physical half-powers.

## Polynomial insertions by exact trace matching

A holomorphic factor \(u^j\) shifts \(D_\alpha\) to \(D_{\alpha-j}\) by the entire family identity. For a mixed monomial \(u^m\bar u^n\), compare the two antiderivatives
\[
 A(u,\bar u)=\frac{u^m\bar u^{n+1}}{n+1},
 \qquad
 B(u,\bar u)=\frac{u^{m+n+1}}{n+1}.
\]
Their traces on the real axis agree, so \(A-B\) vanishes there along with all tangential derivatives. The distribution \(\partial_{\bar u} f_{\alpha,\beta}\) is supported on the two real rays and consists of their finite-part densities and tangential endpoint jets; it has no transverse derivative of the line delta. Therefore \((A-B)\partial_{\bar u} f_{\alpha,\beta}=0\). Integrating \(\partial_{\bar u}((A-B)f_{\alpha,\beta})\) now gives zero for \(\Re S>m+n+2\) by the same infinity cutoff estimate, and \(\partial_{\bar u}(A-B)=u^m\bar u^n\). This proves the mixed-monomial identity directly. The argument retains the line-supported Ward terms; it does not replace them by point-supported terms prematurely.

At degree nine for \(S=11\), the infinity convergence hypothesis is lost; no vanishing is asserted there. For complex detuning phase the physical principal cuts in the scaled plane need not lie along the line through the two endpoints, so the polynomial trace matching above cannot be assumed. Nonlinear moving cuts, matching against the true finite split domain, and boundary strata also remain outside this tangent statement.
