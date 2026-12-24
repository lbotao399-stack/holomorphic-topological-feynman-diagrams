# Exact rational far polynomial and correction constant for the physical DN source

The complete signed physical far reduction and dominated limit are those of MIXED_EAR_DN_REFLECTED_FAR_COEFFICIENT.md. This note replaces angular and radial interval evaluation of the limiting source polynomial by exact identities. The orientation is unchanged: \(b=-a\), where \(a\) is the signed physical source, so positive \(b\) is the reflected side. The correction \(K\) is the same scalar in MIXED_EAR_DN_REFLECTED_FAR_FIRST_CORRECTION.md.

For a fixed compact smooth positive derivative profile with positive-ray mass \(M\),
\[
\boxed{\displaystyle
\lim_{w\to\infty} w^2xF_H(w;-b)=
\frac{M}{7741440}
\left(56704-96256b+6432b^2-24064b^3-551b^4\right).}
\]
In the previous convention this is \(5M J(b)/(48\pi)\). In particular \(J/\pi\) is a rational quartic, not an even polynomial in \(b\) or \(a\). The first correction K is exactly \(719/34650\) (the former independently directed interval enclosed this number).

## Exact angular reduction

Write \(d\mu_{\rm arc}=d\theta/[\pi\sqrt{\theta(1-\theta)}]\), \(x=\theta-1/2\), and \(K_y(\theta)=(1-\theta)/(1-\theta+y^2\theta)\). Define \(m_j(y)=\int\theta^j K_y(\theta)d\mu_{\rm arc}\). Directly \(\int [1-(1-y^2)\theta]^{-1}d\mu_{\rm arc}=1/y\) for \(y>0\): substituting \(\theta=t^2/(1+t^2)\) reduces it to the elementary half-line Cauchy integral. This implies \(m_0=1/(1+y)\) and extends continuously to \(y=0,1\). More generally
\[
(1-y^2)m_{j+1}=m_j-\frac{\binom{2j}{j}}{4^j}+\frac{\binom{2j+2}{j+1}}{4^{j+1}}.
\]
The first five numerators over \((1+y)^{j+1}\) are
\[
1,\quad \tfrac12,\quad (y+3)/8,\quad
(y^2+4y+5)/16,\quad(5y^3+25y^2+47y+35)/128.
\]
Inserting these five moments in the exact angular source
\[
(1-y^2)(1+bx)^4
-b y^2\sum_{k=0}^3(1+bx)^k(1+b/2)^{3-k}
\]
gives, from degree zero through four after arcsine angular averaging with \(K_y\), respectively
\[
1-y,\quad -2y,\quad \tfrac34(1-2y),\quad -y/2,\quad (3-8y)/128.
\]
The executable replay verifies the recurrence and each coefficient after clearing the common \((1+y)^5\) denominator, rather than relying on a numerical angular or polynomial fit.

## Exact native pin moments

Define \(\mu_k=\pi\int_0^1 2y^{k+1}(1-y^2)^3\mathcal D(y)dy\), and put \(z=\sqrt X\) in the physical pin marginal. The latter weight is exactly \(\frac{24}{5}z(1-z^2)^2(1+z^2)dz\). Write \(r=yz\) and
\[
D(r)=1-\frac{1+(69/64)r+(15/32)r^2+(5/64)r^3}{(1+r)^6}.
\]
Each monomial term in the product of the two weights is reduced by the triangular identity
\[
\int_0^1\!\!\int_0^1 y^n z^m D(yz)\,dz\,dy
=
\begin{cases}
\int_0^1 \dfrac{r^m-r^n}{n-m}D(r)\,dr,&n\ne m,\\
-\int_0^1 r^m\log r\,D(r)\,dr,&n=m .
\end{cases}
\]
This comes by changing variables at fixed \(y\), then integrating \(r\le y\le1\); all monomials are integrable and only finitely many terms are exchanged. Expanding the two short weights and substituting \(r=q-1\) in the numerators reduces the integrals to \(\int_0^1(1+r)^jdr\) and \(\int_0^1(1+r)^j\log r\,dr\), for integer \(j\). For \(j\ge0\) expand the polynomial and use \(\int r^\ell\log r=-1/(\ell+1)^2\). For \(j=-n\), \(n\ge2\), use the integration-by-parts identity
\[
\int_0^1 (1+r)^{-n}\log r\,dr
=-\frac1{n-1}\sum_{\ell=1}^{n-1}\int_0^1(1+r)^{-\ell}\,dr.
\]
The integration-at-\(r=0\) boundary term vanishes because \([1-(1+r)^{1-n}]\log r\to0\). The replay checks that no \((1+r)^{-1}\) coefficient remains in a log-weighted integrand, so there is no \(\pi^2\) integral in this evaluation, and that the remaining symbolically tracked \(\log2\) coefficient cancels. The exact results are
\[
\frac{\mu_0}{\pi}=\frac{13}{100},\qquad
\frac{\mu_1}{\pi}=\frac{94}{1575},\qquad
\frac{\mu_3}{\pi}=\frac1{55}.
\]
Now
\[
J(b)=\mu_0(1+3b^2/4+3b^4/128)
-\mu_1(1+2b+3b^2/2+b^3/2+b^4/16),\qquad
K=\frac{\mu_1-\mu_3}{2\pi}.
\]
These identities give both boxed leading law and the exact correction constant. In particular the \(1/w\) shift of the actual reflected threshold from its limiting algebraic root is a rational function of that root times the normalized physical moment \(M_1/M\); the two \(\pi\) factors in the earlier formula cancel.

## Source bracket and monotonicity without interval panels

The derivative of the integer polynomial is
\[
-4(24064-3216b+18048b^2+551b^3).
\]
For \(0\le b\le2\) its bracket is at least \(24064-2(3216)>0\), hence strict decrease throughout the physical reflected interval. At \(b=281/500\), \(J/\pi=310720350983/800000000000000>0\), whereas at \(b=567/1000\), \(J/\pi=-248771959425671/806400000000000000<0\). Thus the limiting threshold is the unique simple root in that bracket of the explicit displayed quartic. No directed quadrature is needed for the far-source bracket or its monotonicity. The independent near-origin *equality-source* bound \(b_{\rm eq}>.568\) continues to use its own signed physical replay; this compares two distinct source tests and is not a global observation-root claim.

Run `node MIXED_EAR_DN_CLOSED_FAR_SOURCE_AND_CORRECTION_REPLAY.js`. It uses only exact BigInt rational arithmetic, including the angular identities, pin reductions, cancellation of special-function terms, rational values, and the signs. The earlier far-source panel and correction scalar checkers are optional, independent numerical/directed cross-checks, not prerequisites for these algebraic results.

Independent exact cold replay verified each angular polynomial coefficient, all native pin moments, K=719/34650, and the reflected quartic signs. A separate fresh directed run verified the same slope and bracket, and the distinct equality-source sign at .568. The far result is signed: b=−a; it does not imply evenness in a and does not alter the prior nonnegative-a far-positivity theorem. For actual finite-width threshold and matched correction see [the threshold proof](MIXED_EAR_DN_REFLECTED_ACTUAL_FAR_SOURCE.md) and [the first correction](MIXED_EAR_DN_REFLECTED_FAR_FIRST_CORRECTION.md). No global observation-root count follows.
