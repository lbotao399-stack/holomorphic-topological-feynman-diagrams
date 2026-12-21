# Physical angular-limit source kills the interior coincident-star logarithm on T=0

For the exact projected H=2 wheel source, take the positive-real \(T\to0\) limit of the angular factors **before** attempting the real split integration. Keep a fixed \(a\ne0,-1\), \(b=(T-a)/(1+a)\). Then the only surviving angular channel is \(k=l=0\), with \(J_{00}(0)=2\pi/1287\). The exact compact source numerator in that channel, evaluated at \(b=-a/(1+a)\), vanishes to transverse order **at least ten** along the entire split diagonal, as a polynomial identity in \(a\) after clearing \(1+a\). The denominator-only logarithm established for coincident stars is therefore absent from this physical angular-limit density in the split interior at nonreal shape.

## Angular limit

The exact coefficient has positive Euler form
\[
 J_{kl}=\beta_k\beta_l (T/(1+b))^k (T/(1+a))^l
 {}_2F_1(k+3/2,l+3/2;15/2;1/(1+T)).
\]
The elementary shifted endpoint analysis gives decay \(O(T^{\min(k+l,9/2)})\) for all \(k+l>0\), with the remaining shape denominators nonzero. At \(k=l=0\), the value of the convergent Euler integral at \(T=0^+\) is
\[
 \Gamma(3/2)^2\Gamma(9/2)/\Gamma(15/2)=2\pi/1287.
\]
This is a channelwise limiting statement, not interchange with the singular split integral.

## Exact degree-eight and degree-nine cancellation, universally in a

At \(T=0\), use \(X=(s+\xi,s+\eta,s)\) and set
\[
 w=(ab+a)\xi+(ab+b)\eta=\frac{a}{1+a}\xi-a\eta,
 \qquad R=ab\,\xi\eta=-\frac{a^2}{1+a}\xi\eta .
\]
Then \(U=s w+R\), \(V=-(1-s)w+R\). The original source reconstruction, exact star divisions, and grouping give exactly 718 nonzero compact bins in the \(k=l=0\) channel before the remaining positive star powers are expanded. In each bin, if \(i,j,k\) and \(l,m,n\) are the outgoing/incoming effective coordinate exponents and \(p,q\) the remaining \(U,V\) powers, then
\[
 p+q=8,\qquad i+j+k+p=10,\qquad l+m+n+q=10.
\]
So the normal expansion starts at order eight, with common factor \(s^{10}(1-s)^{10}w^8\). Its coefficient is the exact signed sum of \(c\,(-1)^q a^{i+l}b^{j+m}\). The order-nine correction comes only from once replacing a linear star by \(R\), or differentiating an individual coordinate power once. In the coefficient of \(s^9(1-s)^{10}w^7\), the remaining quadratic is the weighted sum of \(pR+w(i\xi+j\eta)\); in the coefficient of \(s^{10}(1-s)^9w^7\), it is the weighted sum of \(-qR-w(l\xi+m\eta)\). In both sums the same multiplier \(c\,(-1)^q a^{i+l}b^{j+m}\) is retained for every source bin.

After \(b=-a/(1+a)\), multiply by \((1+a)^6\) for the source sums and by \((1+a)^2\) for the two normal quadratics. The resulting order-eight polynomial and the three coefficients of each of the two order-nine quadratics vanish **identically** over \(\mathbb{Z}[a]\). The standalone exact source-reconstructing replay hard-asserts all seven polynomial identities and completed EXIT0. This is stronger than the initial checks at fixed \(a=i\) and several longitudinal points.

## Consequence and limit of scope

At a nonreal \(T=0\) shape, the two star zeros lie on the split diagonal and the real normal coordinate \(w\) has rank two there. On any trimmed longitudinal interval \(s\in[\delta,1-\delta]\), the two star moduli are each comparable to \(|w|\) near zero. The actual angular-limit density is therefore \(O(|w|^{10-11})=O(|w|^{-1})\) after the exact signed source cancellation. This is absolutely integrable in the two real normal variables and yields no local diagonal cutoff logarithm. In contrast, the denominator-only moving-cut model has a verified nonzero ninth radial coefficient.

No conclusion is made about boundary corners, real rank-one shapes, the full parameter-dependent contour, or the interchange of \(T\to0\) with a renormalized split integral. In particular, nonzero coincident-star detuning layers may still require analysis even though the source evaluated exactly at the angular endpoint cancels its own interior diagonal divergence.
