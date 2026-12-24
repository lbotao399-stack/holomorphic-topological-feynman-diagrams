# Strong integrated marginal: exact third coefficient and cancellation of its Catalan channel
For the normalized phase-stripped projected H2 wheel,
\[
 \int_0^\infty H(a,b)\,da=C b^{-2}+C_1 b^{-5/2}+ C_2 b^{-3}+o(b^{-3}),
 \qquad C_2=\pi^2\left[-\frac{257185088}{468242775}+\frac{24736384}{31216185}\log2\right]>0 .
\]
No \(b^{-3}\log b\) term occurs. The whole reflected strong tail receives a term \(C_2 B^{-2}\) in addition to \(2C/B+(4/3)C_1 B^{-3/2}\); the overlap is \(O(B^{-3})\) by the [uniform three-front crossover](ht-contact-H2-wheel-complete-split-both-large-three-front-uniform-crossover-2026-12-21.md). The sign of \(C_2\) is independently established by a directed Beta-series bracket. This is not the sign or arithmetic of the entire outer integral.

## Third coefficient extraction and uniform survivor domination
At fixed a the exact y split has shifted weights \(y+\eta/b,1-y+\eta'/b\), with \(0\le\eta,\eta'\le1\). The nominal bulk \(b\) exponent is \(E=7-k-m_y-n_y\); all inverse powers U,V are half integers. Thus the bulk power ladder is integral in \(1/b\), and endpoint ladders half integer: no equality/log term arises. On each half write the smooth companion as its endpoint constant plus y times a smooth function, retaining its Taylor variation in the companion shift. A bulk exponent \(-1/2\) has exact square-root subtraction as before. After that subtraction its derivative at order \(1/b\) is the ordinary finite-part derivative: on the constant the omitted infinite beta tail supplies the finite part, and on the y-remainder the derivative is integrable. A true order-\(b^{5/2}\) layer with exponent \(-3/2\) likewise leaves a finite-part constant after subtracting its exact singular beta; the y-remainder now gives an ordinary integrable \(y^{-1/2}\) term. A true order-\(b^{5/2}\) layer with exponent ≤\(-5/2\) has a finite first moment, so its first normalized error is \(O(1/b)\) and it gives no \(b^2\) coefficient. The finite-part Beta is the ordinary analytic continuation from the regular Beta identity, equivalently obtained by subtracting the integrand's endpoint Taylor powers before integration. Half-integer endpoint exponents preclude a log.

The bulk source at this order is exactly: nominal E=2 with \(B(A,B)\), \(A=m_x+m_z-9/2,B=n_x+n_z-9/2\); and nominal E=3 with derivative \(-U\eta B(A-1,B)-V\eta'B(A,B-1)\) plus the angular/physical-prefactor derivative. Relative to the leading physical coefficient, the latter multiplier at \(\alpha=a/(1+a),\beta=1-\alpha\) is
\[
 (k+l-9/2)\alpha-(k+3/2)+\frac{(3/2+k)(3/2+l)}{15/2}\beta.
\]
It uses both the physical prefactor and exact Schur angular Euler weight. The signed source audit finds 1359 nonzero and 144 zero nominal E=2 Beta rows, and all 816 leading rows. All regular derivatives retain the same unsigned x,z weights because the shifts are ≤1. Leading b³ rows have uniform \(O(b^2)\) residual after subtracting their square-root shift: the companion derivatives and omitted beta tails preserve the previous serial power bounds. True b^{5/2} rows have uniform \(O(b^2)\) residual by the same shifted beta tail estimates; all other rows have maximal b power ≤2. The common survivor weight \(K\max(1,a^3)\) therefore gives the previous integrable physical envelope (bounded by \(Ka\) or \(Ka^{-2}\)) and justifies the subtracted coefficient interchange.

## Independent rational sign and exact scalar integration
Set \(X=\alpha x,Z=\beta z,Y=\alpha-X,W=\beta-Z\). After the y-Beta contributes a factor \(\pi\), the global coefficient is a simplex integral with prefactor \(\pi/8\) and denominator \((X+Z)^{21/2}(Y+W)^{21/2}(Z+W)^2\). Exact polynomial division factors out \((X+Z)^7(Y+W)^7\); the reduced degree-12 numerator has 193 monomials, each with Z,W total power ≥4 and both pair-total degrees ≥3. The reduced integral is absolutely convergent even before signing. An independent source-cached sign replay expands \((Z+W)^{-2}=\sum(n+1)(X+Y)^n\), retains 12 terms, and bounds the tail by removing two monomial factors in Z,W and choosing a convergent separated Beta. It gives the positive interval for \(C_2/\pi^2\)
\[
 [4240191378860772211/2438365549184157745152000,\ 34026799993382059597/2438365549184157745152000].
\]

For closure put \(u=X+Z,t=Z/u,w=W\), then \(h=u+w,\xi=u/h\). At fixed \(\xi\), the t integral is a polynomial over \((1-\xi+\xi t)^2\) and yields a rational part and a logarithm. For the h integral use \(h=\sin^2\phi/\xi\), then \(\tan\phi\); the half-integer powers yield an even rational primitive plus arctangent. Next \(\sqrt{1-\xi}=\cos\theta\), \(x=\tan(\theta/2)\) give rational coefficient functions multiplying \(1,L,A,LA\), with \(L=\log[(1-x^2)/(1+x^2)]\) and \(A=\arctan x\). Use a common lower cutoff. The LA rational coefficient has no simple residues and is a rational derivative. After integration by parts, reduce the residual L and A coefficients similarly, choosing rational primitives vanishing at 1. At zero the products have no finite constant by parity (any added constant times L vanishes at zero). The remaining rational primitive's finite constant is zero. The surviving simple terms are
\[
 -\frac{1028740352}{468242775}\frac{1}{1+x^2},\quad
 -\frac{49472768}{31216185}\frac{L}{1+x^2},\quad
 \frac{49472768}{31216185}\left(\frac{A}{x}-\frac{2xA}{1+x^2}\right).
\]
The last combination cancels Catalan's constant \(G\) exactly: the integrals of \(A/x\) and \(xA/(1+x^2)\) are \(G\) and \(G/2-(\pi/8)\log2\), respectively, before applying the factor \(-2\). Also \(\int_0^1 L\,dx/(1+x^2)=-(\pi/4)\log2\). These identities follow directly by \(x=\tan\phi\) and the sine/cosine double-angle integral. Thus no Catalan or odd-zeta independence assertion is involved.

Full source-regenerating replay: ht-contact-H2-wheel-integrated-strong-tail-third-coefficient-closed-2026-12-21-replay.py. The standalone checker verifies the Hermite identities by differentiation and the sign by a directed enclosure.
