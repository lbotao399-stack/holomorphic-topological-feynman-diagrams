# Comparable-radius exterior: exact angular and ratio quadratures

Retain the two radial orders with \(\max(|u|,|v|)\ge R\) and \(1/8\le \min(|u|,|v|)/\max(|u|,|v|)\le1\). This region is disjoint, up to null boundaries, from both strict eight-to-one outer hierarchies. Write the larger radius as \(1/t\), the smaller as \(\lambda/t\), directions \(n,m\) in radial order, \(\lambda\in[1/8,1]\), and average the marker \(p\) as an independent unit direction. The Cartesian normalization and two sphere measures give \(1/32\), with \(p\) averaging normalized. The stars and radial Jacobian leave \(\lambda^{-3} t\,dt\,d\lambda\) multiplied by their scaled analytic functions, the source, and the scale-independent mixed normal.

## Finite analytic prefix

The two polynomial source-normal numerators are
\[
 z_n z_p(z_n+\lambda z_m)(n_{\rm top}-\lambda m_{\rm top}),\qquad
 \lambda z_m z_p(\lambda z_m+z_n)(\lambda m_{\rm top}-n_{\rm top})
\]
when u and v respectively have the larger radius. The shared denominator from the mixed normal is \(\sqrt{1-2\lambda n\cdot m+\lambda^2}\). Multiply the first numerator by \(\widehat U(t,n)\widehat V(t/\lambda,m)\), and the second by \(\widehat V(t,n)\widehat U(t/\lambda,m)\); the normalized stars are those of the earlier two outer notes. Expand Taylor in \(t\). Each coefficient is a finite polynomial in \(n,m,p\), with Laurent powers of \(\lambda\).

For fixed \(0<\lambda<1\), expand the mixed denominator inverse as \(\sum_{\ell\ge0}\lambda^\ell P_\ell(n\cdot m)\). Orthogonality of spherical harmonics kills each \(\ell\) above the lesser polynomial degree in \(n,m\); this follows by the harmonic decomposition of homogeneous polynomials on \(S^2\), or the addition theorem. Thus the angular projection of each Taylor coefficient has a **finite** Legendre expansion, not an elliptic integral or a separate numerical truncation. This argument takes the sum at fixed \(\lambda<1\); the endpoint has zero \(\lambda\)-measure and the original normal ratio is bounded by one; after the exact angular projection every retained coefficient is a Laurent polynomial bounded up to that endpoint.

The rational implementation expands powers of \(n\cdot m=n_t m_t+(z_n\bar z_m+\bar z_n z_m)/2\). Each monomial sphere moment is zero except equal powers of \(z,\bar z\) and even power \(c\) of top coordinate; the normalized value is \(2^a a!(c-1)!!/(c+2a+1)!!\) for equal power \(a\). The program uses cached pair contractions for each \(\ell\) and independently tests \(n_t^2m_t^2\mapsto 1/9+(4/225)\lambda^2\). After projecting the two radial orders and including \(\lambda^{-3}\), the first Taylor coefficient is exactly
\[
 \frac{64}{675\lambda^2}+\frac{256}{2625\lambda}+
 \frac{128}{7875}-\frac{256}{23625}\lambda-\frac{64}{2625}\lambda^2.
\]
Independent direct spherical quadrature of the leading perimeter expressions and the finite angular kernel agrees at \(\lambda=1/8,1/4,1/2,7/8,0.99\) to \(6.3\cdot10^{-15}\). The \(\lambda\)-integral of this leading coefficient is \(17941/27000+(256/2625)\log8\). Each subsequent projected coefficient is integrated exactly by Laurent powers; a \(1/\lambda\) term gives \(\log8\). The radial integral through \(R^{-1}\) then multiplies coefficient \(k\) by \(1/(32(k+2)R^{k+2})\). Use \(\log8=6\sum_{j\ge0}3^{-(2j+1)}/(2j+1)\), with a geometric remainder, for rational outward endpoints.

## Sharper uniform Cauchy remainder

For either scaled star use analytic inverse radius variable \(w\) with \(|w|\le1/2\). Put \(b=\sqrt{1-2w n\cdot p+w^2}\), \(P=1+w+b\). The two factors \(1-we^{\pm i\arccos(n\cdot p)}\) have modulus at least \(1/2\) and argument at most \(\pi/6\), so \(|b|\ge1/2\) and \(\operatorname{Re}b\ge\sqrt3/4\). Therefore \(|P|>9/10\). The direction row \(B=(Lp)_1 L_0-(Lp)_0L_1\) satisfies \(|Bn|\le2\) by the length of the transverse projection of \(n\times p\); \(|B\cdot e|\le4\). The determinant factors in the rational formulas obey \(|\det(LB,Ln)|,|\det(LB,Lp)|\le4\), \(|\det(Le,Ln)|,|\det(Le,Lp)|\le4\), \(|\det(Le,LB)|\le8\), and \(|\det(Ln,Lp)|\le2\).

In the earlier v-dominant simplified formula, the first angular numerator has modulus at most 24 and the second at most 8, giving \(|\widehat V|\le 24(2)(10/9)^2+4[2(2)^2(10/9)^3+2^3(10/9)^2]<143\). For the u-dominant formulation use its \(S',I'\). In \(S'\) the coefficient bounds of \(Ln,Lp,-LB\) are \(50/3,56/9,1\); in \(I'\) those of \(Ln,Lp,Le\) are \(15,47/10,10/9\), using \(1/(bP)\le20/9\), \(j\le20/9\). Thus the determinant before its \((bP)^{-2}\) factor is bounded by
\[
15(4+112/9)+(47/10)(4+100/3)+(10/9)(8+200/3+224/9);
\]
multiplication by \((20/9)^2\) gives \(|\widehat U|<2650\). These are bounds on analytic functions of complex \(w\), uniform in the real directions.

Use \(|t|\le \lambda/2\) in each two-star product so both scaled variables lie in the stated disks. The source magnitude after scaling is at most 2, and the full normal ratio is independent of \(t\) and bounded by 1. Apply Cauchy’s coefficient bound pointwise; no angular integration below uses separate estimates on that ratio. With Taylor degree \(N\) and \(R>16\), integrate \(t\) and **retain** the \(\lambda\)-dependent Cauchy radius in the bound. The combined two-order error is at most
\[
 \frac{4(2650)(143)}{32 R^2}
 \left(\frac2R\right)^{N+1}
 \frac{8^{N+3}-1}{(N+3)^2(1-16/R)} .
\]
One \(N+3\) is the exact \(t\,dt\) remainder integral, the other from integrating \(\lambda^{-N-4}\). In particular degree 10 at \(R=64\) gives error below \(1.392208\cdot10^{-6}\). This accounts for the entire comparable region for that \(R\), not the rest of the outer region. No global graph sign follows.

## Certified result and coverage accounting

The degree-10 prefix at \(R=64\) is in \([3.2927208159611703,3.2927208159611710]\,10^{-6}\). After adding the analytic tail, the **entire comparable-radius exterior** is in
\[
 [1.9005129,\;4.6849287]\,10^{-6}.
\]
There is no angular or \(\lambda\) cubature error: the angular sum terminates and the \(\lambda\)-integration is exact. The only interval width relevant here is the deliberately conservative analytic radial remainder. The exact generator takes arguments `10 64` and took about 119 seconds on a cold coefficient run. The separate short table verifier uses the exact generated coefficient pairs and just reproduces the rational interval arithmetic. The leading independent check uses only separate angular quadrature, no generator output beyond the explicitly stated Laurent expression.

Together with the disjoint two full polar bands in the strict far hierarchies, the covered outer union lies in \([9.9576599,13.5763643]\,10^{-6}\). The comparable part and those strict hierarchies can meet only on null boundaries at radius ratio 8. The earlier narrower slices are included in the polar bands and are not added. The unretained strips in the strict eight-to-one hierarchies and the entire middle max-radius region remain outside this union; these numbers cannot certify the graph sign.
Cold replay re-derived all eleven exact rational/logarithmic coefficient pairs and matched the separate interval table and all five leading angular checks. Replays: [exact generator](remaining_nonplanar_entry10_comparable.py) (arguments `10 64`), [table verifier](remaining_nonplanar_entry10_comparable_table.py), [leading direct angular check](remaining_nonplanar_entry10_comparable_leading.py).
