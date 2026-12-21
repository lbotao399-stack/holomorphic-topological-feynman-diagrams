# Uniform nonzero source cone and exact cubic discriminant for all-even complete periods

Uses only the joint fully definite source polynomial theorem and the r=1 directed sign of its source-leading degree-seven coefficient. It does not use any moving-cutoff compact cohomology resultant or unknown r-reference period values. All amplitudes have the same independently positive full active-width origin; signs below refer exclusively to the fixed \(Q=-F\) normalization of the joint theorem. In the previous cofinite convention the complete physical amplitude is \(N_r(-1)^{r+1}(2\pi)^r Q/((2r+1)\mathcal D(r))\); the physical parity is not discarded when comparing raw signs, and all nonvanishing statements are unchanged.

## Uniform high-source or small-g cone

Write the exact complete normalized polynomial in the equivalent form
\[
 Q(r,\xi,y)=\sum_{k=0}^7 S_k(r)\,\mathbb E(\xi+yV_r)^k,\qquad
 y=1/g>0.
\]
Here \(V_r\) is the sum of 2r independent unit uniforms, and \(\deg S_k\le7-k\), because only the same n≥s+k−1 sectors occur. The coefficient \(S_7=\ell_7<0\) is a constant, calibrated by the actual fully integrated r=1 source polynomial. This decomposition is an exact extraction from the old master formula, not interpolation of graph values at varying sources.

For integer r≥1 let \(Z=\xi/r+yV_r/r\ge0\). Then \(\mathbb EZ=\xi/r+y\), and for k≤6 the power-mean inequality and Jensen give
\[
 \mathbb EZ^k \le (\mathbb EZ^7)^{k/7}
 \le \mathbb EZ^7\,(\xi/r+y)^{k-7}.
\]
The k=0 case is just Jensen. If \(b_k\) is the sum of the absolute coefficients of \(S_k\), then \(|S_k(r)|\le b_k r^{7-k}\) for r≥1. It follows that
\[
 \frac{Q(r,\xi,y)}{r^7\,\mathbb EZ^7}
 \le \ell_7+\sum_{k=0}^6 b_k(\xi/r+y)^{k-7}.
\]
For example any \(M>1+2\sum b_k/|\ell_7|\) yields a uniform strict negative cone \(\xi/r+1/g\ge M\), for **all** positive integer r. Thus for sufficiently small g (uniform in r) no positive physical source zero is possible. The constant M so defined is finite but not numerically evaluated; no sign of any unknown individual master period is assumed.

## Exact cube-moment limit at fixed r, very small g

For each fixed r, as y→+∞,
\[
 y^{-7}Q(r,yz,y)\longrightarrow\ell_7\,\mathbb E(z+V_r)^7
\]
coefficientwise. Set \(x=z+r\), the centered variable, and \(W=V_r-r\), the sum of 2r independent centered uniforms. Symmetry and the exact centered moments
\[
 \mu_2=r/6,\qquad \mu_4=r(5r-1)/60,\qquad
 \mu_6=5r^3/72-r^2/24+r/126
\]
give \( \mathbb E(z+V_r)^7=x[x^6+21\mu_2x^4+35\mu_4x^2+7\mu_6]\). These three formulas follow from the centered single-uniform cumulants \(1/12,-1/120,1/252\) through order 6 and the usual moment expansion (or by grouping independent factors directly).

The cubic in \(w=x^2\) has exact discriminant
\[
 \operatorname{Disc}\!\left(w^3+\frac{7r}{2}w^2+
            \frac{7r(5r-1)}{12}w+7\mu_6\right)
 = \frac{r^2(14r^2+7r-4)(140r^2+56r+9)}{432}.
\]
It is strictly positive for real r≥1. All cubic coefficients are strictly positive in that range, so all three real roots are distinct and negative. They give six simple nonreal roots of the limiting source polynomial in z, all with real part −r. The remaining simple root is z=−r. Therefore for each fixed physical r and sufficiently large positive y the actual complete source polynomial has exactly one real root, which is negative, and six distinct nonreal roots. This is a statement about asymptotic **source zeros**, not transcendence of the fixed definite graph value. The elementary exact cubic calculation can be replayed by the \(b^2c^2-4c^3-4b^3d-27d^2+18bcd\) formula for a monic cubic \(w^3+bw^2+cw+d\).

## Quantitative algebraic bound on bifurcation locations

At any fixed physical r, the leading \(\xi^7\) coefficient is nonzero constant. Each lower coefficient at power j has degree at most \(7-j\) in y. The discriminant as a function of y therefore has degree at most \(7\cdot6=42\): rescale \(\xi=yz\), divide by \(y^7\), and use the ordinary discriminant scaling by \(y^{42}\). The above simple limiting polynomial in fact makes this discriminant degree exactly 42. The ξ=0 endpoint polynomial has degree exactly 7 in y (leading \(\ell_7\mathbb E V_r^7\ne0\)). Thus at fixed r all changes of positive ξ-root topology as g varies lie among at most 49 distinct positive real exceptional values (usually far fewer). Differentiable simple positive branches can be continued across all intervals excluded by this pair of polynomial vanishing predicates. ξ=0 roots themselves are not counted.

Similarly at fixed positive g, coefficients of \(\xi^j\) have degree at most \(7-j\) in r. If the ordinary discriminant in r is identically zero due to permanent repeated factors, remove identically present \(\xi=0\) factors and take the monic squarefree part of the source polynomial over \(\mathbb R(r)\). The resulting monic factors in fact belong to \(\mathbb R[r][\xi]\) by Gauss's primitive polynomial lemma (the original polynomial is monic after constant leading rescaling). Every root of the original polynomial is O(r) for large positive real r by monic coefficient scaling \(\xi/r\), so each coefficient in a monic factor of degree d, being an elementary symmetric sum of a subset of roots, has degree at most \(d-j\) in r. The monic squarefree part then has discriminant degree≤d(d−1), endpoint degree≤d, and both are nonzero polynomials. This gives at most \(d^2\le49\) exceptional real r along a fixed g slice, even in the permanently repeated case. Outside them, multiplicities remain the tags from the original squarefree factorization. This finite upper bound is not a computation of offending values or eventual root counts.


## Stronger arithmetic refinement: even discriminant, at most 28 positive-source-scale candidates

For each fixed r, put the source centroid variable \(x=\xi+r y\), and \(W=V_r-r\) as above. Then the whole **finite** source polynomial, not just its leading scaling part, is
\[
 \widehat Q(r,x,y)=Q(r,x-r y,y)=\mathbb E\,R_r(x+yW),
 \qquad R_r(q)=\sum_k S_k(r)q^k.
\]
The exact symmetric law \(W\overset{d}{=}-W\) makes \(\widehat Q\) a polynomial in \(y^2\). Translation invariance of the ξ discriminant implies
\(\operatorname{Disc}_\xi Q(r,\xi,y)=\operatorname{Disc}_x\widehat Q(r,x,y)\), hence the discriminant is an **even** polynomial in y. Together with its degree exactly 42, this gives degree exactly 21 in \(y^2\) and no more than 21 distinct positive y collision candidates. The original \(\xi=0\) endpoint polynomial is not centered and still has degree at most (indeed exactly) 7 in y. Therefore the earlier fixed-r upper bound sharpens from 49 to **28 real positive candidate scales** where positive-source topology can change. This is a bound on candidates, not realized physical bifurcations. The separate fixed-g bound in r is unchanged without an additional r symmetry.

The exact limiting discriminant has another simple factorization. If \(G(w)=w^3+bw^2+cw+d\) is the centered cubic above, the limiting monic seven-root polynomial is \(xG(x^2)\). Intra-pair differences \(+\sqrt{w_j}\) versus \(-\sqrt{w_j}\) contribute \(64\prod_j w_j=-64d\); differences to x=0 contribute \(d^2\); the cross-pair terms give \(\operatorname{Disc}(G)^2\). Thus
\[
 \operatorname{Disc}(xG(x^2))=-64d^3\operatorname{Disc}(G)^2 .
\]
In particular the nonzero leading coefficient of \(\Delta_\xi Q\) in y is precisely \(-64\ell_7^{12}d^3\operatorname{Disc}(G)^2\); its \(y^{41}\) coefficient vanishes and in fact all odd-degree coefficients vanish by the exact centered symmetry.

The centroid of the seven algebraic source roots, counted with multiplicity, is exactly \(-r y-S_6(r)/(7\ell_7)\) by Vieta. More precisely, if \(z_j\) is any one of the seven simple roots of \(H_7(z)=\mathbb E(z+V_r)^7\), its corresponding large-y actual root is
\[
 \xi_j(y)=y z_j-\frac{S_6(r)}{7\ell_7}+O(y^{-1}),
\]
the same real constant displacement for every root. This follows directly from \(H'_7=7H_6\) in the simple-root implicit derivative. These formulas describe exact finite polynomial structure and asymptotic source zeros, not arithmetic independence of fixed period values.

An independent exact cleared-integer check evaluated the cubic discriminant identity at the seven distinct integer r values from 0 through 6; both cleared sides have degree at most six. The full seventh-degree centered discriminant follows independently by multiplying derivatives at its seven simple roots: the derivative at zero is d, and the paired derivatives at ±√w_i contribute 4 w_i² G'(w_i)^2.
