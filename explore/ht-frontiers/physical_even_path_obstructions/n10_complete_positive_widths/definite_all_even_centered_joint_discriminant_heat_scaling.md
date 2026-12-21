# Centered all-even source polynomial: joint total degree 7 and heat limit of its discriminant

Use the original fully definite all-even source polynomial \(Q=-F\) in the already audited parity convention. All physical active width integrals have already been performed, and the fixed Old core tensors/period coefficients do not depend on r. The following is exact polynomial geometry, distinct from a moving-endpoint cohomology class. It does not assume numerical values of unresolved all-r reference periods.

Let \(Q(r,\xi,y)=\mathbb E\,R_r(\xi+yV_r)\), \(R_r(z)=\sum_{k=0}^7 S_k(r)z^k\), \(\deg_r S_k\le7-k\), constant \(S_7=\ell_7<0\), \(y=1/g>0\), and \(V_r\) the sum of 2r unit uniforms. Put \(x=\xi+ry\), \(Y=y^2\), \(W_r=V_r-r\). Since \(W_r\) is exactly symmetric about zero, define the centered polynomial in three independent coordinates
\[
 \widehat Q(r,x,Y)
 =\sum_{k=0}^7 S_k(r)\sum_{j=0}^{\lfloor k/2\rfloor}
  \binom{k}{2j}x^{k-2j}Y^j\,\mathbb E W_r^{2j}.
\]
At physical coordinates this equals \(Q(r,\xi,y)\) by the shift above.

## Ordinary total degree bound

The exact centered even moment is a rational polynomial in r of degree ≤j, with leading \((2j-1)!!(r/6)^j\). Expand the independent summand labels as set partitions of the 2j factors; any singleton block or other odd-sum block is zero by centering and symmetry, thus there are at most j distinct labels. In the degree-j term all blocks are pairs, number \((2j-1)!!\); label assignment falling factorial \((2r)_{\underline j}\) and single variance 1/12 give the stated coefficient. This proof also covers j=0 by the unit moment and empty pairing convention.

Each displayed centered term has ordinary combined \((r,x,Y)\) degree at most
\[
 (7-k+j)+(k-2j)+j=7 .
\]
This is a sharper statement than the uncentered independent-variable total-degree bound 14, and does not confuse \(Y\) with \(y\). Coefficient of \(x^7\) is the same nonzero constant \(\ell_7\). In particular the discriminant in x, equivalently in original ξ by translation, has total degree at most 42 in \((r,Y)\), by the combined homogeneous rescaling of x,r,Y and the usual seven-root discriminant product.

## Exact leading polynomial via a finite heat transform

Set \(x=r\chi\), \(Y=r\kappa\), and let \(\mathcal R_\infty(\chi)=\sum_{k=0}^7[s^{7-k}]S_k(s)\chi^k\) be the actual finite leading source polynomial (which is the same previously defined leading shifted-source polynomial). Then
\[
 r^{-7}\widehat Q(r,r\chi,r\kappa)
 =\exp\!\left(\tfrac{\kappa}{12}\partial_\chi^2\right)\mathcal R_\infty(\chi)+O(r^{-1}).
\]
This exponential is exactly its finite derivative sum through order 6, not an infinite-convergence or semigroup limit assumption. The coefficient comparison follows directly from the leading centered moments and \((2j-1)!!/(2j)!=1/(2^j j!)\).

The degree-42 leading homogeneous part of the discriminant is nonzero. Indeed the discriminant of the finite heat transform on the right is not identically zero in κ. As κ→+∞, rescale \(\chi=\sqrt{\kappa/6}\,z\) and divide by \((\kappa/6)^{7/2}\). The limiting polynomial is
\[
 \ell_7\,[z^7+21z^5+105z^3+105z].
\]
It has seven simple roots: its factor \(z\) is simple and its cubic in \(z^2\) has all coefficients positive and strict discriminant 211680, hence three distinct negative roots. Thus for some κ its heat transform is simple, proving nonzero highest homogeneous component of \(\operatorname{Disc}_x\widehat Q\) and that its total \((r,Y)\) degree is exactly 42. The leading homogeneous specialization at \((r,Y)=(r,r\kappa)\) is precisely the discriminant of the finite heat transform above. Lower-degree master coefficients still determine realized parameter-space collisions; this is not a graph-specific collision enumeration.

For κ>0 the formal scaling \(x=r\chi,Y=r\kappa\) can correspond to negative physical ξ at fixed centered χ because \(\xi=x-ry=r\chi-r^{3/2}\sqrt\kappa\). It is therefore a structural statement about the discriminant polynomial, not a claim about positive physical-source zeros in that scaling. The preceding per-fixed-r **at most 28 positive candidates** and fixed-g **at most 49** remain the physical-parameter bounds under their own hypotheses.
