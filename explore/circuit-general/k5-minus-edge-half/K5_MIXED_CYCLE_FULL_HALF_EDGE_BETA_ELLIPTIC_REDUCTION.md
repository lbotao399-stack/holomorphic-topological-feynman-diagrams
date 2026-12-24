# Exact elimination of the remaining half-power beta/log average

The [full \(S^3\) transverse triangle factorization](K5_MIXED_CYCLE_FULL_TRANSVERSE_ANGLE_FACTORIZATION.md) left a single beta average on the doubled-weight-one edge. Rapidity substitution and one integration by parts eliminate its logarithm **exactly**, reducing it to a complete classical elliptic integral, or elementary functions on degenerate strata. This applies to the full original spherical mixed norm, with no chord approximation or truncated angular modes. It is not a numerical estimate of the remaining planar integral.

Use \(A,B\) for the half-power edge's planar parameters, \(A\ge B\ge0,\ A+B\le1\), and let \(L=\lambda_1\lambda_2\in[0,1]\) be the product of the two other edge resolvent parameters. The remaining factor is
\[
 \mathcal E(A,B,L)=\frac1\pi\int_0^1
 \frac{2}{H(t)}\frac{-\log(1-L\lambda(t))}{L\lambda(t)}
 \frac{dt}{\sqrt{t(1-t)}},
\]
with \(q=1-tA,\ C=tB,\ H=q+\sqrt{q^2-C^2},\ \lambda=C/H\), and the quotient continuously one at zero. The full conditional transverse average is \(4\mathcal E/(H_1H_2)\).

## Integration by parts on the rapidity curve

For \(B>0\) let \(c=1-A\), \(\lambda_* = B/(c+\sqrt{c^2-B^2})\), and change variables to \(\lambda\). Then
\[
 t=\frac{2\lambda}{B(1+\lambda^2)+2A\lambda},\qquad
 Q(\lambda)=B(1+\lambda^2)-2c\lambda,\qquad y^2=\lambda Q(\lambda).
\]
The exact beta/resolvent Jacobian simplifies to
\[
 \mathcal E=\frac{\sqrt2}{\pi L}
 \int_0^{\lambda_*}\frac{1-\lambda^2}{\lambda y}[-\log(1-L\lambda)]\,d\lambda.
\]
The differential multiplying the logarithm is **exact**:
\[
 d(y/\lambda)=\frac{B(\lambda^2-1)}{2\lambda y}\,d\lambda .
\]
Integrating by parts therefore removes the logarithm without any remaining elliptic iterated integral:
\[
 \boxed{\ \mathcal E=\frac{2\sqrt2}{\pi B}
           \int_0^{\lambda_*}\frac{y\,d\lambda}{\lambda(1-L\lambda)}.\ }
\]
At zero, the discarded term vanishes as \(O(\sqrt{\lambda})\). At \(\lambda_*\) it vanishes because \(y=0\); even when \(L=\lambda_*=1\), \(y=O(1-\lambda)\) and the product with the log still vanishes. \(L=0\) is obtained by replacing the log divided by \(L\) with its limit \(\lambda\). All terms in this final integral are positive.

## Stable real form and exact endpoint controls

Factor \(Q=B(1-\lambda/\lambda_*)(1-\lambda_*\lambda)\), set \(m=\lambda_*^2\), \(n=L\lambda_*\), and change to \(\lambda=\lambda_* v^2\). Then
\[
 \mathcal E=\frac4\pi\sqrt{\frac{2}{c+\sqrt{c^2-B^2}}}\ J(m,n),\qquad
 J=\int_0^1\frac{\sqrt{(1-v^2)(1-mv^2)}}{1-nv^2}\,dv .
\]
This expression has no \(1/B\) division. At \(B=0,c>0\) it gives \(m=n=0,\ J=\pi/4\), hence \(\mathcal E=c^{-1/2}\) as expected. The case \(c=B=0\) is a planar-coincidence boundary set; the positive formulas apply almost everywhere and retain the full rim contribution on integration.

For generic \(0<n<1\) the substitution \(v=\sin\phi\) and
\[
 \frac{(1-u)(1-mu)}{1-nu}=a u+b_0+\frac{1-b_0}{1-nu},
 \quad a=-m/n,\quad b_0=[n(1+m)-m]/n^2
\]
give
\(J=a(K(m)-E(m))/m+b_0K(m)+(1-b_0)\Pi(n,m)\).
Thus only the complete classical elliptic integrals \(K,E,\Pi\) remain. The positive integral should be preferred when this explicit combination suffers cancellation near \(n=0\). For \(n=0,m>0\), direct beta integration by parts gives \(J=[(m-1)K(m)+(1+m)E(m)]/(3m)\); the \(m=0\) limit is \(\pi/4\). For \(m=1\),
\[
 J(1,n)=\frac1n+\left(1-\frac1n\right)\frac{\operatorname{arctanh}\sqrt n}{\sqrt n}
 \quad(0<n<1),
\]
with exact limits \(2/3\) at \(n=0\) and \(1\) at \(n=1\). In particular \(A=3/4,B=1/4,L=1\) gives the exact \(\mathcal E=8\sqrt2/\pi\) although the original beta integrand has an endpoint logarithm. (The reciprocal endpoint approach has only a slow floating midpoint convergence in the unreduced representation.)

## Uniform enclosure even at collision

The physical domain has \(0\le n\le\sqrt m\le1\). The \(v\)-integrand above is bounded between \(1-v^2\) and one by positivity and arithmetic/geometric comparison. It is also nonincreasing: for \(x=v^2\), the log derivative in \(v\) has sign controlled by \(2n/(1-nx)-1/(1-x)-m/(1-mx)\le0\). This follows from convexity and monotonicity of \(k\mapsto k/(1-kx)\) and \(n\le (1+m)/2\). Thus uniform left/right Riemann sums with \(M\) bins enclose \(J\) with absolute width at most \(1/M\), including at \(m=n=1\), and with relative width at most \(3/(2M)\) because \(J\ge2/3\). Exact endpoint extensions are zero at \(v=1\) if \(n<1\), and one in the \(m=n=1\) stratum.

This removes the last transverse beta integration on the original full angular kernel in the analytic sense of a classical elliptic evaluation. The remaining six planar variables still carry the fixed-anchor site measures. In particular the numerical full bracket is unchanged; no bound was improved by assuming this remaining planar integration elementary.
