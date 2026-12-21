# Exact uniform-cube source operator recurrence for fully definite all-even periods

Let \(Q_r(\xi,y)=Q(r,\xi,y)=-F(r,\xi,y)\) denote the audited normalized **complete signed** period for the repeated physical 2r-path family; this normalization retains all source zeros and the raw physical prefactor carries the separately known parity. Use \(y=1/g>0\) between separately fixed-source complete integrals. From the established joint source polynomial/old-master theorem,
\[
 Q_r(\xi,y)=\mathbb E R_r(\xi+y V_r),\qquad
 R_r(\xi)=\sum_{k=0}^7 S_k(r)\xi^k,\quad \deg S_k\le7-k,
\]
with \(V_r\) the sum of 2r independent unit uniforms. This is a fully definite scalar result; it is not the compact-moving-curve resultant.

Write \(D=\partial_\xi\) acting on polynomials of degree≤7. The two-uniform source averaging operator is exactly
\[
 A_y=\left(\frac{e^{yD}-1}{yD}\right)^2,\qquad Q_r=A_y^r R_r.
\]
The apparent denominator is a notation for the Taylor polynomial through derivative degree 7, with constant term 1. Equivalently \(A_y f=\int_0^1\int_0^1 f(\xi+y(u+v))du\,dv\); Taylor makes all coefficients rational in y. It is unit upper triangular with respect to the monomial degree and hence invertible; the inverse \(A_y^{-r}=(yD/(e^{yD}-1))^{2r}\) is the corresponding finite Bernoulli-series polynomial. There are no convergence/analytic continuation issues in these finite identities.

If \(E\) sends r to r+1 and \(\Delta=E-1\), then for every k=0,…,7 and m≥0,
\[
 (E-A_y)^m\,D^kQ_r=A_y^{r+m}\,\Delta^m D^kR_r .
\]
Indeed \(E\) commutes with the constant operator \(A_y\) and \(D\), and the m=1 identity proves all powers by induction. Since \(\deg_r D^kR_r\le7-k\), the exact finite r/source recurrence is
\[
 (E-A_y)^{8-k}\,D^k Q_r=0\qquad(k=0,\ldots,7).
\]
For y=0 in the polynomial extension it reduces to ordinary finite differences. This is a practical consistency test or extension formula for actual signed definite integrals and not a Feynman-integrand or pointwise saddle approximation.

## Triangular sampling: 36 signed scalar values suffice

At one fixed allowed y>0, the complete \(Q(r,\xi,y')\) for every r,\(\xi,y'\) is determined by 36 exact sample values of the complete scalar signed period, in the following triangular layout. At r=j (j=1,…,8), obtain \(9-j\) samples at distinct chosen positive physical ξ values. Then reconstruct the entire source polynomial of that row as follows.

Assume rows 1,…,j−1 have already been reconstructed, including \(R_r=A_y^{-r}Q_r\). For every degree k≥9−j the coefficient \(S_k(r)\) has r-degree ≤7−k≤j−2, hence is determined at r=j by those earlier R rows. Applying the triangular \(A_y^j\) determines the same high-degree coefficients of \(Q_j\), since an averaging shift cannot increase degree. Subtract their known contribution from the new sample values: the residual has degree≤8−j and is determined by the \(9-j\) distinct ξ evaluations. Applying \(A_y^{-j}\) gives the new pure row \(R_j\). Induct, starting at r=1 with eight source samples and no previously known coefficient. The count is \(8+7+\cdots+1=36\). Then each \(S_k(r)\) is determined from its known finite row samples by polynomial interpolation in r; applying \(A_{y'}^r\) gives every source y'. This is an exact identifiability proof, not a claim about how many interval samples suffice at inadequate precision or that 36 is minimal under any further graph constraints.

One may use normalized source \(t=\xi/M\) and \(\eta=y/M\) for conditioning. For the ordinary coefficient ℓ1 norm on polynomials in t, positive binomial expansion on each column gives
\[
 \|A_\eta-I\|_1 \le (1+2|\eta|)^7-1.
\]
When this is <1 the inverse series has norm bound \(\|A_\eta^{-r}\|_1\le(1-\|A_\eta-I\|_1)^{-r}\). Thus using, for example, t=ξ/1000 and y=1 keeps the cube deshift modest for the first eight r rows. This does not by itself control the separate interpolation condition number or make the missing signed reference periods known.
