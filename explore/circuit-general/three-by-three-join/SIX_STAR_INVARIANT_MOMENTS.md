
# The first two new invariant moments at six independent stars

The [universal-moment reduction](ARBITRARY_STAR_INVARIANT_MOMENTS.md) of the \(N=6\) case needs, in addition to the known \(\mathcal B_{1,0,0}=P_{6,4}\), the two candidates \(\mathcal B_{2,0,0}\) and \(\mathcal B_{1,1,0}\). Both admit exact formulas in the already studied \(n\)-banana analytic family of [Schnetz, hep-th/9912149](https://arxiv.org/pdf/hep-th/9912149), Definition 3, Eq. (6) and Theorem 10, Eq. (21). The following identities do not supply final MZV evaluations for either new number.

## Unlogged six-dilogarithm moment

Let
\[
 d\mu_6=-\tfrac12\frac{F^6}{s^4}\frac{d^2z}{\pi}.
\]
This is **positive**, since \(F=4iD(z)\) and \(s=2i\operatorname{Im}z\). It is exactly the final-plane integral of the product of six unit \(d=4\) triangles \(H_2=F/s\). Each triangle integrates with \(d^4x/\pi^2\), four times the paper's \(f_1\) normalization, and so does the last moving hub. As \(A=|z|^2\), define \(M_j=\int A^j\,d\mu_6=4^7 B_j(1,1,1,1,1,1)\).

The reflection \(z\leftrightarrow1-z\) preserves \(\mu_6\) and swaps \(A,B\); the inversion \(z\leftrightarrow1/z\) pulls back \(\mu_6\) to \(A^2\mu_6\) and sends \(A\mapsto1/A,B\mapsto B/A\). Thus \(\int A^2=\int B^2=\int1=M_0\) and \(\int A=\int B=\int AB=M_1\) in this measure. Since \(s^2=(1-A-B)^2-4AB\), 
\[
 \mathcal B_{2,0,0}=\int s^2\,d\mu_6=3(M_0-2M_1)
 =3\cdot 4^7\,[B_0(1^6)-2B_1(1^6)].
\]
It is strictly negative, since its integrand is \(s^2\) times a nonzero positive density away from the real axis. Both \(\alpha=0,1\) are in the direct range \(-1<\alpha<n-3\) of the cited banana-sum theorem for \(n=6\).

## Log-quadratic four-dilogarithm moment

Let \(d\mu_4=-\tfrac12 F^4 s^{-2}d^2z/\pi\), so \(\int d\mu_4=P_{6,4}\). This measure is invariant under the same Möbius generators, with \((X,Y)\mapsto(Y,X)\) and \((X,Y)\mapsto(-X,Y-X)\), respectively. Hence \(\int X^2=\int Y^2\) and \(2\int XY=\int X^2\). Therefore
\[
 \mathcal B_{1,1,0}
 =\int (X^2-XY+Y^2)\,d\mu_4
 =\frac32\int X^2\,d\mu_4
 =\frac32\,4^5\left[\frac{\partial^2 B_\alpha(1,1,1,1)}{\partial\alpha^2}\right]_{\alpha=0}.
\]
Differentiation is legal on an open interval of \(\alpha\) about zero, by the family convergence estimates (or domination by a nearby positive/negative power of \(A\) times the normalized triangle product). It is strictly positive because \(X^2-XY+Y^2\) is positive definite and the bare density is positive away from the axis. Thus the unknown mixed universal-log moment is a one-parameter second derivative in the known analytic family, not a general three-parameter angular integral.

Neither identity substitutes an unverified rational relation, and no arithmetic form beyond these exact reductions is asserted.

The independent quadrature reproduces the two reductions at the finest test to approximately \(7.4\times10^{-12}\) and \(2.2\times10^{-12}\), respectively. Positivity and the identities above, not the numerical comparisons, establish the results.
