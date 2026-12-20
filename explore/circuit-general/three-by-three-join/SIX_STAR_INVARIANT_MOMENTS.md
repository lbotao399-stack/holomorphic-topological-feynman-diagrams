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

## A compact convergent rational series for the two moments

An independent series uses only the Fourier expansion of the Bloch–Wigner dilogarithm on \(0<r<1\):
\[
 D(re^{i\theta})=\sum_{n\ge1}r^n\sin(n\theta)
       \left(\frac1{n^2}-\frac{\log r}{n}\right).
\]
For even \(m=2a+2\), let \(S=\sum n_i\) and
\[
 A_m(\mathbf n)=
 \sum_{\epsilon_i=\pm1}\left(\prod_i\epsilon_i\right)
     \left|\sum_i\epsilon_i n_i\right|.
\]
The angular integral of \(\prod_i\sin(n_i\theta)/\sin^2\theta\) on \(0,\pi\) is zero for odd \(S\) by reflection. For even \(S\) it is \(-\pi(-1)^{m/2}2^{-m}A_m(\mathbf n)\): expand the sines into exponentials, cancel the constant using \(\sum_\epsilon\prod\epsilon_i=0\), then use \(\int_0^\pi(\cos(k\theta)-1)\sin^{-2}\theta\,d\theta=-\pi|k|\) for even integers \(k\). That identity follows immediately from \(\cos(2j\theta)-1=-2\sin^2(j\theta)\) and the finite geometric-series norm \(\int_0^\pi(\sin(j\theta)/\sin\theta)^2d\theta=\pi j\).

Inversion doubles the integral over \(r<1\). Integrating each term with \(s=-\log r\) gives
\[
 \mathcal B_{a,0,0}=
 -2^{m-1}\!\!\sum_{\substack{n_1,\ldots,n_m\ge1\\ S\equiv0\;(\mathrm{mod}\;2)}}
 A_m(\mathbf n)
 \sum_{J\subseteq\{1,\ldots,m\}}
 \frac{|J|!}{S^{|J|+1}\prod_{i\in J}n_i\prod_{i\notin J}n_i^2}.
\]
The sign and factor come from \(F=4iD,\ s_{\rm plane}=2i r\sin\theta\), the real plane measure on both half-planes, and radial inversion. For \(\mathcal B_{1,1,0}\), use \(m=4\) and replace \(|J|!/S^{|J|+1}\) by \(6(|J|+2)!/S^{|J|+3}\), because the invariant-log integral is \(3/2\) times the \(X^2=4(\log r)^2\) integral.

The sum/integral interchange is absolute: bound all but two sine factors by 1, and by Cauchy–Schwarz the angular integral of the two sine ratios is at most \(\pi\sqrt{n_1n_2}\). Also \(S^{|J|+1}\ge\sqrt{n_1n_2}\prod_{i\in J}n_i\). Every term of the product of the positive Fourier-coefficient magnitudes is therefore bounded after integration by a fixed factorial multiple of \(\prod n_i^{-2}\). The extra \(S^{-2}\) for the second-moment case only helps. This is an exact absolutely convergent rational series and does not presume a reduction of its lattice sums to a particular zeta basis.

Numerical check from independent direct positive-measure Gauss integration at the finest tabulated resolution: \(\mathcal B_{2,0,0}=-705.9753773105792\), versus \(-705.9753773105866\) from \(3(M_0-2M_1)\); \(\mathcal B_{1,1,0}=185.1427106500198\), versus \(185.1427106500176\) from \(\tfrac32\) times the \(X^2\) moment. These direct numerical values are checks, not zeta identifications.

The error of simultaneous cutoff n_i≤N has an explicit loose bound decreasing as N⁻² in the unlogged case or N⁻⁴ in the logged one. In bounding the tail use the union of m choices n_r>N, apply two angular L² sine-ratio bounds at indices other than r, and reserve a power S^t with t=1 (unlogged) or 3 (logged) before distributing the other S powers to the J indices. Then the tail sums are bounded by ζ(3/2)^2 ζ(2)^{m−3}/((1+t)N^{1+t}) for each maximal-index choice; multiply by m times 4^m/2 times the finite binomial/factorial radial sum, and by 6 for the logged case. This bound is only useful for proving quantitative convergence; the quoted low-noise quadrature comparisons are not claimed as rigorous numerical error bars.

[The rational cutoff replay](period_six_star_first_moments_rational_cutoff.py) uses only the Python standard library. It groups permutation-equivalent index tuples and carries out every finite cutoff sum over exact fractions.


## These moments occur in actual scalar graphs

Consider the bare \(K_{3,6}\) graph at its convergent \(q=3\) scalar slice. Order the 18 edges first by hub and then by leaf. The two rows below give the 18 indices in that order and the coefficients after the universal invariant-moment reduction, in the original scalar normalization of the replay.

| Graph indices (blocks of six) | \(\mathcal B_{1,1,0}\) | \(\mathcal B_{2,0,0}\) | \(\mathcal B_{1,0,0}\) |
|:--|--:|--:|--:|
| \(111111\,222222\,222222\) | \(-19/189\) | \(-4/9009\) | \(13567/11340\) |
| \(111112\,222221\,222222\) | \(-5/432\) | \(-1/3861\) | \(7627/90720\) |

The [exact replay](period_six_star_new_moment_coefficient_replay.py) checks induced-subgraph convergence and matches each row in all six anchor orders. The determinant on the first two columns is \(61/2918916\). Thus both new moments are needed to span these two **formal correction coordinates**. This does not establish real-number linear independence; the ordinary residue parts of these two graphs have not been evaluated in this test.

## Faster rational cutoff replay

The [standalone exact implementation](period_six_star_fast_rational_certificate.py) instead cuts on the total frequency \(S\le L\). It prepares Fourier coefficients using shuffles of the words \(01\) and \(1\) and finite harmonic recurrences. In the signed angular sum, exchange the positive and negative frequency groups and restrict their sums to \(A>B\), multiplying by two after the even-power signed sum. A dyadic bisection assigns each pair \(A>B\) to a unique rectangle crossing its first separating midpoint \(M\). On that rectangle \(A-B=(A-M)+(M-B)\), so two ordinary convolutions give the weighted coefficient. The implementation scales by powers of \(\operatorname{lcm}(1,\ldots,L)\), packs each nonnegative input into carry-free digits, and computes each convolution by exact integer multiplication.

For fixed moment order and an \(O(n\log n)\) convolution primitive the dyadic construction uses \(O(L\log^2 L)\) ring operations; this is **not** a bit bound for the growing integer coefficients. For the tail use \(n_i>\lfloor L/m\rfloor\) for at least one index, then apply the same absolute majorant above. Four exact rational digests are pinned in the script. This is a certified evaluation procedure, not a new zeta identity.
