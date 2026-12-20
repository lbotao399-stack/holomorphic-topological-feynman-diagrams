# One positive-gap completed triangle gives direct polynomial-numerator reduction

Let \(n=2m+1\), \(q=n/2\). Let \(\alpha\) be a strictly convergent positive-integer projective \(K_5\) residue with \(\sum_e\alpha_e=3n\), all vertex deficits \(d_i=\sum_{j\ne i}\alpha_{ij}-n>0\), and original completed-position weights \(\beta_{ij}=q-\alpha_{ij}\), \(\beta_{i5}=d_i\). Standard scale-gauge comparison and integer Bessel conventions are as in the inverse-unique-triangle proof. Define the integer gap
\[
 \delta_{ij}=\alpha_{ij}-d_i-d_j.
\]

**Theorem.** If some original edge has \(\delta_{ij}\ge0\), the original projective scalar period admits a direct finite Laurent reduction to \(\mathbb Q\pi^5+\mathbb Q\pi^7\). In particular **every strictly convergent positive-deficit period with minimum deficit one at any odd pole** satisfies this criterion. No claim is made about the existence of such an edge for all higher-deficit index tuples.

## Exact triangle adjustment and convergence

Choose an edge \(ij\) with \(k=\delta_{ij}\ge0\). In the completed triangle \(i,j,5\), replace \(\beta_{ij}\) by
\[
 \beta'_{ij}=\beta_{ij}+k=q-d_i-d_j.
\]
It lies in \((0,q)\), since \(\beta_{ij}>0\) and \(d_i,d_j>0\). The other two triangle powers stay \(d_i,d_j\), so the shifted triangle is exactly unique. The *original* triangle is the shifted triangle multiplied by the explicit numerator \(|x_i-x_j|^{2k}\). At distinct triangle points apply inverse star–triangle to the shifted three factors, introducing \(R\) with normalized measure \(d^nR/\pi^q\) and coefficient
\[
 \frac{\Gamma(q-d_i)\Gamma(q-d_j)\Gamma(d_i+d_j)}
 {\Gamma(d_i)\Gamma(d_j)\Gamma(q-d_i-d_j)} .
\]
Choose any complementary original vertex \(u\) as infinity and remaining original vertices \(v,w\) with \(|v-w|=1\). The star weights at the three internal points, in terminal order \((v,w,R)\), are
\[
 S_i=(\beta_{iv},\beta_{iw},q-d_j),\quad
 S_j=(\beta_{jv},\beta_{jw},q-d_i),\quad
 S_5=(d_v,d_w,d_i+d_j).
\]
These are respectively two all-half-integral and one all-integral stars. The sole direct terminal link is \(vw\) of weight \(\beta_{vw}\). The auxiliary star \(S_5\) is fully independent. The first two stars share only the polynomial \(|x_i-x_j|^{2k}\), not a noninteger denominator; all replacements are valid in the original strictly finite positive position integral by Tonelli.

For the two coupled stars, their weight sums are respectively \(n+k-\beta_{iu}\) and \(n+k-\beta_{ju}\), both strictly greater than \(q+k\). The auxiliary sum is \(n-d_u\in(q,n)\). Averaging the perpendicular directions in dimension \(n-2\) expresses the numerator as a polynomial in the six squared distances \(i\)-to-terminal and \(j\)-to-terminal, with Gram-rational coefficients. Its degree in each of the two groups of three squared distances is at most \(k\): the planar cross term is separately affine in each group, and the terms containing \(2\ell\) transverse contractions have squared transverse lengths of degree at most two in either group, each used \(\ell\) times. Thus each shifted star has all individual weights \(<q\) and sum \(>q\). A nonpositive shifted weight can occur at most once; inversion in that terminal replaces it by \(n-\sum\gamma\in(0,q)\), preserving parity and adding only explicit side monomials. No divergent intermediate position moments are invoked.

## Laurent reduction and channels

Each shifted three-point star is the usual exact same-parity three-Bessel finite Laurent kernel. Multiplication by \(S_5\) remains in the finite side/perimeter Laurent space. The angular Gram inverse produces candidate poles at the three noncollision collinearity faces. They cancel in the full conditional moment: at a generic point of each face the terminal centers are uniformly separated, all local star powers are below \(q\), and the bound \(|x_i-x_j|^{2k}\le C(1+|x_i|)^{2k}(1+|x_j|)^{2k}\) controls the tails by the two strict \(>q+k\) inequalities. Thus the rational conditional integral is bounded on an open real patch of each face; after clearing side and perimeter monomials, the numerator is divisible by the full power of each irreducible Gram face factor. This removes the poles also at their intersections. The surviving Laurent monomials are integrated by the established common-cutoff triangle moment routine (the full strict period converges; no separate divergent monomial is assigned an absolute integral).

The two raw half-integral stars each carry \(\pi^{-1/2}\) after their Gamma factors, while the raw integer auxiliary star carries \(\pi^{3/2}\). These statements follow from the \(\pi^{3/2}\) three-Bessel numerator and the half/integer Gamma factors in the original raw-star normalization; shifted terminal inversion preserves the same counts. The inverse-unique factor above contributes \(\pi^{1/2}\), the original ten \(\Gamma(\beta_e)\) factors contribute \(\pi^5\), and angular \(R\) measure plus the original projective \(1/\Gamma(q)\) contribute \(\pi^{-1}\). Hence the common power is \(\pi^5\). The rational triangle quadrature adds at most one extra \(\pi^2\), exactly as in the same-parity direct cases.

## Why all unit-deficit orbits qualify

For every original vertex,
\[
 \sum_{j\ne i}\delta_{ij}
 =\sum_{j\ne i}\alpha_{ij}-4d_i-\sum_{j\ne i}d_j=-2d_i.
\]
For \(d_i=1\), four strictly negative integers would sum to at most \(-4\), which is impossible. Thus some \(\delta_{ij}\ge0\), including a strictly positive one when no original inverse-triangle edge exists. At q19 this directly covers the complete 97,340-label min1 positive stratum (including all 28,585 labels outside the earlier zero-gap inverse rule). This is an exact evaluation formula, not a statement that all 97,340 individual pairs have already been generated. If every edge has negative gap, necessarily every deficit is at least two; writing \(r_{ij}=-\delta_{ij}-1\ge0\) gives the exact residual characterization \(\sum_{j\ne i}r_{ij}=2(d_i-2)\).

The [q19 exact evaluator](k5_q19_positive_gap_completed_triangle.py) supplies fixed inverse and noninverse controls, including the formerly propagated label `1299968274` with minimum positive gap three. It runs the candidate gauges at the chosen minimum gap and checks the exact coefficient pairs.

### Exact q19 coverage of the direct criterion

The equivalent nonnegative edge system for all-negative gaps has row sums `2(d_i−2)`. A [compact independent enumeration](k5_q19_all_negative_gap_compact.py) gives exactly [45 exceptions](k5-q19-all-negative-gap-labels.tsv): 14 at minimum deficit two, 31 at minimum deficit three, and none at minimum deficit one. Thus the direct criterion covers 149,880 of 149,925 strictly convergent positive-deficit canonical periods at q=19/2. The 45 exceptions are already evaluated independently in the complete minimum-deficit-two and minimum-deficit-three tables. This is a count of direct reducibility, not of already tabulated coefficient pairs for the entire pole.
