# SU(2) positive cone for the first logged star moment

The signed Fourier coefficients simplify for the four-dilogarithm moment. Define \(\chi_j(\theta)=\sin((j+1)\theta)/\sin\theta\) for nonnegative integral \(j\). Then
\[
 \frac{2}{\pi}\int_0^\pi\frac{\prod_{i=1}^4\sin(n_i\theta)}{\sin^2\theta}\,d\theta
 =\frac{2}{\pi}\int_0^\pi\sin^2\theta\prod_{i=1}^4\chi_{n_i-1}(\theta)\,d\theta
 =M(n_1,n_2,n_3,n_4).
\]
The last number is the multiplicity of the singlet. In elementary terms, \(\chi_j\chi_k=\sum_{\ell=|j-k|,\,\ell\equiv j+k \bmod 2}^{j+k}\chi_\ell\), proved by expanding the finite geometric series in \(e^{i\theta}\); the displayed weighted orthogonality is just sine orthogonality. Thus \(M\) counts common dimension labels \(r\) for the two pairs:
\[
 |n_1-n_2|+1\le r\le n_1+n_2-1,\qquad
 |n_3-n_4|+1\le r\le n_3+n_4-1,
\]
with both \(n_1+n_2+r\) and \(n_3+n_4+r\) odd. In the prior sine Fourier formula this is \(A_4=-8M\) on even total frequency \(S\) (and \(M=0\) on odd totals). Therefore the logged moment is exactly
\[
 \mathcal B_{1,1,0}=384\sum_{n_1,n_2,n_3,n_4\ge1}
 M(n)\sum_{J\subseteq\{1,2,3,4\}}\frac{(|J|+2)!}{S^{|J|+3}}
 \prod_{i\in J}n_i^{-1}\prod_{i\notin J}n_i^{-2},
 \qquad S=\sum_i n_i.
\]
All finite total-frequency cutoffs are rigorous monotone lower bounds.

## A parity-free fivefold cone

For every common \(r\), parametrize the first admissible triangle by
\((n_1,n_2,r)=(a+b+1,a+c+1,b+c+1)\) and the second by
\((n_3,n_4,r)=(d+e+1,d+f+1,e+f+1)\), all six parameters nonnegative integers. The triangle bounds and parity ensure the parameterization is bijective (invert by the half-sums). Since \(b+c=e+f\), split by the sign of \(b-e\). The term is symmetric under exchange \(n_1\leftrightarrow n_2,n_3\leftrightarrow n_4\) after summing all \(J\), so it suffices to use \((b,e,c,f)=(j+k,j,h,h+k)\) with \(j,h,k\ge0\) and multiplicity \(2-\mathbf1_{k=0}\). Thus all \(a,d,j,h,k\) are unrestricted nonnegative integers and
\[
 (n_1,n_2,n_3,n_4)=(a+j+k+1,\ a+h+1,\ d+j+1,\ d+h+k+1),\qquad
 S=2(a+d+j+h+k+2).
\]
This gives an alternative exact positive semi-linear sum without an explicit parity selector. Its generating rational factor, after using \(t\) for \(S/2\), is
\[
 \sum_{a,d,j,h,k\ge0}(2-\mathbf1_{k=0})\,t^{S/2-1}\prod_{i=1}^4 x_i^{n_i-1}
 =\frac{t(1+x_1x_4t)}
 {(1-x_1x_4t)(1-x_1x_2t)(1-x_3x_4t)(1-x_1x_3t)(1-x_2x_4t)}.
\]
Consequently the moment is a sum over the 16 subsets \(J\) of bounded-cube rational/logarithmic integrals: multiply the right side by \((-\log t)^{|J|+2}\prod_{i\notin J}(-\log x_i)\), integrate all five variables over \([0,1]\), and multiply each integral by \(384/2^{|J|+3}\). Each integrand is nonnegative in the interior, so the exchanges use Tonelli. The total count of logarithms here is six in every subset. This is an explicit homogeneous *input*, not a proof of a pure MZV weight or a final MZV expansion.

## A rigorous one-sided tail with a stronger exponent

For any cutoff \(S\le L\), set \(N=\lfloor L/4\rfloor\ge6\). An omitted nonzero coefficient has a largest \(n_r>N\), and another entry \(n_s\ge n_r/3\): the singlet condition implies \(n_r\le\sum_{i\ne r}n_i-2\). The multiplicity is bounded by the smallest of all four dimensions (it counts the labels from either pair), hence by \(\sqrt{n_i n_j}\) for the two unused dimensions. For any \(J\), \(S^{|J|}\ge\prod_{\nu\in J}n_\nu\) and \(S^3\ge n_r^3\). Thus after summation over the 12 possible ordered choices \(r,s\), the two unused indices contribute at most \(\zeta(3/2)^2<9\), while \(\sum_{n_s\ge n_r/3}n_s^{-2}\le6/n_r\) for \(n_r\ge6\). Finally \(\sum_{n_r>N}n_r^{-6}\le1/(5N^5)\). The omitted tail is nonnegative and at most
\[
 \frac{384\cdot12\cdot9\cdot6}{5N^5}\sum_{\ell=0}^{4}\binom4\ell(\ell+2)!.
\]
This upgrades the old two-sided \(O(L^{-4})\) bound to a one-sided \(O(L^{-5})\) certificate. It does not use a floating fit or an irrationality conjecture.


The [exact rational replay](period_six_star_logged_positive_cone_replay.py) compares the two counts for L=4 through 18 and matches the independent convolution digest at L=12.
