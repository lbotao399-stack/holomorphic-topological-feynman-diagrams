# Comparable-conductance sectors: low-rank whitened scale kernels and exact enclosures

For two branch impedances that are comparable to a common reference, this removes even the logarithmic dependence on their absolute condition numbers. The result applies on finite nontrivial sector boxes, including highly anisotropic shapes whose impedances are nearly co-degenerate. For widely separated projective impedances, use the previously certified fixed-hotspot or direct conic method. This does not evaluate the signed full period or guarantee the fraction of important pairs lying in comparable sectors.

## Covariant whitening preserving the master weight

Start before radial integration in the positive matrix representation proportional to
\[
 \int_0^\infty s^{k-31}ds\int_{V>0}
 e^{-\mathrm{tr}[V(sZ_A+Z_B)]}(\det V)^{14}V_{22}^{-5}\,dV.
\]
With a fixed reference SPD matrix \(Z_0\) for the entire sector pair, substitute \(V=Z_0^{-1/2}OWO^T Z_0^{-1/2}\), where O is orthogonal and rotates \(Z_0^{-1/2}e_2\) onto its own length times \(e_2\) when acted on by \(O^T\). The independent symmetric-entry measure contributes \((\det Z_0)^{-3/2}\); the other factors contribute \((\det Z_0)^{-14}(e_2^T Z_0^{-1}e_2)^{-5}\). Thus the disk master is unchanged, with new shape matrices
\[
 \widetilde Z=O^T Z_0^{-1/2}ZZ_0^{-1/2}O
\]
and prefactor \(D_0=(\det Z_0)^{-31/2}(e_2^TZ_0^{-1}e_2)^{-5}=(\det Z_0)^{-21/2}(Z_0)_{11}^{-5}\). Independent scalar rescalings of the two impedances also separate: \(J_k(c_A Z_A,c_B Z_B)=c_A^{-a}c_B^{-b}J_k(Z_A,Z_B)\), \(a=k-30,\ b=56-k\). Therefore the reference contribution is exactly \(J_k(Z_0,Z_0)=D_0 B(a,b)\). All choices of whitening/scaling must stay fixed over the particular product block (or use scale factors depending on just its own branch, which absorb into its features).

## Uniform low-rank binomial rule

Suppose both whitened impedances obey \((1-\eta)I\preceq\widetilde Z\preceq(1+\eta)I\) with \(0<\eta<1\). For \(h_A=\mathrm{tr}[H(\widetilde Z_A-I)], h_B=\mathrm{tr}[H(\widetilde Z_B-I)]\) we have \(|h_A|,|h_B|\le\eta\) everywhere on the positive disk. The scale ratio against \(J_k(Z_0,Z_0)\) is the probability expectation of \((1+h_A)^{-a}(1+h_B)^{-b}\) under the same Jacobi weight as before. Truncate the product binomial series at total degree M. By \(a+b=26\), the absolute tail is at most \(\sum_{j>M}\binom{25+j}{25}\eta^j\). Thus a uniform **relative to the actual positive factor** error is bounded by
\[
 B_M=(1+\eta)^{26}\binom{M+26}{25}\eta^{M+1}/(1-r),\quad r=\eta(M+27)/(M+2)<1.
\]
The tensor n-point Gauss–Jacobi rule with \(n=\lceil(M+1)/2\rceil\) integrates all disk polynomials of total degree ≤M exactly: odd powers of \(H_{12}\) vanish by symmetric nodes, even powers separate as polynomials of no larger degree in both x,r coordinates. Applying the rule to the actual positive integrand, its relative error is ≤\(2 B_M/(1-B_M)\). Exact rational checks give:
- \(\eta=1/20,\ M=12\): rank \(7^2=49\) and relative error \(<10^{-6}\).
- \(\eta=1/8,\ M=23\): rank \(12^2=144\) and relative error \(<10^{-6}\).
- \(\eta=1/4,\ M=46\): rank \(24^2=576\) and relative error \(<10^{-6}\).
All ranks are independent of the two absolute condition numbers. The exact same positive \(|C_k|\) factorized sum bounds signed compression error a posteriori. This is not an assertion of relative accuracy for an arbitrarily small signed period.

A simple certified sector condition comes directly from normalized triangle conductance ratios: if \(z_i/z_i^{(0)}\in[(1+\eta)^{-1},1+\eta]\), then the grounded Laplacian and hence its inverse satisfy the corresponding Loewner comparison; whitening gives the required interval. In softmax coordinates a log-ratio rectangle of full width \(\log(1+\eta)\) in each axis, referenced to its center, suffices (each numerator exponential and the normalizing sum vary within multiplicative square-root bounds). This remains valid for arbitrarily small conductances. For cross-sector centers \(A_0,B_0\), put \(P=A_0^{-1/2} B_0 A_0^{-1/2}\), \(\chi=\lambda_{\max}(P)/\lambda_{\min}(P)\). Normalize \(B_0\) by \((\det P)^{-1/2}\), making its generalized eigenvalues relative to \(A_0\) reciprocal, and choose the SPD geometric midpoint \(Z_0=A_0^{1/2}[(\det P)^{-1/2}P]^{1/2}A_0^{1/2}\). Then each whitened center has eigenvalues \(\chi^{\pm1/4}\). If each block has within-center Loewner distortion \(e^\delta\), the whitening condition number bound is \(e^{2\delta}\sqrt{\chi}\) and the binomial radius can be \(e^\delta\chi^{1/4}-1\) when <1. This adapts to mutual projective conditioning, not each original matrix condition alone. The earlier direct conic or fixed-hotspot method covers noncomparable product blocks.

## Exact nonidentical scale-kernel test

Let \(L_0=\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\) (three unit effective triangle conductances) and vary only the common edge to ground via \(L_A=L_0+(1/8)e_1e_1^T,\ L_B=L_0-(1/8)e_1e_1^T\). Both are realizable by positive two-star branches, for instance by splitting each triangle conductance equally between its two stars and using the exact inverse Y–Δ map. With \(Z_0=L_0^{-1}\), the direction \(Z_0^{1/2}e_1\) is orthogonal to \(Z_0^{-1/2}e_2\), so the reference master after rotation has \(h_A=-x/13,\ h_B=x/11\), with \(x\) beta-distributed parameters \((31/2,21/2)\). At k=43 the exact certified ratio is
\[
 0.927717773848 < J_{43}(Z_A,Z_B)/J_{43}(Z_0,Z_0)<0.927717773865.
\]
This is a kernel fixture, not a signed period value. The bound uses a degree-23 rational moment sum and the absolute binomial remainder (both compared as exact rational numbers). General reference moments similarly satisfy
\[
 \mathbb E[H_{11}^pH_{22}^qH_{12}^{2j}]
 =\frac{B(31/2+p+j,21/2+q+j)}{B(31/2,21/2)}\,
   \frac{B(j+1/2,15)}{B(1/2,15)},
\]
with odd entries zero.

Standalone [exact replay](period_physical_six_loop_whitened_comparable_sectors_replay.py).


## Broad same-corner shells without resolving the small-edge ratio

For normalized triangles \(z,z'\), the relative generalized eigenvalue ratio \(\chi\) can be tested without eigensolves:
\[
 (\sqrt{\chi}+1/\sqrt{\chi})^2
 =\frac{(1-z\cdot z')^2}{\Delta(z)\Delta(z')}.
\]
Indeed \(\operatorname{tr}(L(z)\operatorname{adj}L(z'))=\sum_{i\ne j} z_i z'_j\), since every two distinct signed triangle incidence columns have determinant squared equal to one. Divide by the geometric mean of the determinants to obtain the trace of the determinant-normalized projective relative matrix, whose eigenvalues are reciprocal.

Now fix a single corner index i and let \(t=1-z_i,\ t'=1-z_i'\). If \(t,t'\le\tau=1/200\) and lie in the same multiplicative \(R=9/8\) shell, the right side is at most \((R+2+1/R)/(1-\tau)^2\), since \(\Delta(z)\ge t(1-\tau)\) and \(1-z\cdot z'\le t+t'\). Exact rational comparison gives
\[
 (R+2+1/R)/(1-\tau)^2 < (R+1/R)^2.
\]
Choose any fixed positive reference in the shell (for example equal splitting of its two small conductances) as \(Z_0\). Each shape in the shell, independently determinant-normalized relative to that reference, has whitened eigenvalues in \([8/9,9/8]\). Consequently the 144-feature rule at relative \(10^{-6}\) is **uniform over each entire same-corner shell**, including arbitrarily extreme ratios between the two small conductances, as the individual condition numbers diverge. The normalization scalar belongs to that branch and is absorbed into its features. Thus only logarithmically many reference shells per corner are needed down to any fixed conditioning cutoff; it is unnecessary to resolve the minor-edge ratio into a dense two-dimensional logarithmic reference grid. This does not claim that only same-corner shell pairs matter for the physical period.
