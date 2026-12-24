# Two-dimensional positive separated-rank scale kernel

This is an exact representation of all 25 relative-scale moments of the actual six-loop signed graph, followed by a provable finite positive approximation on conditioning blocks. It removes the need for a conic evaluation at every pair of triangle ratios when block size beats rank. It does not replace the signed physical numerator with a positive expression, guarantee a useful uniform condition number over the full physical domain, or give a complete numerical period or sign.

Let \(e=(1,0)^T\) in the original two-port-current basis, \(S=sZ_A+Z_B\), \(Q=\det S\), \(L=e^TS e\), and
\[
 J_k=\int_0^\infty s^{k-31}Q^{-21/2}L^{-5}\,ds,\qquad 31\le k\le55.
\]
For \(\alpha=21/2\), the two-dimensional positive-definite matrix Laplace identity is
\[
 (\det S)^{-\alpha}=
 [\sqrt\pi\,\Gamma(\alpha)\Gamma(\alpha-1/2)]^{-1}
 \int_{X>0}e^{-\mathrm{tr}(SX)}(\det X)^{\alpha-3/2}\,dX.
\]
For completeness, congruence by \(S^{-1/2}\) changes the independent symmetric-entry measure by \((\det S)^{-3/2}\). At S=I the Cholesky variables \(X_{11}=a^2,X_{12}=ab,X_{22}=b^2+c^2\) have Jacobian \(4a^2c\); the two positive Gamma and one real Gaussian evaluations give the normalization above. Multiply by the scalar Gamma representation for \(L^{-5}\); set \(V=X+qee^T\), \(q>0\). At fixed V the allowed q range is \(0<q<\det V/V_{22}\) and the q integral of \(q^4(\det V-qV_{22})^{9}\) equals \((\det V)^{14} V_{22}^{-5}\mathrm B(5,10)\). All scalar kernels are positive, so Tonelli justifies these rearrangements. The remaining constant is \(C_*=[\sqrt\pi\,\Gamma(21/2)\Gamma(15)]^{-1}\).

Set \(a=k-30\), \(b=56-k\), so a,b≥1, a+b=26. Integrating s first gives \(\Gamma(a)[\mathrm{tr}(VZ_A)]^{-a}\). Write \(V=\lambda H,\ \mathrm{tr}H=1\). The independent symmetric measure becomes \(\lambda^2d\lambda\,dH_{11}\,dH_{12}\). The remaining integrated power is \(\lambda^{25-a}\), yielding
\[
 J_k=C_*\,\Gamma(a)\Gamma(b)\int_{\mathrm{tr}H=1,\ H>0}
    (\det H)^{14}H_{22}^{-5}
    [\mathrm{tr}(HZ_A)]^{-a}[\mathrm{tr}(HZ_B)]^{-b}
    dH_{11}\,dH_{12}.
\]
This formula separates the A and B shape dependence inside one universal 2D integral, with fixed positive weight. For \(H_{11}=x,\ H_{12}=\sqrt{x(1-x)}r,\ H_{22}=1-x,\ 0<x<1,\ -1<r<1\), this weight is \(x^{29/2}(1-x)^{19/2}(1-r^2)^{14}\,dx\,dr\).

## A uniform positive low-rank approximation on a conditioning block

For each positive Z in a block, choose \(m,M\) enclosing its eigenvalues with \(M/m\le\kappa\), where \(\kappa\ge1\) is common to the block. Then \(l=\mathrm{tr}(HZ)\in[m,M]\). Map \([m,M]\) linearly from \([-1,1]\). On the Bernstein ellipse of parameter \(\varrho=1+\kappa^{-1/2}\), the real part of l stays ≥\(3m/4\): the ellipse extends past its left endpoint by at most \((M-m)/(4\kappa)\). Truncating the Chebyshev series for \(l^{-a}\) at degree N gives relative error at most
\[
 \eta_N=2(4\kappa/3)^{25}\sqrt{\kappa}\,\varrho^{-N},
\]
using \(a\le25\), the standard Cauchy/Chebyshev geometric tail, and the positive lower real value \(M^{-a}\). The result also covers constant spectra by their direct evaluation. For the product of A and B factors the relative error of the product polynomial is ≤\(\beta_N=2\eta_N+\eta_N^2\), and the polynomial degree in \(H_{11},H_{12}\) is at most \(2N\).

The \((N+1)\)-point tensor Gauss–Jacobi rule for the displayed x and r weights integrates every polynomial of total degree ≤2N in \(H_{11},H_{12}\) exactly. An odd \(H_{12}\) power vanishes by the symmetric r weights; an even power contributes a polynomial in x of matching degree and a polynomial in r of that same degree, so the tensor rule's exactness follows. The rule in the actual positive factor (not the approximating polynomial) therefore gives \(\widehat J_k>0\) and
\[
 |\widehat J_k-J_k|\le \beta_N(\widehat J_k+J_k)
 \le \frac{2\beta_N}{1-\beta_N}J_k\quad(\beta_N<1).
\]
This is a rigorously separated rank \((N+1)^2\) approximation with universal nodes within a conditioning block. For example, \(\eta_N\le10^{-7}\) requires N=1484 at \(\kappa=100\), or N=26016 at \(\kappa=10000\), by the stated conservative inequality, giving ranks 2,205,225 and 676,884,289. Actual lower orders might suffice, but are not certified by those estimates. On extreme shape blocks these upper counts need not beat direct pair evaluation.

For any given z grid and previously formed branch moment vectors \(M(z)\), each fixed H node computes only the weighted vectors
\[
 V_a(H)=\sum_z \omega_z M(z)[\mathrm{tr}(HZ)]^{-a}
\]
for finitely many integer a (A/B grids or conditioning classes can differ). Then sum \(V_a(H)^T C_k V_b(H)\) instead of traversing all pairwise z nodes. For a block with S total distinct one-branch triangle nodes, d feature slots and N_C total coefficient nonzeros, this uses \(O(R S d+R N_C)\) arithmetic up to the fixed 25 exponents, with \(R=(N+1)^2\), rather than S² conic seed pairs and S² coefficient contractions. One practical organization is a dyadic shape-conditioning partition (e.g. using \((\mathrm{tr}Z)^2/\det Z\) as an upper proxy), using a common quadrature separately on each product block. Existing outer tail bounds can exclude physically extreme blocks; no universal profitable conditioning is asserted.

If \(|\widehat J-J|\le\varepsilon J\) for all nodes in a block, error for its **signed** sum is bounded by \(\varepsilon/(1-\varepsilon)\) times the positive sum computed with this same approximate separable kernel and \(C_k\) replaced entrywise by \(|C_k|\). Indeed the branch moments and all Gaussian weights are nonnegative monomial moments and \(\widehat J\ge(1-\varepsilon)J\). This gives a rigorous a posteriori certification of the kernel compression error independent of cancellation size in the actual signed sum. Include this separately from the global tail, analytic outer Gauss truncation and each node precision. No test here evaluates the global sign.
