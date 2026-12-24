# Orbit-factorized positive Gauss cubature for the complete six-loop shape integral

The analytic log-cell error bound applies to an ordinary positive 6D tensor Gauss rule. This note factorizes that same quadrature exactly, reducing costly analytic moment calls by many orders without changing weights, truncation, or certified error. It does not assert a feasible total runtime at the illustrative very fine logarithmic grid, or a complete signed period sign.

## Separable branch feature tables instead of Cartesian density calls

After collecting the physical radial numerator in powers \(s^k\), \(31\le k\le55\), let \(C_k\) be its finite signed coefficient matrix in time-monomial indices \(\mu,\nu\) of the two branches. The coefficient matrices include the actual orientation and source (including the b insertion), not merely scalar graphs. A branch raw monomial has degree at most 28 in each of two leaf stars (derived by tree/cotree coefficient support and nine-factor radial expansion), so a common support basis contains at most \(d=\binom{31}{3}^2=20,205,025\) indices before any support pruning. Each branch moment \(\phi_\mu(z,w)\) is the corresponding elementary/elliptic two-inner-split master including the positive logarithmic shape Jacobian, with two normalized triangle ratios z and the held split logit w. It depends on time exponents but not on the actual source: all source dependence sits in \(C_k\). The exact 6D density is
\[
 \sum_{k=31}^{55} J_k(Z_A,Z_B)\,\phi(z_A,w_A)^T C_k\,\phi(z_B,w_B).
\]
At a triangle grid point z, form \(M(z)=\sum_{w\ \mathrm{nodes}}\omega_w\phi(z,w)\). Since \(J_k\) has no held-split dependence, the entire same product quadrature can then be written
\[
 \sum_{z_A,z_B}\omega_{z_A}\omega_{z_B}
   \sum_{k=31}^{55}J_k(Z_A,Z_B)\,M(z_A)^T C_k M(z_B).
\]
The finite reordering is exact even if \(C_k\) is indefinite. No termwise absolute outer expansion is used beyond the certified compact box.

Let S be the number of triangle-ratio nodes and W the number of one-axis held split nodes, with the same grids on both branches. Direct density calls are \(S^2W^2\). The straightforward factorized rule uses a single S·W table of branch-vector calls and S² tuples of scale moments. Algebraic coefficient contractions can be organized by computing \(A_k=M C_k\), then using \((M C_k)M^T\) in a streaming pair sum without materializing all pair matrices. If the \(C_k\) are stored sparsely with total nnz \(N\) and \(d_k\) nonzero output columns each, the arithmetic count for those contractions is at most \(O(SN+S^2\sum_k d_k)\), besides moment evaluations and weights, and the tables require \(O(Sd+S\sum_k d_k+N)\) coefficient slots if all are held simultaneously (stream in k to reduce). An exact rank decomposition of any \(C_k\) can replace \(d_k\) in the pair contraction by its rank; no sparsity or low rank is assumed here. These are counts of scalar arithmetic/analytic evaluations, not a fixed-bit or wall-time guarantee. Node intervals may require many bits owing to cancellation.

## Exact orbits of expensive analytic calls

Assume the two log-ratio axes have the same symmetric one-axis Gauss grid, Q_z nodes, and the held split grid is symmetric, with W even and no zero node, so \(S=Q_z^2\). Swapping the common port labels exchanges z_1,z_2 and unheld split coordinates, leaving the held coordinate and scale chart fixed. For branch data this simply permutes time exponents. Exchanging the two leaf stars sends \(w\to-w\), the two integrated split fractions to their complements, and permutes the star exponent lists. Thus by including permutation closure in the common moment-basis support, all branch samples are obtained from
\[
 N_\mathrm{branch}={(S+Q_z)W\over4}
\]
vector nodes. The same symmetry also identifies held-integrated moments with swapped star exponent lists. These statements do not assume symmetry of the physical source; it remains in \(C_k\).

For a pair of scale moments, exchange A↔B sends \(J_k\to J_{86-k}\) by \(s\to1/s\). Simultaneous swapping of the two shared ports in both branches preserves \(J_k\): on terminal currents the integral change of basis has determinant −1 and preserves the quadratic form's first diagonal entry because the pure common-port current is only reversed. Thus \(Q(s)\) and \(L(s)\) are unchanged. These involutions commute. On ordered pairs the identity fixes S² pairs, branch exchange fixes S, simultaneous port swap fixes \(Q_z^2=S\), and their product fixes S pairs \(z_B=\mathrm{swap}(z_A)\). Hence only
\[
 N_\mathrm{scale}=(S^2+3S)/4
\]
scale evaluations are needed, with the rest supplied by index reversal or reuse. This counts the expensive scale kernels; it does not assert every signed coefficient contraction shares those symmetries.

## Two conic seeds for all 25 scale moments

Compactify the relative scale by \(s=t/(1-t)\). Put \(Q=\det[t Z_A+(1-t)Z_B]\), \(L=[t Z_A+(1-t)Z_B]_{11}\), \(W(t)=Q(t)^{21/2}L(t)^5\), and \(M_j=\int_0^1 t^j/W(t)\,dt\). Then \(J_k\) is the finite combination obtained by expanding \(t^{k-31}(1-t)^{55-k}\). The exact recurrence
\[
 [t^n Q^{-19/2}L^{-4}]_0^1
 =\int_0^1\frac{n t^{n-1} QL +t^n[-(19/2)Q'L-4QL']}{W(t)}\,dt
\]
arises from an ordinary integrable derivative on the compact interval where Q,L>0. With \(d_Q=\deg Q,d_L=\deg L\), its coefficient of \(M_{n+d_Q+d_L-1}\) is \(q_{d_Q}l_{d_L}(n-(19/2)d_Q-4d_L)\). In generic degrees (2,1), the coefficients are nonzero for \(0\le n\le22\), so \(M_0,M_1\) are two seeds, and \(M_2,\ldots,M_{24}\) follow. The other degree pairs with \(d_Q+d_L\ge1\) need \(d_Q+d_L-1\) initial seeds and at most one extra for a resonant n, hence at most two seeds if total degree ≤2; if both polynomials are constant, moments are explicit. Small leading coefficients may worsen numerical conditioning near degenerate shapes, so interval arithmetic may use the original direct all-moment conic fallback instead of division by uncertain leading coefficients. The exact operation-count statement does not imply a uniform low-bit condition estimate.

## Numerical counts under the previously certified error settings

For box widths 96 in each log ratio and 188 in each logit, cell width at most \(1/160\), and 25 Gauss nodes per cell:
- \(Q_z=384000\), \(W=752000\), \(S=147456000000\).
- Direct density calls \(S^2W^2=12295907252895744000000000000000000\).
- Distinct branch-vector sample nodes after the two symmetries: \(27721800192000000\).
- Distinct scale-moment pair nodes: \(5435817984110592000000\), each requiring at most two exact scalar conic seeds instead of 25 free integrations.
- The ratio between direct density calls and distinct scale-pair nodes exceeds \(2.26\times10^{12}\); this compares analytic nodes, not elapsed time or all arithmetic.

A sparse/adaptive restriction should preserve these reductions by grouping triangle cells and branch split quadrature weights whenever its selected domain is a product; the full rectangular log truncation is such a product. Taking advantage of the independent branch factorization does not worsen the earlier error (<\(4.2\times10^{-6}\) interior truncation at the stated order), the physical exterior tail, or exact positivity of the Gaussian quadrature weights. Because the resulting scale-pair and branch-feature counts are still large, this is not a completed global integration.
