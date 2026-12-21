# Uniform one-sided current-fibre tail by a symmetric Gaussian cancellation

This closes the continuity gap for the charted signed coarea pushforward established on the cut fibre in period_physical_tree_cut_signed_coarea_fibre.md, using the neighboring orthant and numerator identification in period_physical_tree_cut_neighboring_orthant_log_jacobian.md. In particular it proves full integration with some smooth bounded localized current mark is nonzero. It does not prove that the bare or any named low-degree polynomial period is nonzero.

Within a sufficiently small closed section of the indicated current orthant, the solved crossing times are affine in internal times t_i>0 with nonnegative slopes and uniformly positive intercepts. Each t_i is unrestricted. Thus M=B_y+Σ_i t_i A_i(y) with B_y≥cI uniformly, B_y and A_i uniformly bounded, and A_i≥e_i e_iᵀ. The fixed-chart coarea integrand, including the entire signed exterior numerator rather than just the cut term, is a universal nonzero constant times
D_y(t)=(det M)^(-1/2) E det[A_1 X,...,A_n X],   X∼N(0,M⁻¹).
This follows from the exterior Gaussian rows: pull back each top row C_e(C_eᵀX)dt_e at fixed current, obtaining columns A_iX; the n holomorphic rows factor via −M dy_S by differentiated stationarity. The fixed order gives a single overall orientation sign independent of y,t.

**Symmetric cancellation.** For any fixed column i, E det[...,MX,...]=0 with all other columns A_jX. Indeed Gaussian integration by parts replaces the component (MX)_a inside the determinant expectation by ∂/∂X_a on all other factors. Each differentiated factor is (A_j)_{ba}; its contraction with the determinant is zero by symmetry in a,b against antisymmetry of the determinant tensor. Expanding MX with M=B_y+Σ_j t_j A_j now gives
t_i E det[A_1X,...,A_nX] = −E det[A_1X,...,B_yX,...,A_nX],
because each j≠i produces duplicate columns. This proves pointwise cancellation of the homogeneous radial leading numerator, not just cancellation after angle integration.

**Uniform domination.** Since M≥cI+diag(t_i), det(M)^(-1/2)≤C∏(1+t_i)^(-1/2). For t_i≥1, covariance A_i M⁻¹ A_i≤A_i/t_i, obtained from M≥t_i A_i by conjugation and the singular-value identity for A_i^(1/2)M^(-1/2); the same covariance is uniformly bounded for t_i≤1 by M≥cI and bounded A_i. Therefore (E‖A_i X‖^n)^(1/n)≤C(1+t_i)^(-1/2); similarly (E‖B_yX‖^n)^(1/n)≤C. Hadamard's column bound and Hölder give C∏(1+t_i)^(-1) for |D_y(t)| before using cancellation. If max_i t_i≥1, choose i at the maximum and replace A_iX by B_yX/t_i using the exact identity. This gains an additional factor at least of order (1+max t_i)^(-1/2). The resulting common majorant is
C (1+max_i t_i)^(-1/2) ∏_i(1+t_i)^(-1).
On the sector where t_i=r is largest, integration in the other n−1 coordinates up to r gives log(1+r)^(n−1); the last integration is bounded by ∫_R^∞ (1+r)^(-3/2) log(1+r)^(n−1) dr. This is finite, uniform in the orthant section, with tail O(R^(-1/2) log(1+R)^(n−1)) as R→∞.

**Consequence.** Dominated convergence proves one-sided continuity of the entire integrated signed fibre through the cut current to the interior of the orthant. The fixed-cut ABBKU0683 value is rigorously nonzero, so the charted current pushforward density is nonzero and has fixed sign on a genuine open subset of the orthant. A nonnegative smooth current mark with compact support in this open subset gives an absolutely convergent, nonzero full marked integration (over all charted t), by the uniform bound above and the coarea parametrization of every preimage of those currents. If the global unmarked density is absolutely integrable in the pinned convention, a polynomial mark exists as well: currents are bounded by half the source L1 norm, since the oriented positive flow along potential drops is an acyclic flow decomposed into nonnegative paths from source to sink. Thus the global finite signed pushforward is compactly supported. With nonzero open density it is not the zero measure, and polynomial density on its compact support implies at least one polynomial (hence at least one monomial) has nonzero integral. The polynomial statement is conditional here on global absolute integrability, not needed for the localized smooth statement.

## Related computations

- [rank one hafnian](period_physical_tree_cut_rank_one_hafnian.md)
- [signed coarea fibre](period_physical_tree_cut_signed_coarea_fibre.md)
- [neighboring orthant log jacobian](period_physical_tree_cut_neighboring_orthant_log_jacobian.md)
