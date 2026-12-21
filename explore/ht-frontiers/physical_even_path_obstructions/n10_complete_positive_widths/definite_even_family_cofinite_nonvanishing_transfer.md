# Cofinite fully definite nonvanishing in the physical even family

The pinned n10 fully definite signed value at fixed source ξ=1000, g0=1 is certified nonzero in definite_n10_complete_all_positive_axes_rigorous_certificate.md. The following lifts this one actual definite calculation to a **cofinite** all-even statement, distinct from the stronger earlier certificate for moving-w kernels. It does not prove absence of all definite exceptions.

Take the same strict signed single-return family at m=2r, with the old active raw widths X,Y,Z,W, the original return width and all 2m added path split widths ranging independently over (0,∞). This gives 4r+5 retained integrations, with the same fixed held/gauge widths as in the published positive-axis calculation. Fix g0=1 and fix the return source ξ>0 separately for each graph. Use the exact same stripped orientation and physical convention.

## Full positive Fubini for each even graph

The four old active columns together with the return column are independent, and the residual old fixed-positive Gram is positive definite, exactly as in the established full-width Beta packet. Every varied old active edge is internal for the chosen cut—X=(0,8), Y=(1,2), Z=(2,3), W=(5,6)—so its old baseline cut current is zero. The old inverse-form estimate with a fixed dual and one rank-one update gives that active edge's own (1+x_i)^(-1) factor whether it is a current or a marked slot. If two varied columns occur in the same marked covariance, the fixed-dual two-column update gives the product of both such factors, with positive-definite pre-update Gram. These arguments treat W just like X,Y,Z, without keeping it in a compact range. The determinant lower bound is a positive constant times (1+b)∏_(i=X,Y,Z,W)(1+x_i). The new source coordinate v ranges over (0,2r), so all fixed-source Λ weights are bounded for any fixed r,ξ.

The original return and all path-width estimates in the exact unrestricted Beta proof therefore give the same absolute envelope with the fourth factor included:
    C_(r,ξ) [1_(b≤1)+1_(b>1)b^(-r-5/2)]
          ∏_(i=X,Y,Z,W)(1+x_i)^(-5/2).
Every sign sector before cancellation is included and the positive cube/Dirichlet factors were already checked there. This gives genuine full positive Fubini for each r≥1, ξ>0 and allows integrating the proven pointwise post-Beta signed density in all four old widths.

## Degree transfer, keeping all genuine definite integrations

After division by the fixed nonzero physical scalar and multiplication by the beta-clearing Q_r, the post-Beta actual old density is already known to be a rational polynomial in (r,ξ) of joint total degree at most seven, pointwise over real positive X,Y,Z,W. See the earlier width/valuation theorem, not merely its fixed-w compact-class consequence. Normalized absolute convergence of all its positive reference densities is supplied by the previous paragraph; these normalizations are independent of the four old widths and nonzero for r≥1. For fixed ξ one can use 8 actual integer reference counts; jointly one can use the 36 positive triangular counts/references of the exact source grid. Their finite Vandermonde/Newton expressions show that integration of the whole polynomial density over the positive old axes preserves the same degree bound. No interchange with integration of potentially divergent individual algebraic monomials is necessary; use actual signed reference densities, each independently absolutely integrable. Thus the fully definite normalized amplitude is a real polynomial F(r,ξ) of joint degree at most seven.

The certified definite n10 value is F(1,1000) times a nonzero scalar; in particular F(1,1000)≠0. Hence:
- At the original fixed ξ=1000, at most seven positive integer r can have F(r,1000)=0. Every other positive even path count has a nonzero actual fully definite integral on all 4r+5 positive axes.
- The source polynomial F(1,ξ) is nonzero of degree at most seven, so it has at most seven real zeros. For every positive ξ outside that set, F(r,ξ) as a polynomial in r is nontrivial, giving at most seven definite count exceptions. This source assertion is weaker than the already independent all-positive-reference no-exceptions result for the **moving-w** kernel.
- At a possible source root of the r=1 definite polynomial no universal count statement follows from this witness; at other sources a zero count has not been exhibited. The exact definite top coefficient and any actual definite exceptional counts remain to be checked. No arithmetic class of any of the definite values follows.

All conclusions are invariant under restoring the stipulated nonzero graph normalization, C_r(2r−1)!! and its fixed sign, and the nonzero Q_r at physical r≥1. They are nonvanishing statements, not claims of the phase or sign in another convention.

## Exact normalization and finite reference counts

Let \(\mathcal I_r(\xi)\) include the physical positive-width factor C_r and any fixed known graph orientation/normalization \(\mathcal N_r\) that is suppressed by the retained-time convention. In particular \(\mathcal I_r/(\mathcal N_r C_r)\) is the stripped original-width signed scalar entering the old Beta formula; at r=1 and ξ=1000 it is exactly the just-certified integral of P*/(a^(17/2)d^7). Define
    F(r,ξ)= Q_r \mathcal I_r(ξ) / [(-1)^r (2r−1)!! C_r \mathcal N_r],
    Q_r=∏_(j=0)^6 (r+3/2+j),
    C_r=Γ(1/2)^(2r) Γ(3/2)/Γ(r+3/2) at g0=1.
Equivalently physical \(\mathcal I_r=\mathcal N_r(-1)^r(2π)^r F(r,ξ)/[(2r+1)Q_r]\). The common \(\mathcal N_r\) does not depend on the widths or return reference and is nonzero in the pinned physical convention. At r=1, F(1,1000)=−Q_1 times the stripped certified n10 interval. For any fixed positive ξ use exactly r=1,2,…,8, with m=2,4,…,16; these are actual strict signed graphs, not continuation in a loop variable. The absolute envelope in the first section applies separately to every one after allowing W unbounded; no constant uniform in their counts is required. For joint ξ polynomiality use the triangular 36 actual pairs (r,ξ)=(1+i,1000+j), i+j≤7. Ordinary multivariate Newton interpolation is on the old physical density, with all reference amplitudes absolutely convergent over their full respective axes. This is not a termwise integration claim about a beta-expanded single monomial before it has been grouped back into an actual normalized reference density.

## Dependencies and what an all-integer definite upgrade would require

- [Exact original-width Beta elimination](../unrestricted_original_widths_exact_beta_elimination.md): global width chart, actual Beta measure, positive joint accuracy, independence of varied columns plus residual positive Gram.
- [Formal signed inverse-power cancellation](../unrestricted_signed_five_determinant_inverse_powers_cancel.md): exact signed D^5 cancellation as a polynomial in the source variable.
- [Unrestricted cofinite moving-width transfer](../unrestricted_cofinite_even_loop_elliptic_transfer.md): exact count-degree cap via b valuation; the degree-seven absolute old density part is used, not its elliptic contour conclusions.
- [Varying return source and bivariate degree](../variable_r_return_source_resultant_degree49.md): same argument for joint (r,ξ) degree. Only the bivariate polynomiality applies to definite integration; the exact resultant and finite-field rank apply to *compact classes*, not to the definite values.
- [Complete n10 certificate](definite_n10_complete_all_positive_axes_rigorous_certificate.md) and [independent analytic audit](definite_n10_cold_analytic_jacobi_audit.md): actual r=1 definite nonzero and cold audit of its normalization and analytic remainder.

One possible exact no-integer-exception approach is to certify eight normalized fully definite intervals at r=1,…,8, not merely eight nonzero numerical estimates. The Newton coefficients of the degree-seven F(r,1000) are the signed finite differences Δ^kF(1); rational interval bounds follow by exact linear operations, with error amplified by at most 2^k times the largest reference radius. If all Newton coefficient intervals have the same weak sign and the constant coefficient is strict, the basis binom(r−1,k) is nonnegative at all r≥1 and no integer root can occur. Otherwise obtain a nonzero leading coefficient interval, use the leading term and absolute lower-degree bounds to exclude all r beyond a computed integer R, and test r=1,…,R by interval arithmetic or subdivision on t=(r−1)/r∈[0,1). These tests require definite-integral input, and do not inherit the compact-class resultant over a finite field. I have no signed interval coefficient vector as yet; the exact finite propagation above does not presuppose its sign.

## Exact Gram witness

The five varied columns have a minor of determinant −1 on rows (0,1,3,4,5). The eight fixed columns (1,4,5,6,8,9,10,11) have minor determinant +1. An independent exact Cauchy–Binet sum over the fixed positive columns reproduces the residual Gram determinant 6041079043003000. See the [Gram replay](definite_even_exact_gram_rank_and_grid_cost.py). The fixed positive Gram and five-column independence are uniform in all four old widths, so the pointwise decay argument does not stop at a compact W interval.
