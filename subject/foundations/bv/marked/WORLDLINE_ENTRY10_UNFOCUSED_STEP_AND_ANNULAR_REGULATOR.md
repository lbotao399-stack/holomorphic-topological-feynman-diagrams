# Regulator perturbations away from the focal balls, using already certified cells

This is a restricted modification of the existing normalized signed entry 10, with global corrected lower endpoint L=0.0026847160533471267774828. It is not an invariance result for arbitrary ultraviolet regulators. Two disjoint off-focal supports suffice: the ordinary/marker annular pair classes OO and PP, and the larger-physical-v part of the double-unfocused NN chart. No focal-ball lemma or new cubature is needed.

## Exact eleven-step cutoffs on the unfocused physical-v orientation

Both vertices on NN have ordinary distances in [1/2,2] and marker distances at least 1/2, with the original polar caps and absolute integration normalization unchanged. Select only the physical orientation |v|≥|u| (other orientation unchanged) and write R=|v|. At each step boundary use either null-set convention. The already completed signed m=16,W=8 tapered *prefix* receipts resolve the following R-cells:

  [1/2,21/16], [21/16,23/16], [23/16,3/2],
  [3/2,25/16], [25/16,13/8], [13/8,27/16],
  [27/16,7/4], [7/4,29/16], [29/16,15/8], [15/8,31/16], [31/16,2].

Within an outer run, a cell is the difference of two cumulative prefixes with endpoints subtracted oppositely, not componentwise. Each cumulative decimal printed as a binary64 shortest round-trip representation is padded by 10^-19, larger than one ulp over the present range. The older serial receipt supplies the first entire cell. The two first resumed cells are merged because their union has a one-sided sign with the reused tail budget. Every resulting finite-prefix lower bound l_j exceeds the whole double-unfocused omitted budget E=1700832822806356/10^20, verified with exact BigInt arithmetic. Thus every one of the eleven *complete* signed shell cells is positive in this physical orientation.

Here is why a common angular-tail bound can be reused for a radial step profile, rather than assumed from the signed total error. The existing two-rank NN tapered Schur proof uses a positive radial operator envelope before the final angular contraction; its Cauchy–Schwarz bound also majorizes each signed integrand's radial absolute omitted mass. A step weight δ(R) in the physical-v radius commutes with the angular decomposition and may be pulled through this *positive* absolute estimate at factor ||δ||∞. Restricting one branch or radial cell cannot increase the envelope integral. The same E therefore bounds the weighted omission once with factor max_j|δ_j|, not once per cell. Polar mask, physical area factors, multiplicities and lower-radius triangle are not altered.

Multiply by 1+δ_j on these cells only. If their finite-prefix outward intervals are [l_j,u_j], the change in the signed whole graph belongs to
   
   [ Σ min(δ_j l_j,δ_j u_j) − max|δ_j| E,
     Σ max(δ_j l_j,δ_j u_j) + max|δ_j| E ].
   
All nonnegative boosts strictly increase the integral if nonzero, since min_j l_j>E. Arbitrarily nonmonotone retention percentages in [0,1] also preserve positivity; even deleting this entire physical orientation leaves the global lower bound at least 5921745486135612958707/2500000000000000000000000. Signed step changes satisfying |δ_j|≤8.49 preserve strict positivity with exact margin 4311078366405111057/2500000000000000000000000. The bound uses Σu_j+E=158008929446440797/500000000000000000000 and the complete I remainder is untouched. This 8.49 statement is a signed multiplier stability result, not a claim that all such multipliers are nonnegative regulator functions.

## A genuine smooth regulator envelope away from the two focal balls

On OO (both origin radii between 1/8 and 1/2) and PP (both marker radii between 1/8 and 1/2) the earlier exact coherent chord/Schur proof gives pre-angular absolute mass bounds 17167955018183797/10^20 and 35389478935312895/10^20, respectively. These are the *raw* ball-annulus bounds, not signed ledger endpoints. The kernel singularity was eliminated by |t_u−t_v|≤|u−v| before the coherent polarization bounds, so arbitrary angular profiles or smooth real span-dependent cutoffs on those supports are legitimate. These domains are disjoint from the larger-v NN support. A combined test deletes or attenuates any of the eleven NN-v cells by independent retention percentages, and modifies the multiplier independently on OO/PP by any |g|≤4. The complete positive real part survives with exact margin 666002090785943758707/2500000000000000000000000. Example on the annuli: g=−exp(−|u−v|²/σ²) times any fixed reality-preserving smooth bump supported inside the annuli, |bump|≤1, simultaneously with the NN steps. The bound is uniform in σ>0 because the exponential is pointwise bounded by one; it says nothing about the sign of the annulus changes themselves. The actual kernel and integration cycle remain unchanged. Preserve reflection/reality of the multiplier to infer a positive real signed integral.

## Scope / actual obstacle

The smooth annulus result and the unfocused step result concern different controls. The NN prefix receipts certify complete radial cells but not within-cell pointwise radial density, and the spectral Schur guard bounds only the omitted angular operators. It does not bound the signed finite prefix under general smooth filter variation inside a step cell. Approximating a smooth filter by these steps is not rigorous from the signed cell intervals alone: a bounded cumulative tally can coexist with arbitrarily high absolute variation hidden inside each cell. Likewise a nonradial NN change need not commute with the angular projection, and the separate local common-angle factor does not apply on NN caps as if orientations remained uniformly full spheres. A broad positive claim for smooth NN or exterior regulator changes would require a proved finite-prefix radial total-variation/weighted-node guard, or a new raw envelope for those masks. No such assumption is made here.

Exact replay: worldline_entry10_unfocused_step_and_annular_regulator_check.cjs. Source endpoints are the existing physical-v prefix checkpoint and line-buffered resumed stream, plus the already published same-focus chord bounds. This is exact interval arithmetic and envelope reuse only, no new graph cubature.
