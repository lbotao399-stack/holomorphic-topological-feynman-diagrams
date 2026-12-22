# Antisymmetric leg splitting gives a true cusp and a two-threshold Haar onset

Fix opening π/2 and set canonical actual source a_±=(r±e) exp(±iπ/4), a_0=0, on |e|<r<1−|e|. For all sufficiently small |e| there are two analytic onset thresholds r_+(e), r_−(e) near the exact right-source r_*, from the two θ directions at the α=0 boundary. The remaining two folded directions are exact axial-swap copies. Reflection conjugation exchanges e↔−e and the two angular families; hence r_−(e)=r_+(-e). In the labeling where the principal positive-angle branch has toward-median radius r−e and away-far radius r+e,
    1.2578167 < r_+′(0) < 1.2578214.
The exact first positivity radius for sufficiently small |e| is min(r_+(e),r_+(-e)) = r_*−c|e|+O(e²), with c=r_+′(0) in that interval. For e≠0 the earlier family has toward-median leg longer. This cusp is a statement in the particular equal-average **disk radii** parameter r and leg difference e (not a hyperbolic-distance derivative without Jacobian conversion). No numerical size for the open e neighborhood is asserted.

## Which orientation symmetries survive unequal legs?

Use centered ideal phases θ±α and spectator ψ=θ+α−2b on the original triangle b<α. The exact involution
    J2:(α,b,θ)↦(π−α, b−α mod π, θ+π)
is available **without assuming source reflection**. It swaps axial phases, preserves ψ modulo 2π, interchanges sin²b and sin²(α−b), and exchanges b<α with b>α. It is an involution modulo the periods. All axial signed score rows are invariant under swapping the two axial directions (ℓ↦−ℓ); markers and spectator are unaffected. Thus even for unequal legs it folds the scalar positive-part mass by exactly half the square, and the effective square law (α,θ)↦(π−α,θ+π) pairs endpoint copies. This is stronger than using the centered conjugate involution J, which at fixed unequal shape need not preserve source labeling.

Conjugation at fixed α (lift b↦α−b mod π, θ↦−θ), with the source labels exchanged, instead sends the source with e to the source with −e. It exchanges the two angular maxima near ±θ_* rather than being an internal symmetry at e≠0. Each analytic center-angle branch keeps exactly two folded copies, one near each α endpoint. Below the later threshold only the earlier pair contributes; after that both pairs contribute in the local window. No other chart is available to match onset, as proved by the uniform compact normalized complement gap.

## Local two-branch continuation and exact derivative

Use the compact apex-normalized signed score divided by sin²α, analytic through α=0,π because each ℓ_i is divisible by sinα. The exact right critical shape has strictly negative finite placements and exactly the four generic zeros already identified. For nearby (r,e), any nonnegative score remains in fixed neighborhoods of those four points by the quantitative compact-complement gap. In each neighborhood use actual θ and τ=v² and the analytic, far-gap-normalized U. At right onset U=U_θ=0, U_θθ<0,U_r>0,U_τ<0. Implicit differentiation gives a unique local θ maximizing branch, its simple radial zero r_±(e), and its simple transverse cutoff after activation. Compact exclusion rules out new branches; exact axial swap and conjugation give the pair relations above.

At e=0, fixed r and ideal midpoint angle θ, M radial derivative dr_M/de=−1, F radial derivative dr_F/de=+1. In principal chart angular cosines are c_M=1/√(1+x²), c_F=−x/√(1+x²). Put D_i=1+r²−2r c_i, B_i=2r sin(angle_i)/D_i, D_ir=2(r−c_i), and s=B_M/B_F. Since H is symmetric in the two leg distances, H_e=0 at e=0. Write L_R=(logβ)'(R), R_r=2/(1−r²). For the generic tip weights w_M=β(R_F)/β(H)√(D_M/(1−r_M²)), w_F=β(R_M)/β(H)√(D_F/(1−r_F²)), the derivatives at right onset are
    s_e=s[−2/r + D_Mr/D_M + D_Fr/D_F],
    (log w_M)_e=L_R R_r−D_Mr/(2D_M)−r/(1−r²),
    (log w_F)_e=−L_R R_r+D_Fr/(2D_F)+r/(1−r²).
Use U_e=s_e(q_A′+w_F q_F′+w_M q_M′)+w_F(log w_F)_e q_F+w_M(log w_M)_e q_M. Stationarity removes the maximizing angle derivative. Exact interval checkpoint below verifies −.7547917<U_e<−.7547902 and gives r_+′=−U_e/U_r as stated. Thus the two thresholds have nonzero opposite slopes and split for all sufficiently small nonzero e.

## Why the earlier branch is the first positivity, not just a local root

For right e=0, every r<r_* has strictly negative finite placements and strictly negative normalized generic boundary values. Below .418 this follows from the exact uniform strict 2:1 weight ratio (and its strict quadratic consequence, since orthogonal tip directions give nonzero limiting projected spread). On [.418,.52], if there were a finite zero outside strict geometric exclusions, the fixed-projected-slope radial derivative of Kcrit/k is strictly positive, hence that zero would produce strict positivity at a slightly larger radius still below r_*, contradicting the exact no-positive theorem. The already exact generic comparator independently covers this interval. On [.52,r_*) the true finite score decreases strictly from the normalized generic limit in the residual chamber, while all other placements were strict excluded; generic strictness follows from the exact lower comparator bounds and the unique increasing angular score maximum near r_*. These strict signs hold on the compact normalized angular cylinder at every fixed earlier radius.

Consequently, after choosing a small local radial neighborhood of r_*, the earlier radial compact block [.05,r_*−η] has uniform strict normalized negativity at e=0, and still does for sufficiently small |e|. For r<.05 and |e|≤.01, both disk radii are at most .06 and physical diameter D≤4 atanh(.06). Monotonic beta and J1(0)/J1(1)=15π/32<1.5 bound the weight ratio by 1.5 exp(D)≤1.5(53/47)^2<2, giving strict finite negativity directly. This covers the entire earlier radial range, so the first of the local analytic roots indeed gives the global infimum for this family for sufficiently small |e|. It does not assert anything about further crossings outside the local onset window or about large unequal-leg deformations.

## Haar positive mass at the split thresholds

The exact positive spectator factor is common to all signed rows; J2 justifies folding before taking the positive part even without conjugation symmetry of the fixed shape. The radii-dependent Poisson prefactor and K remain analytic and strictly positive in local charts, so the same physical τ² carrier and parameter-dependent angular Morse integration apply separately to each family. Thus in the local radial neighborhood,
    I_+(r,e)=C_+(r,e)[r−r_+(e)]_+^(9/2)+C_+(r,−e)[r−r_+(-e)]_+^(9/2),
with C_+ jointly real analytic and positive; it includes two folded copies. At e=0 it equals half the previously checked coefficient. In particular as t↓0 with r=r_*+a t and e=b t, t^(-9/2) I_+ tends to C_+(r_*,0)[(a−c b)_+^(9/2)+(a+c b)_+^(9/2)]. The ordinary signed Haar integral stays negative and analytic near this shape via the established uniform row comparison. No positive full-Haar sign is asserted.

For the radius and Haar conventions see [the unique onset proof](25-UNIQUE_ANGULAR_RADIAL_ONSET.md) and [the positive-mass formula](28-POSITIVE_HAAR_MASS.md). Replay with `python 34-check-unequal-leg-cusp.py`.
