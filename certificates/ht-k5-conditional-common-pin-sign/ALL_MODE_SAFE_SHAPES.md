# A true-shape deletion mask valid for every mode

The existing physical permutation identity gives a nonpositive regular score on any invariant shape where all actual B coefficients have ratio at most two. This note derives two mode-aware refinements, including one by true side lengths alone that simultaneously certifies the complete mode sequence. It does not rerun any mesh or alter a numerical endpoint.

## Sharp uniform all-mode ratio

For D_+≥D_->0, write m_+=e^(−2D_+)≤ m_-=e^(−2D_-). In the positive beta kernel, the ratio J_k(m_+)/J_k(m_-) is the expectation of sqrt[(1−m_+w²)/(1−m_-w²)] under the actual positive law proportional to w^(2k)sqrt[(1−w²)(1−m_-w²)]dw. The function of w² is increasing, so the ratio is monotone in k and at most its value at 1. The probability laws concentrate at w=1 as k→∞ (compare mass below w=1−ε to an interval strictly closer to one); the ratio tends to its endpoint bound. Therefore
 f_k(D_+)/f_k(D_-) ≤ e^((D_+−D_-)/2) sqrt[(1−e^(−2D_+))/(1−e^(−2D_-))]
                   = sqrt[sinh D_+/sinh D_-],
uniformly in every mode, with sharp limit in k. A zero side is not in this uniform ratio test.

Let D_i denote the true side opposite mark i, and for marks i,j let h be the remaining mark, so the actual height contrast satisfies |t_i−t_j|≤D_h. Then
 max(B_i/B_j,B_j/B_i) ≤ sqrt[exp(D_h) sinh(max(D_i,D_j))/sinh(min(D_i,D_j))].
It is sufficient to require each of these three squared right sides ≤4. This is a permutation/anchor-invariant true-shape owner that needs NO absolute transverse restriction, no geometry/orientation supremum, and applies to all modes on the same shape. The previous axial P≥2N theorem makes the actual regular orbit score nonpositive on this shape. E.g. for every true triangle with sides in [log2,log(5/2)], the strongest right-square bound is (5/2)·(21/20)/(3/4)=7/2<4. This positive-measure shape range works simultaneously for all k even though the earlier coarse k1 derivative criterion would not certify its full extent. For the full j^5-weighted difference the established absolute convergence permits using the per-mode nonpositive property on this invariant mask.

## Sharper finite-mode derivative, with exact integrable formula

The exact beta derivative satisfies ∂_D J_k(e^(−2D))≤m/(2k+3) (pointwise sqrt ratio ≤1). Concavity in m gives J_k(m)≥m J_k(1)+(1−m)J_k(0). Define η_k=J_k(0)/J_k(1)−1 with J_k(0)=π Cat(k)/4^(k+1), J_k(1)=2/[(2k+1)(2k+3)]. Then
 ∂_D log f_k(D) ≤ 1/2+(k+1/2)m/[1+η_k(1−m)].
The derivative is also ≤(1/2)coth D from the elementary pointwise m/(1−m) bound on ∂_D log J, and rises with k by monotone beta covariance. The finite-mode log ratio bound is thus the min of the uniform sinh bound and
 (D_+−D_-)/2 + (k+1/2)/(2η_k) log{[1+η_k(1−e^(−2D_+))]/[1+η_k(1−e^(−2D_-))]} .
The eta-zero case is interpreted by continuity; for all physical nonnegative integer k it is strictly positive. Directed rational evaluation of these elementary functions on true-side box endpoints gives one mode-specific safe mask, with the other side D_h bounding geometry, instead of using the same worst Dmax at every pair. For a sum of finitely many modes the strongest admissible monotone ratio is also controlled by its largest mode index.

## Correct owner and limitation for the current whole bound

For any separate k2 (or later mode) old positive cubature, deleting a subset of old boxes entirely inside this true-shape negative owner is valid without replaying or altering any other mode. The complement is covered by all undeleted old boxes. One may also use this mask conceptually on modes k≥7, but cannot debit any numerical full-tail unit without a separately matched positive envelope integrated on Q^c; the previously certified analytic whole tail was not assembled from owned cubature boxes.

There is a further exact barrier to a whole sign via these OTHER-mode deletions alone, holding the previously accepted k0/k1 suppliers fixed. Even discarding every positive upper charge for k≥2 as if those exact contributions vanished, the remaining accepted k1 directed positive upper is above .0049 before its modest .0000161 deletion. The k0 budget upper contributor is greater than −.1/120 because its reserved canonical A0 cap is >1.30 (whole A cap 1.3248 minus verified k1..6 lower reservations <.02) and the held E0 lower is <1.40. Thus the remaining upper budget would still be positive by more than .004 even in that hypothetical zero-charge scenario. This is an upper-ledger obstruction only, not a positive lower for the true period. The extension gives valid additional local deletions, but cannot on its own force the desired global sign. No mesh or endpoint has been changed.


The exact axial score inequality P≥2N is proved and independently replayed by [the compact balance certificate](ht_mixed_K5_EA_compact_sharp_orbit_balance.md); run `python3 ht_mixed_K5_EA_compact_sharp_orbit_balance.py` to check its rational polynomial identities. The mask in this note is analytical only and has not been used for any further numerical debit.
