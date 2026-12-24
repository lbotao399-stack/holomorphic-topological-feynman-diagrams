# True conditional cusp suppression and signed limit for K5

Fix a mode k≥0 and j=k+1. This is about the actual permutation-averaged signed score, not the previous coarse hinge. Near comparable common axial pins s_i=δ ξ_i, the conditional angular signed regular contribution is strictly negative at leading order. Its absolute positive and negative score envelopes nevertheless have scale δ²/log³(1/δ). No numerical workload or new whole-period bound is used.

Use the effective independent site pin from the preceding reduction. Let c_i=sech t_i, b_i=tanh t_i, L_i=log[(cosh s_i+1)/(cosh s_i−1)]. At fixed axial s_i≠0, its height probability density is
 p_i(t_i)=c_i²/[L_i(cosh s_i−b_i)].
The symmetric centered profile equals the product of these effective profiles times sqrt(c_1 c_2 c_3). Thus the unscaled conditional regular score is
 Q(s,t)=− exp(−j L_true) sqrt(c_1 c_2 c_3) Σ_i B_i U_i,
with all B_i and U_i the actual physical half-edge coefficients and centered E−A scores. The overall constants for mode k and the permutation average are positive and may be restored afterwards.

## Uniform lifted conditional cap

Let A=max s_i−min s_i≤1, M=max t_i−min t_i. Every |U_i|≤(9/8)A² exp(3A/2), by comparing each cosh-minus-one and using its quadratic remainder bound; replacing by any larger universal coefficient here is harmless. The exact Fermi metric gives L_true≥2M. The upper half-edge phase and exact side law give
 sqrt(prod c) B_i ≤ J_k(0) sqrt{2(cosh d_i−b_j b_l)}
                 ≤ J_k(0)[e^(1/2) A+2e^(−(t_j)_+)+2e^(−(t_l)_+)].
For the last step, cosh d_i−1≤A²e/2; if both heights are nonnegative, 1−b_jb_l≤2e^(−2t_j)+2e^(−2t_l), and if either is negative then the right exponential sum already absorbs sqrt(2(1−b_j b_l))≤2.

Now p_i(t)≤2/L_i everywhere; on t≤0 it is at most sech²t/L_i. If h is an anchor height index, then M≥(|t_l−t_h|+|t_m−t_h|)/2. Thus integration of exp(−2jM) against the two non-anchor height densities is at most 16/(j² L_l L_m) uniformly in t_h. Also ∫p_h(t)e^(−t_+)dt≤3/L_h by separately integrating positive and negative halves. Combining these bounds over the three marks yields, for an explicit constant depending only on k,
 E_s |Q| ≤ C_k A² [ A/L_min² + 1/(L_1 L_2 L_3) ].
For example C_k=3(9/8)e^(3/2)J_k(0)·max(16sqrt(e),192)/j² is sufficient. This is a genuine uniform lifted gain over the coarse hinge at the common axial pin: relative to A² the whole height conditional charge tends to zero as all s_i→0. It uses the true moving exterior and actual centered scores, rather than a placement supremum. It does not require comparable pins for the bound itself.

## Signed leading coefficient for comparable pin rays

Let s_i=δ ξ_i, where each ξ_i is a fixed nonzero finite number and the span of the ξ's is nonzero. Write d_i^ξ=|ξ_j−ξ_l| and X_i^ξ=ξ_i−(ξ_j+ξ_l)/2. At each fixed finite height triple,
 U_i/δ² → q_i(ξ)=(5/8)(d_i^ξ)²−(1/2)(X_i^ξ)²,
 D_i → |t_j−t_l|, L_true → 2M,
 L_i p_i(t_i) → 1+tanh t_i.
The lift is justified in L1, not merely pointwise. After multiplying the expectation by Π L_i and dividing by δ², the A term in the preceding bound is O(δ log(1/δ)), since all three L_i are comparable. Each localized e^(−t_h,+) term has an integrable dominating function: bound L_i p_i by 2 on nonnegative t and by sech²t on negative t, retain e^(−2jM), and use one seed height and two integrable relative heights as above. Compact convergence and this tail decomposition prove dominated convergence in the split sense, also uniformly in any compact ray family with min |ξ_i| and axial span bounded below.

The limiting height density Π(1+b_i), the phase exp(−2jM), and all centered factors are symmetric under every site permutation. The integral of each mark's positive multiplier B_i^0 sqrt(prod c) is therefore the SAME number P_k>0, independent of ξ. Consequently
 lim_(δ→0) (Π L_i)/δ² · E_s[Q]
    = −P_k Σ_i q_i(ξ)
    = −(P_k/4) Σ_i (d_i^ξ)² <0.
The last equality follows from Σ_i(X_i^ξ)²=(3/4) Σ_i(d_i^ξ)². Hence after integrating all heights, the true conditional regular contribution on every such pin ray eventually has strict negative sign. This alone is not a global sign or an explicit finite-radius sign without additional quantified remainders.

The coefficient P_k itself has a simple positive two-dimensional exact target. In v_h=e^(2t_h), (1+b_h)dt_h=dv_h/(1+v_h). For the two unmarked heights write 0<b≤a for their ordered v-values. The marked v integrates exactly through its three positions relative to b,a, yielding
 I_j(a,b)=∫_0^b (v/a)^j dv/(1+v) + (b/a)^j log[(1+a)/(1+b)]
           +∫_a^∞ (b/v)^j dv/(1+v).
For integer j both remaining 1D primitives are rational/logarithmic. The common marked coefficient is
 P_k = 4∫_(0<b≤a<∞) sqrt(a) J_k(b/a) I_j(a,b)
                /[(1+a)^(3/2)(1+b)^(3/2)] da db.
The factor four comes from the two unmarked orders and the explicit normalized half-edge profile. This is a structural exact representation, not an arithmetic or evaluated-value claim.

## Sharp obstruction to any stronger absolute scale

The log-cubed gain is sharp for an angular POSITIVE PART, despite the negative signed limit. For ξ=(2,1,3), the middle axial site's q is 5/2 and the other two q's are −1/2. Fix t=(−log4,log4,log4). At δ=0 both extreme-mark multipliers coincide and the middle/outer ratio is J_k(1)/[4J_k(4^(−4))]≤1/4. Therefore the regular signed limit at this individual finite height tuple has strictly positive score. This persists on a compact open height box of positive measure, where each L_i p_i tends to a strictly positive function. The positive conditional charge is at least a fixed positive constant times δ²/(Π L_i), matching the upper scale for these rays. In particular the negative total angular coefficient is a genuine permutation-integrated signed cancellation, not a pointwise no-positive-charge fact. No whole K5 period or later asymptotic term is inferred.
