# Bounded odd-marker stability for ungated ND: B≥32A, no lower old1 ratio edge

This strengthens the uncut all-eight ND/NND small-ratio theorem in MIXED_EAR_UNCUT_ND_LOW_RATIO_COMPARISON.md and MIXED_EAR_UNCUT_ND_OPPOSITE_CHORD_ADDENDUM.md. No conductance data or projection is changed. The marker condition is strictly broader than using B tanh at B=2^128A on an annulus.

**Statement.** Keep the two odd sites and the original exterior tent. Let positive old0 support lie in [m,M] with 0<m≤M<A, and choose an even nonnegative nontrivial old1 bump supported in |x1|≤m·2^-12. The old1 support may include zero. At the ear use any bounded odd marker h with even derivative H=h′, H(0)=1, 0≤H≤1, and H′ Lipschitz with constant ≤2L/B² for some L>0. If **B≥96√L M**, all eight actual ND/NND core labels have their same strict relative sign ab, with no conductance gate. Their DDN exterior reversals have opposite sign. On the original positive old0 support [A/4,A/3], it suffices to take B≥32√L A and allow old1 support |x1|≤A/16384. The density has pure ND cancellation exactly at w=0, but is strictly signed for every 0<w≤2^-12. No assertion is made about arbitrary ratio, opposite-chord DN signs, or odd markers on other graph sites.

Examples with L=1 include h(s)=B tanh(s/B), h(s)=B arctan(s/B), and h(s)=∫₀ˢ exp[−(v/B)²]dv. Their derivatives are even, between zero and one, and direct second differentiation of H gives |H″|≤2/B². In particular the numerical threshold for the tanh family improves from 2^128 A to 32A.

## Folded error retains its w² factor

Write x=|x0|>0, w=|x1/x0|, v the Gaussian radial variable in the old normalization, and r the ear conductance divided by the ordinary hol terminal conductance of the old shape. Let θ∈[0,1] be the ear split. The two pure back images have means m_±=x(1−θ±θ w), and the same passive Gaussian variance b²/2=x²θ(1−θ)/(2vr)≤x²/(8vr). Put
  δ(m)=1−E[H(m+bY)],   Y with density exp(−Y²)/√π.
The evenness of H, H(0)=1 and the Lipschitz condition imply
  0≤δ(m)≤(L/B²)(m²+b²/2),    |δ′(m)|≤(2L/B²)|m|.
For the second statement subtract E H′(bY)=0 before applying the Lipschitz bound. This permits differentiation under the Gaussian (H′ grows at most linearly). On w≤2^-12, |m_±|≤5x/4, so δ(m_±)≤L(x/B)²[2+1/(8vr)]. The mean-value estimate of their difference is ≤5L(x/B)²w, since |m_+−m_-|≤2xw and |m|≤5x/4 throughout.

The exact folded ND correction is the covariance difference times the ear difference. The perturbation of the latter, when replacing linear H=1 by actual H, is precisely the difference of the two ear phases times δ(m_±). Its modulus is at most
  L(x/B)² w (8vr+6) exp[−vr(1−w)²].
Indeed the phase difference is at most 4vrw times this Gaussian; combine this with the δ maximum and the mean-value δ difference. The covariance Gaussian difference independently costs ≤4|c|vw exp[−v A_*], where A_*=min(A_+,A_−) and c is its covariance coefficient (c=1−q in E; c=d/α in either mixed chart). Therefore the finite physical marker error is O(w²), uniformly even at w=0. This is the key improvement over bounding the four rays separately.

## Uniform explicit constants

Use κ=2047/2048, so 1−2w≥κ and κ^(-3)<1003/1000. In either mixed chart, T=A_*+r(1−w)²≥κ(1+r). The absolute Wick polynomial is bounded by 1+λ_eff v with λ_eff≤2T: for P, λ_eff=2(a−1)w²; for R it is 2(a−1), using the already proved covariance identity. The exact inner v error integral is bounded by
  48Γ(5/2) r T^(-5/2)+24Γ(3/2) T^(-3/2).
This follows by integrating v^(-1/2)·v(8vr+6)(1+2Tv). The r measure is r^(-1/2)/(1+r)^5, so its two Beta constants are B(3/2,6)=512/9009 and B(1/2,6)=512/693. The shape factor is K√R_nat/α×|c|; its positive sourced majorant has integral J_abs<1/100 from the existing portable replay. We may even **discard** the 4/5 source-split improvement for the bounded-marker error. The physical prefactor is 1/π^(3/2); the covariance exponential bound supplies the factor four separately. Consequently for either mixed branch the error coefficient in units L(x/B)² w²/x is bounded by
  (κ^(-3)/(100π)) [144·512/9009 +48·512/693] < 3/20.
This estimate does not use any new native interval run and is uniform over the old uncut time law.

For E there is no Wick factor, and T≥κ(1+q+r) with c=1−q. The physical prefactor is 1/(3π^(3/2)), and the two Gamma constants without Wick are 8Γ(5/2), 6Γ(3/2). Using |1−q|≤1+q in the positive Dirichlet integrals gives respectively Q1≤20π/9009 and Q0≤20π/693. For example the untilted Dirichlet means of q are both 3/7, so multiply the integrals without |1−q| by 10/7. Thus in the same units the active error is bounded by
  κ^(-3) [160/9009+80/693] < 7/50.
It follows that total physical error of E±2P or −E±2R is <(1/2) L(x/B)² w²/x. All the bounds are over the full old conductance domain and do not depend on w being bounded away from zero.

The prior exact linear limit comparison gives a gap >2^-15 w²/x on every 0<w≤2^-12, since only the former absolute marker error required an inner edge of the ratio band. Under B≥192√L M and x≤M, the new error is ≤w²/(73728 x)<2^-16 w²/x. Thus every physical named density has strict sign relative ab throughout the whole low band. Its value at w=0 may be omitted (a set of zero marker measure); an even smooth nonzero old1 bump containing zero is permissible and still integrates a strict sign. The two odd sites and the exterior-face geometry remain exactly as in the previous audit. This is a condition on a broader class of **actual finite profiles**, not on the linear limiting one.
