# Actual endpoint limits after the canonical wall-44 physical identity

The [exact wall-44 physical identity](CANONICAL_WALL44_OLDER_COMPONENT_IDENTITY.md) joins the actual canonical negative-phase minimum to the older physical minimum component. This appendix does not use the formal Watson saddle to identify the branch. Use the [older component theorem](../four_terminal_bridge/older_minimum_elliptic_tube_099615.md) and its [quantified monotonic endpoint](../four_terminal_bridge/older_minimum_global_ratio_monotonicity.md).

Use d=1−1/b, η=(1−2k)/d, k=t/(1+t), s=−ξ, q=(2−d)k and Δ=1−q=d(1/2+η−ηd/2). Older variables α,D coincide with d,η. The two complete unnormalized elliptic beta integrals are K_e,E_e, so γ=1−m=(E_e/K_e−Δ)/q. The exact polynomial row in the [older exact overlap replay](../four_terminal_bridge/terminal_overlap_pin_099615_replay.py) is F=−R, R=A+Lm, with
A=−4dη²+6dη−10η+1,
L=−6d³η²+28d²η²+5d²η−34dη²−19dη+d+12η²+14η−2.
The older pin inverse ([exact pin inverse](../../mixed-four-terminal/small-h-quantified-pin-inverse.md)) gives the rail 0<F<d/2 on this actual root, 1/6<η<13/50 and the exact normalizations
C=(K_e/π)(1−k)²(2−d)d² F,
K_a=32(1−k)² d² η Δ/√π,
s0=(3/32)[(12−2/η)/d−12+1/η+d(26η−36)−13ηd²],
χ=C√s0/K_a.
The first paragraph of the [quantified phase theorem](../../mixed-four-terminal/small-h-quantified-phase-saddle-0003.md) explicitly states s_sd/s0→1 and χ_sd→2/3 for the earlier sufficiently-small-h branch, and identifies it with the unique actual quantified graph for every 0<d≤.003 by membership and uniqueness. The .0010 extension joins this same graph by nested fences. The wall44 identity and older exact joined component thus allow use of these two limits for the actual canonical branch.

The old elliptic inequalities Lg−Δ[3+log(1/Δ)]≤K_e≤(Lg+Δ)/q and 2≤E_e≤2+Δ[2/q+log(1/Δ)/2], Lg=log(16/Δ), give K_e∼Lg, γ∼2/Lg. Since η is bounded, Δ is comparable to d and d=o(γ^N) for each fixed positive N. F=O(d), γ→0, and F(0,η,0)=−12η²−4η+1 imply η→1/6 by the unique zero on [1/6,13/50]. Write ε=η−1/6>0. Exactly A+L=8ε+12ε²+O(d), uniformly for η in its fixed compact rail. The equation R=A+L−Lγ=O(d), with L→2/3, gives 8ε∼(2/3)γ, hence γ∼12ε and K_e∼1/(6ε). It also gives d=o(ε^N) for all fixed N. Taylor-expand the explicit rational s0 at η=1/6: 12−2/η=72ε+O(ε²), giving s0∼27ε/(4d). Then s/s0→1 implies v=√(ε/(ds))→2/(3√3).

For the center shift, hold η fixed at its actual value and let d' range over [d/2,2d]. Uniformly there Δ'=1−q' is comparable to d'; log(16/Δ') differs from log(16/Δ) by O(1), and the same old elliptic inequalities give γ(d',η)∼12ε uniformly. For the exact derivative, m_q=(γ²−Δ'm²)/(2q'Δ'), and d' q_d'/Δ'→−1 uniformly. Therefore ∂log(d')m∼−(12ε)²/2 and
∂log(d') R=d'(A_d+L_d m)+L d' q_d' m_q∼−48ε²
uniformly on the whole interval. Terms involving d' or Δ' are o(ε²). This differentiation is of the exact elliptic expectation, not of a big-O remainder. Since R(d)=−F=O(d)=o(ε²), it gives R(d/2)>0>R(2d) eventually and a unique root d_c in this bracket. This is also the unique small-d zero at fixed η: m≥1/2 and m_q≥0 follow from the positive elliptic beta density; on e.g. 1/6≤η≤1/5,0<d≤.01 the exact polynomials give L>0, q_d<0 and A_d+L_d m<0 (A_d≤1.2 and L_d<−3), hence R_d<0. Thus d_c is the same zero referenced by the physical Watson coordinates. Integration of the uniform logarithmic derivative shows
log(d/d_c)=O(d/ε²)→0,
−R(d)∼48ε² log(d/d_c),
C∼(4/π)εd² log(d/d_c).
The signs agree: −R(d)>0 means d>d_c. Older χ→2/3, K_a∼8d³/(9√π) and s0∼27ε/(4d) give instead C∼32d^(7/2)/(81√(3πε)). Comparing the two exact normalizations yields
Θ=log(d/d_c)/(d_c/ε)^(3/2)→8√π/(81√3).
This proves both Watson limits for the actual connected minimum, with no claim about other folds or global zero counts.

The limit ε=0 here refers to the physical component matched to the older endpoint proof. It is not an extension of the new finite angular atlas's contraction boxes down to ε=0, nor a root classification outside this matched branch.
