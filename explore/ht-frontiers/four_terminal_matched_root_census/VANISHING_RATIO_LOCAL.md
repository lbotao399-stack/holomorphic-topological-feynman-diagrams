# Vanishing matched ratio: born positive root has a universal −1/2 phase offset
Let ε=η−1/6→0+, r=r_ε exact born small limiting J zero, λ=δ/r→0 with no further relative rate condition. There is a unique simple actual positive root in every fixed multiplicative neighborhood of 1/λ, and it obeys
ξ_born = 1/λ − 1/2 + o(1).
That phase diverges while its scaled phase ρ=δξ tends to zero with ρ/r→1. The separate old positive root persists at order 1/δ from the uniform far-right theorem, so the two are distinct. On each bounded original-phase compact, the amplitude has negative sign for sufficiently small ε; the born root has no bounded phase remnant. This does not count other divergent real phases and does not extend the compact-λ full-axis inventory by assumption.

## Finite-part side: λ≥ε²
Let w=λξ and restrict w to a fixed positive compact containing 1. Then ξ of order 1/λ is at most polynomial in ε^-1. The normalized finite-part formula is
πG/(δ² F B)=γ−log λ+K(ξ)+o(λ),
uniformly on this window and after one log-ξ derivative. Here B=−6aε, F=(1−e^−ξ)/ξ, and the limiting-root calibration error is O(r/ε²). The finite-part remainder after dividing by F B is bounded by δ(1+ξ)^m(1+log(1/δ))/ε, with a fixed m, by the polynomial kernel bound in the positive-phase bridge. Since δ=λr, λ≥ε² and log(1/δ)=O(1/ε) on this side, that error and its derivative are even o(λ^N) for any fixed N.

The exact matched phase function has the refined positive-tail expansion
K(ξ)=−log ξ−γ−1/(2ξ)+O(ξ^−2),
with first log derivative termwise. To see this, set y=1−x in its exact formula, so x^(3/2)R_ξ(x)=√(1−y)(e^−ξy−e^−ξ)/(1−e^−ξ). Subtract the simpler integral ∫₀¹(e^−ξy−1)/y=−log ξ−γ−E1(ξ). The remaining nonexponential term is ∫₀¹[(√(1−y)−1)/y] e^−ξy dy with boundary value −1/2 at y=0; its Laplace expansion is −1/(2ξ)+O(ξ^−2). The e^−ξ correction already has vanishing numerator at y=0 and costs only O(e^−ξ log(1+ξ)), with polynomial losses after differentiation. Therefore the root equation on the window is −log w−λ/(2w)+O(λ²)+o(λ)=0. Its derivative in log w is strictly negative; opposite fixed faces isolate the sole simple root, log w=−λ/2+o(λ).

## Scaled side: λ≤ε²
Let ρ=r w, again w in a fixed compact positive window containing 1, and p=δ/ρ=λ/w. The [exact two-order finite-δ comparison](../FOUR_TERMINAL_JOINT_CORNER_FINITE_RATIO_DISPLACEMENT.md) gives
I_δ−I=C1 p+C2 p²+O(p³+δ(1+log(1/ρ))+poly(1/p)e^−1/(2p)(1+log(1/ρ))),
with its first log derivative, C1=3aε and C2=(3/4)aε. On this window the remainder beyond C1 p is o(ελ) uniformly even for arbitrarily tiny λ: the polynomial jet term has p³/(ελ)=O(λ²/ε)→0, the δ term gives O(r/ε²), and the exponential term is negligible uniformly for p=O(λ)≤C ε². The logarithm here is log(1/ρ), not log(1/δ).

Moreover the limiting profile slope satisfies ∂_(logρ)I=6aε+O(r poly(1/ε)) uniformly on the window. From I=−(2η+1)m0[A+2Bh]/4, its key product uses B=6ε+O(r), m0=2/a+O(r/ε), and ρ h′=−a/2+O(r poly(1/ε)). The last estimate follows from ρ m1′=−1+O(r log(1/r)) and ρ m0′=−ρ m1, using the exact subtracted moment estimates from the flat onset proof. All other differentiated polynomial or prefactor terms cost exponentially small r times powers of 1/ε. This more precise slope is essential: C1 is exactly half of 6aε, not merely asymptotically proportional before errors are compared to λ. At w=1, I(r)=0 exactly, so Iδ(r)=3aε λ+o(ελ). Opposite faces and uniformly positive log slope (finite-δ derivative perturbation o(ε)) give unique simple local root. The log mean value theorem yields log w=−λ/2+o(λ). The two split regimes agree at their common boundary because they isolate one simple root in the same scaled w=λξ window. Exponentiating and dividing by λ gives the claimed uniform −1/2 offset.

For bounded original ξ, the fixed-phase finite-part bracket is γ−log λ+K(ξ)+O(r/ε²)+O(δ[1+log(1/δ)]/ε), uniformly. The errors tend to zero even if λ decays faster than exponentially, and −log λ→∞. Since B<0 and the normalizer F>0, this gives strictly negative amplitude throughout every fixed ξ compact. The older full-axis census is not used in this adjacent regime.
