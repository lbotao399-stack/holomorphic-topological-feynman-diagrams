# Two G inflections do not force four H roots: exact impulse exclusion

At the named actual finite separated pin b/a=11/10, t=b/c=93/100, the finite-part constant is strictly negative, the pushed phase density has exactly two sign changes, and the reweighted source G=e^(−ξ)H has **exactly two simple real inflections**. Nevertheless the original H has **exactly two simple real zeros**, not four. These strict properties persist on an open pin neighborhood. Unlike the earlier b=6/5 mass-dominance example, G'' really is positive somewhere here, so strict concavity is false: exclusion of extra roots instead uses a bound on the total upward recovery of G'. This is not a global exclusion of four H roots at other pins.

## Shape and a uniform positive-height bound for the density

Use the stripped pushed density ρ for the actual normalized mathcalH=E_arc of the finite rectangular source weights. Then G''=e^(−ξ)∫ e^(ξu) f(u)du/π, with f=(1−u)^2ρ. The previously certified all-pin two-turn theorem limits the density derivative to two zeros counting multiplicity. The rational signed numerator gives Z(.90)<0 and Z(.91)>0, while Z at the two endpoints is positive. Thus there are exactly two derivative zeros, the unique local maximum of the density lying in (.90,.91). Exact interval samples give ρ(.50)<0, .034<ρ(.90)<.036, and ρ(.96)<0. The constant C is negative below, so the density has exactly two sign changes; in particular its positive support is inside (.50,.96). On [.90,.91], the exact Bernstein positivity of ((1/4)²den² Y²−Z²) gives |ρ'|<1/4, where den is the signed rational derivative denominator. Hence globally ρ_+≤.036+(1/4)·.01<.04 by the unique maximum.

The exact density certificate evaluates the samples by changing x=1−z² to remove the endpoint square root, then enclosing the integral on 2,048 rational panels by interval Horner and directed integer square roots. The derivative bound and signs are exact rational polynomial certificates, not numerical samples.

## Forward impulse criterion

For any ξ≥ξ0>0, the fundamental theorem applied to the ordinary density formula for G'' gives
G'(ξ)−G'(ξ0) ≤ (1/π) ∫₀¹ (1−u)ρ_+(u)e^(−ξ0(1−u)) du
≤ M/(π ξ0²) when ρ_+≤M.
The first inequality integrates only the positive part of the density, dropping the factor 1−e^(−(ξ−ξ0)(1−u))≤1; the second extends the corresponding nonnegative integral to the positive half-line. This gives a separator preventing all later stationary points whenever G'(ξ0)<−M/(π ξ0²), without requiring negative curvature. At the named pin and ξ0=8, M=.04 yields the strict recovery cap <1/4800 using π>3.

The exact independent phase replay builds the actual finite rectangular weights at this fixed pin, removes a positive factor √L(0), and evaluates H, H',H'' at phase 8 with positive binomial/exp moments and outward tails. In the normalized H_scaled=mathcalH/√L(0) it gives
H_scaled(0)>.0016,
H_scaled'(8)−H_scaled(8)<−.21,
H_scaled''(8)−2H_scaled'(8)+H_scaled(8)>.004.
Also C<0 follows from the exact series ratio at q=1953/2123: the polynomial A+B m in the established finite-part reduction exceeds .002. The signs are certified by the actual rectangular coefficients and exact series (321 binomial terms at q<.93 and exponential through degree 80, with geometric remainder). Since √L(0)>7/2 and e^8<3000 (elementary positive series with geometric tail), the middle inequality gives actual normalized G'(8)<−.00024, strictly stronger than the recovery cap. The last gives G''(8)>0.

## Global phase conclusion at this pin

The weighted integrable density has exactly two sign changes, and is negative at both exposed endpoints in the sign sense. Therefore by the established Laplace variation theorem G'' has at most two real zeros counting multiplicity, is negative on both tails, and is positive at phase 8. It has exactly two simple inflections, one on each side of 8, with G'' signs negative–positive–negative. As ξ→−∞, G'>0 because H(−s)∼C/s for C<0 (with its controlled derivative). Until the first inflection G' decreases strictly. It must already be negative at that inflection because thereafter it increases until 8, where it is negative. Thus G' has exactly one zero before that first inflection, and none between it and 8. The integrated recovery inequality excludes any zero thereafter, even through the remaining positive curvature. Hence G has exactly one maximum. H(0)>0, but its two actual tails are negative, so it has exactly two distinct simple real zeros. Strict inequalities, uniform endpoint signs, exact two-turn constraints and the same impulse inequality persist on a sufficiently small pin neighborhood. This is a scoped obstruction to four roots despite attained transform sign variation, not a general impossibility result.

Replay with `python mixed_four_terminal_two_inflections_density_replay.py` and `python mixed_four_terminal_two_inflections_source_replay.py`.
