# Quantitative high-frequency decay at actual scaled width with Lipschitz core profiles

**Later exact result.** For this particular graph, [the full cutoff-removed finite-width response](SIMPLE_PROFILE_EXACT_FINITE_WIDTH.md) equals the localized kernel for every core width below the anchor height. The bounds below remain valid but are not the strongest result for this topology; the exact theorem does not apply at finite Schwinger cutoffs.

For the named noncollapsed simple K4-plus-outer-triangle physical graph, keep the fixed source and fixed D/N assignment, even core marker profiles supported in [−δ,δ] with sup norm at most one and equal to one at zero, and the scale family δ/A=ρ<1. Assume now that the four **actual core profiles in dimensionless position** are Lipschitz, with finite sum of Lipschitz constants L_ρ (scaled tents are examples, with L_ρ=4/ρ). Then for the true joint-cutoff-removed profile multiplier, in the normalization of [SIMPLE_PROFILE_MELLIN_INVERSE.md](SIMPLE_PROFILE_MELLIN_INVERSE.md),

    |m_ρ(ξ)| ≤ C (1+L_ρ) (log |ξ|)^8 / |ξ|       for |ξ|≥e²,

with C a finite constant depending only on the fixed graph and source, not on ξ, ρ, or the specific core profiles beyond their sup bounds and L_ρ. This is a rate for the **actual finite-width multiplier**, not a localized approximation. It is an upper bound only, not a leading term, high-frequency nonzero lower bound, or inverse estimate over the full line. No such quantitative rate is asserted here for arbitrary non-Lipschitz continuous marker profiles.

## Free affine charts and a one-coordinate Mellin integration by parts

Use the atom-free theorem [SIMPLE_PROFILE_FINITE_WIDTH_NO_ATOMS.md](SIMPLE_PROFILE_FINITE_WIDTH_NO_ATOMS.md): pinned-zero terms are absent and the grouped rooted singleton atom cancels exactly. Every remaining chart has a free high coordinate X=u/A affine in the Gaussian pivots y,

    X=b0+Σ b_i y_i,      |b0|≤1.

At fixed retained ratios and affine amplitudes, each b_i is either zero or an inverse signed incidence entry (±1 or ±1/2) divided by its high amplitude a_{p_i}. Pick a nonzero coefficient b_j of largest absolute value. Then

    |X/b_j| ≤ 2 a_{p_j}+sqrt(n)||y||,
    |X| ≤ 1+sqrt(n)||y|| max_high a_p^−1.

The first inequality uses |1/b_j|≤2a_{p_j} and all coefficient ratios ≤1. The chart integral with probe |X|^(iξ) is, up to fixed orientations and signed fractions, ∫|X|^(iξ) F(y)dy, with F equal to its Gaussian times a polynomial-in-y chart coefficient and four bounded marker factors. For ξ≠0,

    ∫ |X|^(iξ) F dy
      = −(iξ)^−1 ∫ |X|^(iξ) [F+(X/b_j)∂_j F]dy.

To justify this despite the singular logarithm, hold the other y coordinates fixed, split the integral at X=0, and apply classical one-dimensional integration by parts on |X|>ε. The derivative identity follows from d log|X|/dy_j=b_j/X. The boundary term has an explicit X factor and tends to zero; the infinite endpoints are Gaussian damped. The marker compositions are Lipschitz and hence locally absolutely continuous in y_j. The absolute estimates below justify passing to the limit and Fubini over the other pivots. No derivative of the broad probe profile has been taken.

## Uniform fixed-time cost of the derivative

The real Gaussian is exp(−Q) with Q=Σ w_e² and every derivative ∂_j w_e bounded by a graph constant. Therefore |∂_jQ|≤C sqrt Q. Gaussian absorption controls this factor, as well as the finite-degree real wedge coefficient and its y_j derivative, with constants independent of the high amplitudes. After taking positive Gaussian fractions one retains an integrable spatial Gaussian and the same affine-amplitude Gaussian exp(−c||a_D||²) with a fixed c>0, by the prior real coercivity argument. The factor X/b_j in a Gaussian or polynomial derivative costs at most the displayed 2a_{p_j}+sqrt(n)||y||.

When the derivative hits a marker at site i, the coefficient of y_j in that marker's dimensionless coordinate is an inverse-incidence entry divided by **the same** a_{p_j}, bounded by 1/a_{p_j}. This matters: multiplying by X/b_j yields a cost at most 2 L_ρ |X|, not two independent worst-case factors for time. Hence every differentiated product is bounded in its integrated spatial absolute value by the common positive time majorant times

    C(1+L_ρ)(1+max_high a_p+max_high a_p^−1),

absorbing the remaining ||y|| factors into the Gaussian. The undifferentiated integral is bounded by the same time majorant without the last time factor. The sum of absolute such majorants is finite over the exhaustively ordered/folded affine charts; one may explicitly take integrable Gaussian factors in the selected amplitudes and bounded coefficients in the retained ratio variables. All these estimates apply after the joint limit and require no bounds on how epsilon tends to zero.

## Tradeoff gives log^8/|ξ| rather than a fixed fractional exponent

Take the smaller of the undifferentiated bound and the integration-by-parts bound, then use min(1,x)≤x^β for 0<β<1. The positive amplitude moments a_p^β are estimated by the first selected affine amplitude times the inverse product of intervening retained ratios, and inverse moments by the last selected affine amplitude and later retained ratios, as in the low-frequency moment proof. Exactly d≥1 affine amplitudes occur on each nonzero free-u chart here (the total rooted collapse is unsupported), so the number of retained ratios is at most E−1−d≤E−2. Each inverse-power integration costs at most (1−β)^−1. The extra distinguished amplitude inverse moment costs at most another constant times (1−β)^−1, by splitting a<1 and a≥1 in ∫a^−β exp(−c a²) da. For positive powers use a^β≤1+a, with no β-dependent cost. Sums of powers can be separated by subadditivity at β≤1, so there is no product of incompatible high-amplitude extremes.

All other factors can be bounded independently of β∈(0,1), and (1+L_ρ)^β≤1+L_ρ. Summing the charts gives

    |m_ρ(ξ)| ≤ C (1+L_ρ) |ξ|^−β (1−β)^−(E−1).

Here E=9. Choose β=1−1/log|ξ| for |ξ|≥e² to get exactly the claimed log^8/|ξ| rate, absorbing e into C. This argument relies on the established removal/cancellation of pinned u charts; a surviving atom would have no such IBP coordinate and would invalidate the rate.

The genuinely localized symbol behaves as i/ξ at large ξ, but that is not substituted for the actual symbol here. The result merely gives a rigorous almost-inverse-frequency upper bound in the Lipschitz class. The exact identity and Gaussian-model replay are in [the checker](check_simple_profile_mellin_high_decay.py).
