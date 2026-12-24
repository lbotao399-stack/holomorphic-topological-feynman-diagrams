# Exact constant null and a simple finite-width Mellin zero at the origin

**Later exact result.** For this particular graph, [the full cutoff-removed finite-width response](SIMPLE_PROFILE_EXACT_FINITE_WIDTH.md) equals the localized kernel for every core width below the anchor height. The bounds below remain valid but are not the strongest result for this topology; the exact theorem does not apply at finite Schwinger cutoffs.

Use the simple K4-plus-outer-triangle named physical graph, fixed reference source, and bounded continuous even core marker shapes scaled to δ=ρA, δ<A. The broad site u is the only noncollapsed profiled site in the localized quotient. In this setting:

1. The constant broad profile has **exactly zero response at any fixed core-marker width**, indeed at every paired rectangular time cutoff in the full-real signed representatives. Thus the actual finite-width Mellin multiplier satisfies m_ρ(0)=0.
2. At ρ≤10^-76 that zero is simple, with m_ρ'(0)=i μ_1(ρ), a real normalized logarithmic first moment satisfying |μ_1(ρ)−1|<0.004.
3. At ρ≤10^-80 one has |m_ρ(ξ)|>0.55|ξ| for 0<|ξ|≤1/8. Combined with the previously certified multiplier band, there are no other real zeros for 0<|ξ|≤10^6 at these widths.

The multiplier represents the **actual** normalized physical response after joint Schwinger cutoff removal at a fixed scaled width, with orientation as in [SIMPLE_PROFILE_MELLIN_INVERSE.md](SIMPLE_PROFILE_MELLIN_INVERSE.md). No behavior in the unproved higher-frequency zero region is implied, and the no-bounded-full-inverse result still holds.

## Exact constant-mode cancellation before time-cutoff removal

In every folded full-real signed representative integrate the passive ear's interior real coordinate u first. The two times t1,t2 are the edges r→u→0; put s=t1+t2, α=t1/s. The real heat paired pushforward of [PASSIVE_EAR_ERFC_REPLACEMENT.md](PASSIVE_EAR_ERFC_REPLACEMENT.md) has H=√π and M=0 when g_u≡1. Thus it is independent of the split angle and has no split-angle differential. The old-core profiles may be arbitrary fixed functions independent of u; they are unaffected by time-split exchange. The ordinary hol graph also depends on the ear only through s because u has zero hol divergence. The Gaussian hol determinant and all other real factors are unchanged as split varies at fixed s.

On a lower facet whose fixed time is outside t1,t2, the full reduced differential form has a split tangent vector in its kernel and hence contributes zero. The two remaining lower facets, t1=ε and t2=ε, are exchanged by swapping the two ear times. Their reduced integrands agree because both are pullbacks of the same expression in s and the other variables. The exchange reverses the ambient time orientation, hence their inward-face contributions cancel. The paired rectangular upper bounds are crucial for identical domains. This also holds in each path image sign separately, since its effective endpoint difference is independent of the split. The original global real time-slot conversion is one common factor and does not affect zero. Physical even-profile folding gives the stated full physical identity. This argument uses full real coordinates after folding; it does not assert cancellation of each original positive orthant separately. Taking the joint cutoff limit gives total mass zero, and the already proved atom cancellation means no mass at 0 need be subtracted in passing to the Mellin multiplier.

## Absolute log moments on the remaining free-u charts

Use the affine chart notation from [SPARSE_MARKER_FRACTIONAL_WIDTH.md](SPARSE_MARKER_FRACTIONAL_WIDTH.md), with E=9,n=5,h=4 (real time slots), B=323,H=36288. The full low K4 term is exactly the known localized profile measure at every δ, because its four marker profiles already evaluate at zero in that chart. Every other retained chart with u forced to the anchor or zero cancels/is absent by [SIMPLE_PROFILE_FINITE_WIDTH_NO_ATOMS.md](SIMPLE_PROFILE_FINITE_WIDTH_NO_ATOMS.md). The remaining terms have freely variable u/A and at least one free marker. They give the finite-width minus localized measure, signed. Let ω be the positive sum of absolute term densities on these free-u charts before imposing marker supports; use the same termwise source majorants for the following two estimates. The fractional marker bound (θ=19/20) gives retained total absolute error mass ≤10^59 ρ^(19/20) in **physical** normalization. All broad profile probes are applied to the pushforward of this measure, not included in ω.

At fixed retained ratios and amplitudes, the free coordinate has a form u/A=c+Σ_j c_j y_j/a_{p_j} over high real pivots, where |c|≤1, |c_j|≤1, and at least one |c_j|≥1/2 by the inverse signed incidence minor. For β=1/2 and X=|u|/A, the following elementary conditional estimates provide integrable real-coordinate moments:

* Positive half-moment: X^β≤1+Σ_j |y_j|^β a_{p_j}^(-β). The inverse amplitude is at most a_{i_d}^(-1) times a product of retained later inverse ratios, by comparing to the **last** selected affine slot. Thus the extra Gaussian polynomial factor is at most (n+1)(1+||y||) and the extra amplitude factor is at most 1+a_{i_d}^-β.
* Negative half-moment: condition on all y except one high coordinate with |c_j|≥1/2. Completing the square in the final Gaussian factor gives a normalized conditional density ≤2√(En). For any conditional center, splitting its translated variable at distance one gives E X^-β ≤ (2a_{p_j})^β [1+4√(En)/(1−β)]. Compare a_{p_j} to the **first** selected affine amplitude times retained inverse ratios as in the marker bound. Thus the extra amplitude is a_{i_1}^β. The bound holds despite the conditional center depending on other y values.

Use the previously separated Gaussian factors: one to absorb the old degree m=h−d polynomial in y and the extra degree at most one above, one for affine amplitudes, one for the conditional spatial expectation. Each retained ratio with exponent β costs at most two. The distinguished affine factor with either half moment (or a constant) costs at most 6 ceil sqrt B+2B+2: bound ∫a^β by ∫(1+a), and bound ∫a^-β on (0,1) by two and elsewhere by the ordinary Gaussian mass. Other affine integrals cost 2 ceil sqrt B. These estimates are uniform in the cutoff limit and all marker tents, and do not require marker clipping in this moment bound.

For reproducibility the resulting exact bound for ∫(X^β+X^-β)dω is no greater than a constant M with the following factors. Let c(x)=ceil sqrt x and m=h−d. Set

    M0=2^E E! 2^h binom(E−1,h) h! H^h 3^n (2c(E))^n
         · [n+1+2(1+8c(En))],
    Md=binom(E−1,d)binom(E−1,m) 2^d (2c(nE))^m
         · 2^(m+1)(1+c(2(m+1))^(m+1))
         · (2c(B))^(d−1)(6c(B)+2B+2) 2^(E−1−d),
    M=M0 max_{1≤d≤h} Md.

Here the column Hadamard count is the same as the sharpened marker bound. The factor n+1 accounts for the positive-moment estimate, and the other term bounds the negative conditional expectation. All factors are overestimates; no source gain beyond norm ≤E is used. Since |log X|^j ≤ (2j)^j (X^β+X^-β), the exact integer replay gives ∫|log X|^8 dω<10^64 and ∫|log X|^16 dω<10^78. In particular the finite-width log measure has a finite second moment; this does not require rates for the original cutoff removal.

## Moment comparison and finite-width zero

Let μ_ρ and μ_0 denote normalized profile measures, meaning the physical measures multiplied by 12 and by the common orientation sign. Apply Hölder with exponents 8/7 and 8 to the retained error indicators. For the weighted error moments this proves

    ∫|log X| d|μ_ρ−μ_0| ≤ 12 (10^59 ρ^(19/20))^(7/8) (10^64)^(1/8),
    ∫|log X|² d|μ_ρ−μ_0| ≤ 12 (10^59 ρ^(19/20))^(7/8) (10^78)^(1/8).

The error exponent in ρ is 133/160. The first bound is <0.004 at ρ≤10^-76, the second <0.001 at ρ≤10^-80. For the exact localized density k, the signed log moment is one: ∫_1∞ x^-2 log x dx=1 and the second kernel's log integral vanishes by x↦1/x. Its absolute second log moment is at most 2+π²/3<6, by bounding with the sum of the two positive densities. Therefore at the smaller finite widths |μ_1(ρ)−1|<0.004, and ∫|log X|² d|μ_ρ|<7. The exact constant cancellation and the elementary remainder |e^(iy)−1−iy|≤y²/2 give

    |m_ρ(ξ)| ≥ 0.996|ξ| − (7/2) ξ² > 0.55|ξ|     (0<|ξ|≤1/8).

All moment and cutoff comparisons are uniform in the marker shapes under their stated bounded continuous support hypotheses. The qualitative high-frequency instability from the atom-free proof still holds and does not contradict this low-frequency control.

The exact integer replay is [check_simple_profile_low_mellin_moments.py](check_simple_profile_low_mellin_moments.py). It verifies the log-moment arithmetic, fractional exponent and final strict inequalities; the constant-mode symmetry and conditional Gaussian moment arguments are given above.
