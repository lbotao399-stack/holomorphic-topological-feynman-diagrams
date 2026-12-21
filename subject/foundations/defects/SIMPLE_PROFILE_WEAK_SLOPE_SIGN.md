# Actual finite-width sign for arbitrarily weak shifted monotone profiles

**Later exact result.** For this particular graph, [the full cutoff-removed finite-width response](SIMPLE_PROFILE_EXACT_FINITE_WIDTH.md) equals the localized kernel for every core width below the anchor height. The bounds below remain valid but are not the strongest result for this topology; the exact theorem does not apply at finite Schwinger cutoffs.

Use the named **simple noncollapsed K4-plus-triangle** physical graph, fixed reference hol source, even bounded core markers supported in [−δ,δ], and exact finite-width profile response from [SIMPLE_PROFILE_LOW_MELLIN_MOMENTS.md](SIMPLE_PROFILE_LOW_MELLIN_MOMENTS.md). Put ρ=δ/A. At every 0<ρ≤10^-84 there is a sign theorem uniform over an independent broad monotone profile family; its error is **relative to the profile slope**, so no minimum slope is required. This is not a localized comparison with a fixed additive error.

Let h(t)=g(A exp t), where g is the actual broad even profile. Assume h is bounded C² on the real line and its derivative has one strict sign and no zeros. If

    |(log |h'|)'(t)| ≤ 1/32  for every t,

then the orientation-normalized finite-width response has the sign of h'(0) and satisfies

    |K_actual| > (0.88/12) |h'(0)|.

This sufficient relative-curvature criterion concerns a class of broadly varying profiles; it does not assert monotone sign for every bounded continuous monotone profile.

## Weighted log moment at actual width

Write μ_ρ for the oriented profile measure normalized by multiplying the physical amplitude by 12. Its exact constant moment is zero, and μ_1=∫log x dμ_ρ satisfies μ_1>0.996 at the stated widths, by [SIMPLE_PROFILE_LOW_MELLIN_MOMENTS.md](SIMPLE_PROFILE_LOW_MELLIN_MOMENTS.md). In the same atom-free free-u charts we also have

    ∫ (log x)² exp(|log x|/32) d|μ_ρ|(x) < 7.

For clarity, this weighted estimate uses only the prior positive and negative half-moments and the same marker clipping, not an assumption of tail analyticity. With t=log x, the localized log density is 1_{t≥0}e^−t−1/[4cosh²(t/2)], of absolute value at most 1_{t≥0}e^−t+e^−|t|. Its weighted second moment is at most 6(32/31)^3<7. For the width difference, use the positive sum of absolute unwanted free-u chart densities ω before marker clipping. Its half-moment sum ∫(x^1/2+x^−1/2)dω was already bounded by the explicit C in the [check_simple_profile_low_mellin_moments.py](check_simple_profile_low_mellin_moments.py) arithmetic (that C multiplied by 16^8 gives the stated log^8 bound). For the eighth power of the new weight use

    |t|^16 e^(|t|/4) ≤ 64^16 (x^1/2+x^−1/2),

by maximizing u^16 e^−u/4, and the exact arithmetic gives C·64^16<10^83. Hölder against the retained marker mass 10^59 ρ^(19/20), with powers 7/8 and 1/8, bounds the **normalized** weighted variation of μ_ρ−μ_0 by

    12 (10^59 ρ^(19/20))^(7/8) (10^83)^(1/8) < 12·10^−7

for ρ≤10^-84. Adding this to the localized bound still gives the displayed strict bound 7. Candidate atomic charts were excluded/canceled in the prior finite-width proof; no value of log at zero is assigned.

## Relative Taylor control

Let γ=1/32. The hypothesis implies

    |h'(w)−h'(0)| ≤ |h'(0)|(e^(γ|w|)−1)
                 ≤ γ |h'(0)| |w| e^(γ|w|),

since h' keeps one sign. Integrating along the interval from 0 to t gives a remainder

    |h(t)−h(0)−t h'(0)|
          ≤ (γ/2) |h'(0)| t² e^(γ|t|).

The exact constant-mode cancellation kills h(0), not merely up to a width error. Thus ∫h(log x)dμ_ρ differs from μ_1 h'(0) by less than 7|h'(0)|/64. Because 0.996−7/64>0.88, this proves the strict finite-width sign and bound. In particular the proof never compares the arbitrarily small predicted signal against a fixed absolute width error.

## Explicit broad weak-slope family with arbitrary shift

Take for u≠0

    g_{κ,b}(u) = [1−tanh(b+κ log(|u|/A))]/2,
    g_{κ,b}(0)=1,        0<κ≤1/64,      b∈R.

These are bounded continuous even nonincreasing profiles, neither compactly supported nor narrowing with δ. Their derivatives in the log coordinate obey |(log |h'|)'|≤2κ≤1/32 and h'(0)=−κ sech²(b)/2. Therefore the actual orientation-normalized physical coefficient is strictly negative with magnitude > (11/300) κ sech²(b), uniformly for every real b. In particular the derivative, and signal, may be arbitrarily weak by taking κ small or translating b far into a tail, while the conclusion persists. Positive mixtures of such decreasing log profiles retain the same curvature criterion whenever the derivative is nonzero (the relative second-derivative bound passes through integration); the theorem can be applied to those mixtures directly.

The constants and relative derivative identity are checked by [check_simple_profile_weak_slope_sign.py](check_simple_profile_weak_slope_sign.py). This result uses the exact finite-width kernel moments, not the limiting digon/sign-mark geometries or any normalized BV-to-fixed-profile substitution.
