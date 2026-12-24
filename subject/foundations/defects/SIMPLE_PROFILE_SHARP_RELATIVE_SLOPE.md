# Exact cumulative identity and sharp relative-slope bounds

**Later exact result.** For this particular graph, [the full cutoff-removed finite-width response](SIMPLE_PROFILE_EXACT_FINITE_WIDTH.md) equals the localized kernel for every core width below the anchor height. The bounds below remain valid but are not the strongest result for this topology; the exact theorem does not apply at finite Schwinger cutoffs.

For the named simple noncollapsed K4-plus-triangle physical graph and sparse-in-scale core markers of [SIMPLE_PROFILE_WEAK_SLOPE_SIGN.md](SIMPLE_PROFILE_WEAK_SLOPE_SIGN.md), one can sharpen the finite-width slope comparison substantially. The underlying new fact is an **exact paired cumulative identity** for the localized log kernel, rather than a Taylor bound by its absolute second moment.

Use the normalized oriented multiplier measure convention μ_ρ (physical amplitude multiplied by the common orientation and by 12), and let h(t)=g(A exp t) be the actual broad even profile in log position. Assume h is bounded, strictly monotone, continuously differentiable with nowhere zero derivative, and log|h'| is locally absolutely continuous with derivative bounded by 0<γ≤1/32 in absolute value. This includes every shifted broad tanh profile in the earlier theorem. For scaled width 0<ρ≤10^-74 in the previous graph setup the named normalized finite-width response satisfies

    1/(1+γ) − E(ρ) ≤ [∫ h(log x) dμ_ρ(x)]/h'(0)
                    ≤ 1/(1−γ) + E(ρ),
    E(ρ) ≤ 12·10^60 ρ^(133/160).

In particular at ρ≤10^-84 this gives the same-sign **two-sided** normalized slope bound [32/33−1.2·10^-8, 32/31+1.2·10^-8] for the entire class (previous lower bound .88). At the less microscopic ρ≤10^-74 one still gets a same-sign lower normalized slope factor >1/2, even as the profile slope tends to zero. Divide these response magnitudes by twelve for the physical Gaussian normalization. The exact localized bounds are sharp relative constants; no exact finite-width equality is asserted.

## Localized cumulative and sharp constants

The exact localized profile density on x>0 is k(x)=1_{x≥1}/x²−1/(1+x)². In log coordinate, write its cumulative upper tail as w(t)=∫_{e^t}∞ k(x)dx. A direct integration gives

    w(t)=e^t/(1+e^t)          for t≤0,
         e^(−2t)/(1+e^(−t))  for t≥0.

It is positive and continuous at zero, approaches zero at both infinities, and has the key paired identity

    w(t)+w(−t)=e^(−t)  for t≥0.

Since the log density is −w', integration by parts against bounded h gives exactly ∫ h(log x)dμ_0=∫ h'(t) w(t)dt. The derivative keeps one sign and satisfies exp(−γ|t|)≤h'(t)/h'(0)≤exp(γ|t|). The paired identity therefore evaluates the best resulting constants exactly:

    ∫ e^(−γ|t|)w(t)dt=1/(1+γ),
    ∫ e^(γ|t|)w(t)dt=1/(1−γ).

For γ>0 the lower constant is attained in the locally absolutely continuous log-derivative class by taking |h'| proportional to exp(−γ|t|), choosing the proportionality small enough to keep h in [0,1]. If smooth profiles are preferred, smooth the cusp by replacing |t| with sqrt(t²+ε²)−ε; the relative derivative condition persists and the same infimum follows. The upper constant is the supremum over bounded profiles: take |h'|/|h'(0)| equal to exp(γ|t|) up to |t|=N and then taper at log slope −γ in each tail, with smooth approximations if desired. Each derivative is integrable and may be scaled to keep h in [0,1]. The normalized ratio converges to the upper constant by dominated convergence, using γ<1. Thus the improvement is tied to the exact kernel, not an arbitrary better Taylor estimate.

## Transfer at true finite width, relative to slope

Both the actual and localized measures have mass zero (the former by exact paired-ear cancellation). Their difference therefore acts on h(t)−h(0). The derivative bound gives pointwise

    |h(t)−h(0)| ≤ |h'(0)| |t| exp(γ |t|).

In the atom-free free-u affine charts of [SIMPLE_PROFILE_LOW_MELLIN_MOMENTS.md](SIMPLE_PROFILE_LOW_MELLIN_MOMENTS.md), the unmarked absolute moment of X^1/2+X^−1/2, X=|u|/A, is <10^54 before the physical factor 12. Let t=log X. For γ≤1/32 the eighth power of the new relative weight obeys

    |t|^8 exp(8γ|t|) ≤ 32^8 (X^1/2+X^−1/2),

by maximizing |t|^8 exp(−|t|/4). The exact chart estimate bounds this weighted moment by 10^67. The retained unwanted-chart marker mass is ≤10^59 ρ^(19/20). Hölder with exponents 8/7 and 8 gives the normalized relative error

    ∫ |t| exp(γ|t|) d|μ_ρ−μ_0|
       ≤12 (10^59 ρ^(19/20))^(7/8) (10^67)^(1/8)
       =12·10^60 ρ^(133/160).

Thus the comparison is relative to the true slope |h'(0)| and holds even for profiles arbitrarily close to constant in their response. At ρ≤10^-84 the error is <1.2·10^-8. At ρ≤10^-74 it is <2/5, and since 32/33−2/5>1/2 the strict sign is still certified at that larger finite marker width. In particular for g_{κ,b} as previously defined, 0<κ≤1/64 and b arbitrary, use γ=2κ and h'(0)=−κ sech² b/2, so the constants improve further toward one as the intrinsic log curvature κ tends to zero. The bulk profile stays unshrunk; there is no replacement by a projective mark.

The exact identity and rational comparisons are independently replayed by [check_simple_profile_sharp_relative_slope.py](check_simple_profile_sharp_relative_slope.py). This does not give a sign for all monotone profiles with unbounded relative curvature, nor a finite-Schwinger-cutoff convergence rate.
