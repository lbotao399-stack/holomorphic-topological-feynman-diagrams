# Explicit finite-width chamber and general-source modulus

Use the [detached K4 localization theorem](DETACHED_K4_WALSH_FULL_LOWER_CHAIN.md) and [general-source cubic](DETACHED_K4_GENERAL_SOURCE_CUBIC.md). For A>0, let all four real profiles be even continuous, bounded by one in absolute value, equal to one at zero and supported in [−δ,δ], with 0<δ<A. Write K_δ for the actual complete inward lower-chain value after the joint Schwinger cutoff limit and K_0 for the exact localized cubic (a subsequent limit, not the value at A=0). Put Nλ=Σ_i |λ_i| for the zero-sum holomorphic source. Then a conservative explicit modulus is

    |K_δ − K_0| ≤ C (Nλ/7)^3 sqrt(δ/A),
    C = 545904967536138813859355098981321363722470424576000000 < 10^54.

In particular for λ=(−1,+1,0,0), at every 0<δ/A≤10^-112 the deviation is <10^-2 and each of the eight physical label assignments has strictly nonzero actual inward lower chain, since each exact limiting magnitude is at least 1/18. This gives a specified finite nonzero width, not a claim that the finite-width amplitude equals K_0.

## Separation and clipping

The exhausted affine face terms with low set K4 and unbalanced image signs are exactly their localized amplitudes already at each δ: the real low positions are zero and hence their four profiles are evaluated at one. A prefix containing r0 either is incompatible or forces |x0|=A, and is identically killed by these supports. Any compatible low set with no free affine real normal at high times must assign every free site to an unbalanced detached component, and the join/degree theorem shows the only remaining nonzero such set is full K4. Thus every other chart needing a bound has a high real greedy pivot e. Since its residual z_e is a signed difference of actual integrated positions, when both endpoints are free the support conditions force |z_e|≤2δ. If a pivot endpoint is the fixed root they force z_e within δ of the constant signed root contribution. In full spatial pivot coordinates y_e=z_e/√t_e this clips a single coordinate y_e to one deterministic interval of length at most 4(δ/A)a_e, a_e=A/√t_e. It is not necessary for the other y's to satisfy narrower independent constraints. This verifies the only change to the old all-even-rank clipped Gaussian proof, in which a wider union of intervals of total length 12(δ/A)a_e was allowed. The independent affine/ratio coordinates locate this interval, never the other Gaussian pivot variables.

## Explicit constant and arbitrary complex source

Apply the Gaussian and retained-ratio estimate from [the affine pivot estimate](ALL_EVEN_RANK_NONPARALLEL_POSITIVE_HEIGHT_CHAMBERS.md) with E=7 edges, n=4 real pivots and h=3 hol cycle rows; the bound there uses only the incidence classes for a full square signed basis (rooted trees and detached unbalanced unicycles), not the special parallel-fan topology. In particular both the real majorant coefficients (at most 2) and the coercivity constant B=3+8n(E−1)=195 apply to the present signed graph. The precision-marginal bound contributes a factor proportional to sqrt((δ/A)a_e). The first surviving affine amplitude and retained ratios control a_e by the same ratio bound, so each r^-1/2 costs at most a factor 2 and the remaining affine sqrt-amplitude has a Gaussian half-moment. The ratio estimate counts every ordered/signed chart and uses absolute integrable majorants before summing, so no omitted chart can exceed the stated error.

For complete clarity, write c2(m)=ceil(sqrt(m)), c4=c2∘c2, H=8 E h binom(E,h)=5880. The unchanged sufficient constant is the following integer:

    C=2^E E! 2^h binom(E−1,h) h! H^h
      [2 c2(n)(n+E)]^E 2^E[1+c2(2E)^E] 3^n c2(24 c2(En))
      2^(E−1)[2 c2(B)]^(E−1) c4(4B)^3.

The prefactor involving H^h uses the tree-current convex interpolation estimate. Every possibly complex divergence cut on a tree has absolute value at most Nλ by the triangle inequality. Consequently its derivative bound improves from H to H·Nλ/E for this source, independent of time or sign, giving the stated cubic multiplier (including the identically zero source as a trivial case). All other constants are source independent. The exact arithmetic replay check_detached_k4_explicit_finite_width.py verifies the integer C and the strict comparison to 1/18. No cutoff-extrapolated numeric value or near-optimality of width is asserted.

[Exact integer margin replay](check_detached_k4_explicit_finite_width.py).
