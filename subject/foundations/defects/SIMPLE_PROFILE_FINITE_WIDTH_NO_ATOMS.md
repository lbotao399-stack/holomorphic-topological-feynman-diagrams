# Exact absence of atoms and high-frequency instability at positive scaled width

**Later exact result.** For this particular graph, [the full cutoff-removed finite-width response](SIMPLE_PROFILE_EXACT_FINITE_WIDTH.md) equals the localized kernel for every core width below the anchor height. The bounds below remain valid but are not the strongest result for this topology; the exact theorem does not apply at finite Schwinger cutoffs.

Use the **simple** K4-plus-outer-triangle fixed labels, fixed sources, bounded continuous even low-core markers supported in [−δ,δ] with 0<δ<A, and arbitrary bounded continuous even broad profile at u, from [SIMPLE_K4_TRIANGLE_BROAD_PROFILE.md](SIMPLE_K4_TRIANGLE_BROAD_PROFILE.md). At a fixed scale ratio ρ=δ/A the complete joint-cutoff-removed physical response defines the finite signed measure μ_ρ on |u|/A from [SIMPLE_PROFILE_MELLIN_INVERSE.md](SIMPLE_PROFILE_MELLIN_INVERSE.md), with the same normalized orientation. The result here strengthens that construction:

    μ_ρ is absolutely continuous (including NO atom at 0 or 1).
    Its actual Mellin symbol m_ρ(ξ) tends to zero as |ξ|→∞.

Consequently there is no bounded inverse for simultaneous all-frequency recovery from these fixed-ratio scaled-width data, even if recovery is restricted to bounded nonnegative continuous even profiles. This does not assert that m_ρ has an exact zero or that the full map is noninjective.

## Classification of possible atoms using actual affine low charts

After absolute affine chart exhaustion, at a fixed chart's ratio and amplitude coordinates the profile argument u/A is an affine function of the remaining real Gaussian pivot coordinates. If its linear part is nonzero, the pushforward has a Lebesgue density: select a Gaussian coordinate with nonzero coefficient, integrate by that linear change of variable, and apply Fubini to the absolute chart majorant. A nonzero coefficient is purely an incidence/rank question at positive finite high times: the high real pivots parameterize the affine freedom left after imposing the low residuals. Thus the only possible nondensity charts are those fixing the real position u on a low signed component. A compatible rooted component fixes u at ±A, and a detached unbalanced component fixes u at zero. Detached balanced components retain their free signed common position. There is no other candidate atom, and coordinate ties or vanishing high times are null/excluded in the affine exhaustion.

A zero atom cannot occur. For a detached low component containing u, its only eligible low incident edge is u0: its other incident edge r u would put it in the rooted component. If u0 is the entire component, it is balanced and leaves u free. If more edges attach, u0 is a bridge of that low component and has the unique u incidence row coordinate. It is independent of all other rows in both the signed real and ordinary incidence matroids; in particular it is a singleton in their circuit join. The signed-block rule kills the candidate low chart. Isolated u without a low incident edge is free, not fixed at zero.

For an atom at |u|=A, any compatible rooted low component containing u and a core marker pins that marker to |x_i|=A, excluded by δ<A. The only rooted low component containing u but no core site is the singleton r u. A separate edge-bearing low component is killed by the joined-block rule. Thus the only possible source of the atom at 1 is the complete grouped **singleton r u** contribution.

## Exact cancellation of the singleton r u atom

Use the same physical direct-tree gauge (r u,u0, and the three low core star edges direct). The low singleton fixes u=A and contracts r and u at the identical anchor. In the remaining high graph the two edges u0 and r0 become parallel with the same rooted endpoint at A. A same-image pair gives zero by the repeated hol log-time/real wedge obstruction. In the opposite-image representative, use times b,c for that high pair and real heat arguments

    q_b=(A−x_0)/sqrt b,    q_c=(A+x_0)/sqrt c.

All core coordinates x_0,x_1,x_2,x_3 remain integrated in this singleton coefficient. Make the simultaneous change x_i↦−x_i for all four core sites and b↔c. It preserves the high time domain and maps the two high real one-forms to each other; their wedge supplies a minus. The six old real edge residuals all negate even with any fixed old signed images, so their wedge supplies (+1). The ordinary hol high parallel cycle is the angle d[c/(b+c)] and supplies another minus; the old hol cycles live in the K4 articulation block and their fixed effective source and Gram are unchanged by this time swap. This is because both high edges meet the same site 0, so the ordinary current entering the core and its hol cycle data are independent of their split. All Gaussian factors, real profile values (even), and the fixed value g(A) are invariant. Thus the full high differential integrand pulls back to itself.

However this change reverses the integration orientation: four spatial flips give +, while the swap of the two high times gives −. The integral is zero. This argument applies within each fixed old core image and therefore also after their physical sum. Ordered exhausted charts may swap under this involution, but the **complete grouped singleton** contribution has symmetric positive time domain; absolute convergence permits the change of variables. Common original real time-slot factors do not affect the cancellation. Consequently the potential atom at 1 is absent identically for every specified even core profile and positive width below A.

We have now excluded both possible singular strata. Therefore μ_ρ has an integrable signed density on x>0, with no atom at zero, and its pushforward by x↦log x has an L¹ density on R. By the Riemann–Lebesgue theorem the actual symbol m_ρ(ξ) tends to zero. This conclusion is about the genuine finite-width measure, not a consequence of approximation to the localized symbol (total variation proximity alone would not exclude atoms or prove decay).

## Explicit unstable broad-profile sequence

Fix a nonzero real smooth compactly supported function φ on log space with |φ|≤1. Fix 0<η≤1/2. For x≠0 consider the even continuous nonnegative broad profiles

    g_n^±(x)=1/2 ± η φ(log|x|) cos(n log|x|),

and set both to 1/2 at zero. They are constant near zero and infinity, and need not be shrunk as n changes. In the log coordinate their difference has L² norm tending to sqrt(2)η ||φ||₂>0, since the response-profile difference is 2ηφ(t)cos(nt) and cos²(nt) averages to one half. At fixed width ratio the normalized response difference is the convolution of this difference with the actual L¹ log-density, with Fourier transform proportional to

    m_ρ(ξ)[φ_hat(ξ−n)+φ_hat(ξ+n)].

Its L² norm tends to zero by Plancherel and dominated convergence because m_ρ is bounded and tends to zero at both ends. Its uniform norm also tends to zero by Fourier inversion and the same argument with ||φ_hat||₁. Thus even broad nonnegative continuous profiles with a fixed nonvanishing log-L² distance can have arbitrarily close all-scale responses (in both natural output norms). No Lipschitz or uniform inverse over this full profile class is possible. The earlier explicit finite frequency band remains stably invertible, and exact all-frequency injectivity/zero locations of m_ρ remain open.

Scope: this all-scale response uses fixed δ/A=ρ and scaled marker templates as in [SIMPLE_PROFILE_MELLIN_INVERSE.md](SIMPLE_PROFILE_MELLIN_INVERSE.md), not one fixed absolute width when A varies. No rate of m_ρ decay, exact finite-width inversion formula, or finite-Schwinger-cutoff convergence rate is inferred. Exact algebraic sign and edge-isolation replay: [check_simple_profile_no_atoms_high_frequency.py](check_simple_profile_no_atoms_high_frequency.py).
