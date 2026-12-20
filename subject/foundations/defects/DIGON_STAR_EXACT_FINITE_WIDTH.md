# Direct normalized digon-star evaluation at a natural finite marker width

This is an independent exact lower-face calculation and a normalization test for articulation gluing. It is a multigraph with fewer boundary charts than the simple K4 families, not an assertion about their large marker widths.

Take k double edges a_i,b_i from center u to different leaves v_i, and one edge c from fixed root r to u. Relative real height at r is A>0; fixed holomorphic root position is zero. Use physical labels a_i=D, b_i=N and c=N for odd k (c=D for even k); the profile parity at every vertex is even. Give leaf i a holomorphic divergence λ_i and center its effective compensating divergence; any invisible bridge transfer leaves the answer unchanged. Let the real profiles g at all integrated sites be even bounded continuous, and assume g_u(A)=0. Then the **full original normalized inward lower chain** satisfies

    K = ε_orient · (∏_i λ_i) · g_u(0) ∏_i g_{v_i}(0)       if k is odd,
    K = 0                                                   if k is even.

The one global sign ε_orient is determined by the choice of time and spatial ordering and is source/profile independent. In particular for any odd k with nonzero sources and profile values at zero, any finite tent width δ<A works. No profile needs to shrink; g_u may alternatively be noncompact provided g_u(A)=0. This is exact equality at those widths, not an approximation to the narrow localization coefficient. It concerns no renormalized contact term.

## Tree fold and hol time angles

Use direct tree edges c,a_1,...,a_k. In each digon, if the other edge is also direct, its real two-form has the log-time difference in its wedge and is annihilated by the ordinary two-edge hol cycle row. Thus every physical tree-gauge channel except the one with each b_i reflected is zero identically, even at finite time. All contributing chord labels are N, so the surviving coefficient is one. The c label merely enforces even profile parity: at v_i the pair product is −1, and center has even outdegree 2k so χ_c must be (−1)^(k+1). The fixed tree representative of c is direct.

For each digon put s_i=a_i+b_i and α_i=b_i/s_i. Its ordinary hol endpoint voltage is λ_i a_i b_i/(a_i+b_i); dividing its cycle current row by the hol Gram coefficient a_i+b_i gives exactly ±λ_i dα_i. The independent cycles are the digons; high edge c has no hol angular row. With the edge order fixed, the product orientation is a constant overall sign.

## Direct complete chain coordinates

First use the closed real surrogate; original conversion multiplies the final answer by 2^k, since n=k+1, E=2k+1. In the chosen image channel put

    w_ai=(v_i−u)/sqrt[s_i(1−α_i)],
    w_bi=(v_i+u)/sqrt[s_i α_i],
    U_i=(sqrt(α_i) w_bi−sqrt(1−α_i) w_ai)/2,
    V_i=(sqrt(α_i) w_bi+sqrt(1−α_i) w_ai)/2.

Then u=sqrt(s_i) U_i, v_i=sqrt(s_i) V_i. The reflected real two-form orientation in this convention differs from any other supported native orientation by one constant sign, which is included in ε_orient. Given α_i, the heat coordinates and a nonzero u, the physical times exist exactly when all U_i have the sign of u. In that region v_i=u V_i/U_i. The determinant of (w_ai,w_bi) vs (s_i,v_i) at fixed u is u/[s_i sqrt(s_i(1−α_i)) sqrt(s_i α_i)]. Taking r=|u|, the resulting orientation of the positive and negative sectors differs by (−1)^(k+1). This also checks that the sector orientation does not depend on individual heat coordinates once their signs are fixed.

At fixed angles and heat coordinates the two lower options are a/b reaching its cutoffs, or c reaching its cutoff. For the a/b faces, the first condition says

    r = r_min = max_i |U_i| sqrt[ε/min(α_i,1−α_i)].

Away from measure-zero ties exactly one original inward lower facet is represented; their induced orientation agrees with the inward +dr orientation of r≥r_min. The upper cutoff additionally bounds r from above by min_i |U_i|sqrt[L/max(α_i,1−α_i)], but is eventually inactive for the r_min value at fixed nondegenerate angles/heat coordinates. With r=r_min, c varies over [ε,L]; its real heat variable w_c=(u−A)/sqrt c sweeps (−∞,0) in the joint ε↓0,L↑∞ limit. Every site profile tends to its value at zero. Gaussian domination is direct in the w variables because each sweep is monotone and bounded by one full Gaussian mass. Each common-sign sector has probability exactly 2^-k under the independent normalized pairs (w_ai,w_bi); the high root half-Gaussian has probability 1/2. On the original normalized wedge each sector therefore contributes magnitude 2^k·2^-k·(1/2)=1/2 times the source/profile product.

On the c=ε lower facet, change r to w_c=(u−A)/sqrt ε for fixed remaining coordinates. The negative u sector escapes to negative infinity and contributes zero. In the positive sector u→A and v_i→A V_i/U_i at each finite w_c, so the whole term vanishes by g_u(A)=0, using continuity and direct Gaussian domination. The inward orientation of this side is opposite the radial-minimum side (the two coordinate sides of dr∧dc), but its sign is immaterial to this claim. Ties, zero U_i and collapsed coordinate boundaries have measure zero. Thus no Schwinger rates, unresolved chart summations, or assumptions about large widths are needed.

Adding the two a/b sectors gives the stated exact full amplitude: for odd k their signs agree, for even k they cancel. The positive hemisphere value at k=2 is 1/2, a direct independent audit of the extra factor two in ARTICULATION_ORIGINAL_MEASURE_NORMALIZATION.md. The exact determinant, hol angle and Gaussian-sector arithmetic are checked by check_original_gluing_normalization_and_digon_star.py.
