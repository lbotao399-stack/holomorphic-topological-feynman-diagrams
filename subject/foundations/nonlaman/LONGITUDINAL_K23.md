# Longitudinal tower: isolated ζ(3), then rational

Use the graph and orientation of [the coupled pure-holomorphic integral](PURE_HOL_COUPLED_K23.md). Keep its source specialization λ_w=αν, λ_U=βν+γ\bar z, λ_V=−βν−γ\bar z, z·ν=0 and D=[\bar z,ν]. At coefficient linear in α, the other tilted sources have already fixed the two outside path determinants to opposite β multiples. The inner numerator is linear γ and the exponential is exp[γR²(p_1−p_2)]. Thus all even k coefficients [αβ²γ^k] vanish by a_i↔b_i (including k=0). For odd k≥1 put
    U_k=∫_(0,1)^4 W²(s_1−s_2)^(k−1) (1−h)^(k+2) Q_0^−2 ds_1 ds_2 dω dh.
Extracting the longitudinal coefficient before scale integration gives
    [αβ²γ^k] A = D³ R^(2k−6)/k! × (2/[k(k+1)]−3U_k).
In detail the two compact terms are W²δ^(k−1)[2L^(k+3)ω(1−ω)δ²/Q_0³+kL^(k+2)/Q_0²], L=1−h. The first is −L^(k+3)∂_h Q_0^−2, so the boundary at h=0 yields ∫δ^(k−1)ds_1ds_2=2/[k(k+1)], and its integral derivative combines with k to leave −3. The normalized multipliers at k=1,3,5,7 are respectively (18ζ(3)−11)/35, 23/240, 701/15120, and 1831/67200.

For odd k≥3 the whole normalized tower is rational, not just these samples. The midpoint substitution previously used for U=U_1 now adds m^(k−1) with m=(1−p)a+pb. The two pieces have p numerators m^(k−1) and p(1−p)m^(k−2). Both are polynomials because k≥3. Their p integrals assign weights 1/k to each monomial a^i b^(k−1−i), and (i+1)(k−i−1)/[(k+1)k(k−1)] to a^i b^(k−2−i), respectively. Expanding (1−Lab)^−2 and doing the remaining beta integrals shows:

    U_(k,1) = (2/k) Σ_(i=0..k−1) Σ_(j≥0)
       (j+1)/[(j+k+3)(j+i+1)(j+i+2)(j+k−i)(j+k−i+1)],
    U_(k,2) = Σ_(i=0..k−2) 8(i+1)(k−i−1)/[(k+1)k(k−1)] Σ_(j≥0)
       (j+1)/[(j+k+3) ∏_(ℓ=1..3)(j+i+ℓ)(j+k−2−i+ℓ)].

Each summand is rational in j with only integer shifted simple and double poles, and is summable; the only possible irrational constant is ζ(2) from double poles. Put k=2m+1. In U_(k,1), only i=m has overlapping pole shifts, at m+1,m+2, with weighted double-pole residues
    −(2/k)m/(m+3),  −(2/k)(m+1)/(m+2).
In U_(k,2) only i=m−1,m have overlaps, at the same two shifts. Each has weight 2/k and unweighted residues m/[2(m+3)] and (m+1)/[2(m+2)], so their sum cancels the two first-piece residues individually. Thus every ζ(2) term vanishes. Simple partial fractions leave only harmonic differences at finite integer limits, proving rationality for every odd k≥3. The k=1 case is exceptional: its second p integrand carries m^(−1), producing the classical Euler sum and surviving ζ(3) evaluated in the coupled-integral note.

## Exact replay

Run `node subject/foundations/nonlaman/check_longitudinal_k23.js`. It evaluates the BigInt partial fractions for k = 3, 5, 7, 9, 11, 13 and checks the vanishing ζ(2) coefficient in each. The analytic pole-overlap argument establishes the result for every odd k beyond those checks. This selected tower is not an all-source classification of period constants.
