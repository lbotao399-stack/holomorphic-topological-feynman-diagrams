# Fully integrated zero-total-source plane for the genuinely coupled K₂,₃ position graph

Use the orientation, normalization and Gaussian-first coupled compact integral of `COUPLED_K23.md` and `COUPLED_K23_ALL_SOURCES.md`: the two fixed terminals are on the degree-two side at (z,u) and 0, R²=|z|²+u²>0, and the active sources sit at U,V,w. This is the same coupled position-graph benchmark with those fixed terminals and with a two-complex-dimensional finite-source plane. No statement is made for an unrestricted source triple, for the full graph family, or for a separate further integration over external geometry.

## Exact source plane and evaluated entire series

Set λ_w=α, λ_U=β−α/2, λ_V=−β−α/2, so their sum is zero and the established common centering exponential is identically one. In the compact all-source expression the r dependence occurs only through the effective pair

`C_1=β+(r−1/2)α,   C_2=−C_1,`

apart from the factor α outside the integral. Let f(v) be the scalar response obtained by removing that factor and evaluating the compact integrand at the effective pair (v,−v); equivalently it is the first α coefficient at λ_w=α, λ_U=v, λ_V=−v. Integrating the remaining uniform r exactly gives

`A(α,β) = ∫_{β−α/2}^{β+α/2} f(v) dv,`

along the straight complex segment, and identically zero when α=0 by continuity. The actual response f is odd and entire, and writing f(v)=Σ_{m≥0} f_m v^(2m+1) gives the exact integrated finite-source series

`A(α,β) = Σ_{m≥0} f_m [(β+α/2)^(2m+2)−(β−α/2)^(2m+2)]/(2m+2).`

The known leading coefficient, in η=|z|²/R², is

`f_0 = π^(3/2)u z̄/(4R³) [5/6−π²/16+η(3π²/64−11/24)].`

For every m≥1 the evaluated coefficient is

`f_m = π^(3/2)u z^(2m−1)/(8R(2m)!) {[(2m+1)η−2m] I_m/π + η² J_m/[2π(2m+1)]}.`

The constants I_m/π, K_m/π and J_m/π=I_m/(2π)−(2m+2)K_m/π are positive rationals, with the explicit finite sums below. In particular no additional π² channel occurs in any homogeneous degree above two **on this source plane**. This is not a claim about the γ-dependent centered coefficients off the plane, which already have a different π² structure.

## Direct reduction from the original coupled compact amplitude

Retain s_1,s_2,h,ω from the established compact integral. Set δ=s_1−s_2, L=1−h, Δ=Lδ, u_i=√[s_i(1−s_i)], L_0=u_1+u_2, and D=L_0²+hδ². For C=(v,−v), the exponent is zΔv and the shifted means are m_1=d_1 v, m_2=−d_2 v. The ω angular moments already follow from the positive Q_0 quadratic:
`W∫ Q_0^(−3/2)dω=2L_0/D`,
`W∫ ω(1−ω)Q_0^(−5/2)dω=(4/3)L_0/D²`,
the second obtained by differentiating the first with respect to the independent hδ² coefficient. Together with d_1d_2=L²/[ω(1−ω)] and Γ(5/2)=3Γ(3/2)/2, the actual f becomes

`f(v) = [Γ(3/2)u/(8R³)] ∫ ds_1 ds_2 dh h^(−1/2)L_0 e^(zΔv) { (z̄²/R²) Δ h/D² + [2L²/D](z̄ v−u² Δv²) }.`

The even part vanishes by reflecting both s_i to 1−s_i (δ changes sign; weights are fixed). Since the compact original expression was proved locally uniformly absolutely convergent in the complex source variables, the restriction, angular integration and Taylor extraction use that same Gaussian-first convention, without assuming convergence of unregularized high position moments.

The two independent positive moments governing the Taylor extraction are

`I_m = ∫ ds_1 ds_2 dh h^(−1/2)L_0 L^(2m+2)δ^(2m)/D`,
`J_m = ∫ ds_1 ds_2 dh h^(1/2)L_0 L^(2m+2)δ^(2m+2)/D².`

The second becomes J_m=I_m/2−(2m+2)K_m on integrating −∂_h(D^−1)=δ²/D² by parts, where K_m has weight h^(1/2)L^(2m+1) instead of the h,L weight in I_m and the same remaining integrand. The endpoint factor √h L^(2m+2) kills boundary terms, with legitimacy inherited from the established positive compact endpoint bounds. Substituting the three powers of v in the braces gives the displayed f_m, using u²/R²=1−η and Γ(3/2)=√π/2. Both I_m,J_m are positive by the original moment integral and both are nonincreasing for m≥1 since |δ|,L≤1.

## Exact rational reduction for every m≥1

Put s_i=(1+cos θ_i)/2, a=(θ_1+θ_2)/2, b=(θ_1−θ_2)/2, and use evenness in b. With x=sin b for b≥0, C=√(1−x²), and h=y², define

`F_m(x)=∫_{b}^{π−b} sin^(2m−1)(a)(sin²a−x²) da`
`      = Σ_{j=0}^{m−1} c_{m,j} C^(2j+3),   c_{m,j}=4(−1)^j binom(m−1,j)/[(2j+1)(2j+3)].`

The finite formula follows by zeta-free elementary integration: substitute cos a, expand (1−cos²a)^(m−1), and integrate (C²−cos²a). The full positive moments are now

`(I_m,K_m)=2∫₀¹∫₀¹ x^(2m)F_m(x) [L^(2m+2), y² L^(2m+1)]/[1−Lx²] dx dy,   L=1−y².`

Expanding the geometric factor in each of the finitely many j terms and using beta integrals gives, with rising factorial (a)_n, r=m+3 and a=m+1/2,

`I_m/π = Σ_j (c_{m,j}/2)(1/2)_(j+2) Σ_{k≥0} (k+m+j+3)_(m−j)/(k+a)_r,`
`K_m/π = Σ_j (c_{m,j}/4)(1/2)_(j+2) Σ_{k≥0} (k+m+j+3)_(m−j−1)/(k+a)_r.`

For example the first product of beta factors has gamma ratios
`Γ(k+m+1/2)/Γ(k+2m+7/2)` and `Γ(k+2m+3)/Γ(k+m+j+3)`; the second changes the last numerator to Γ(k+2m+2) and replaces Γ(1/2) by Γ(3/2). This explains the offsets and the factor 1/2 difference between the displayed constants. The k-series are absolutely convergent individually: every numerator degree is at least three below the denominator degree. Every pole is simple and lies at −a−ℓ, 0≤ℓ<r; the partial fraction residues sum to zero because of the decay. If the residues are c_ℓ, subtract the common `1/(k+a)` term and telescope to evaluate the sum exactly as `−Σ_ℓ c_ℓ Σ_{i=0}^{ℓ−1} 1/(a+i)`. Thus each infinite positive moment is exactly π times a finite rational sum, not an unevaluated angular or projective fiber integral.

At m=1 the exact rows are (I,K,J)/π=(19/315,2/315,1/210), reproducing the published antisymmetric centered quartic. At m=2 they are (79/3465,16/10395,1/462), giving the explicit new sextic
`[αβ⁵]A = (π^(3/2)u z³/R)[−79/166320 + (79/133056)η + η²/887040].`
The complete homogeneous degree-six polynomial on the plane is this sextic coefficient times αβ⁵+(5/6)α³β³+(1/16)α⁵β. The finite sums likewise compute every higher homogeneous source polynomial on the zero-total plane via the primitive formula.

## Complete convergence and an explicit remainder

For z≠0 let B=|β|+|α|/2 and X=|z|B. For N≥1, the absolute remainder after keeping m=0,…,N−1 is at most

`[π^(3/2)|u| |α| B/(8R|z|)] e^X X^(2N) [ (I_1/π)/(2N−1)! + (J_1/π)/(2(2N)!) ].`

Indeed |(2m+1)η−2m|≤2m for physical 0≤η≤1, I_m≤I_1 and J_m≤J_1. On the whole straight segment |v|≤B, bound each coefficient by these positive constants and dominate the even factorial tails by the usual positive exponential Taylor remainder. Integration over length |α| gives the stated uniform bound. If z=0, directly the only remaining bracket term is odd in δ and both f and A vanish, so no division by zero is asserted. This proves actual finite-source equality and absolute locally uniform convergence at every phase, not just a formally integrated expansion.

The exact replay verifies rational coefficients with integer/fraction arithmetic and separately compares one finite-source value and the sextic against a direct quadrature of the original compact integrand, before any angular reduction or beta summation. That numerical comparison is an independent regression, not the exact proof or its error estimate.

## Consequence: three actual simple real zeros in the aligned source response

This concerns f, the first w-source response at fixed opposite U,V, not the zero set of A at arbitrary finite α. For physical z≠0 and u≠0, put w=zv and remove the common nonzero complex scalar π^(3/2)u/(8R z²). The resulting odd response of real w has positive leading w coefficient by the known positive first moment and 0<η<1. For m≥1 its w^(2m+1) coefficient has the sign of
`T_m(η)=(2m+1)η−2m + [η²/(2(2m+1))](J_m/I_m).`
The positive moment identity gives 0<J_m/I_m<1/2. Thus T_m is strictly increasing on [0,1] and has one zero η_m in the strict interval
`2m/(2m+1)−1/[4(2m+1)²] < η_m < 2m/(2m+1).`
These intervals for successive m are ordered and disjoint, since their base separation is 2/[(2m+1)(2m+3)], larger than the latter error width. They approach η=1. At each fixed physical η∈(0,1), the actual odd coefficient sequence therefore starts positive (possibly only its leading coefficient), has at most one zero intervening, and then is strictly negative forever. Set X=w² and divide the normalized response by w. If M is the last index with positive coefficient, divide the resulting series further by X^M for X>0. Each nonconstant term has strictly negative derivative or zero: positive coefficients have degree below M, negative coefficients have degree above M. The established factorial bounds justify termwise differentiation on compact X intervals. The function is strictly decreasing from a positive value or +∞ at zero to −∞ at infinity, so has exactly one simple positive root. Oddness gives precisely three simple real w roots including zero. This step does not assume coefficient arithmetic independence; the finite nonzero α case needs the additional averaging argument below.

## Independent original-integration regression receipts

Use the original compact source formula with its nontrivial ω and r integrations, taking Gauss–Legendre in transformed s coordinates, y=√h, ω and r. For z=.9, u=.7, α=.4, β=.75, direct orders 16,32,48,96 in the first four compact dimensions (12 in r) respectively give absolute finite-source differences 5.653×10⁻⁵, 1.394×10⁻⁵, 6.271×10⁻⁶, 1.583×10⁻⁶ from the nine-term exact series value .038608227147755. The direct 96-order sextic difference is 2.178×10⁻⁸, against the series coefficient −.000260700929645874. The rigorous analytic series tail at nine terms is 4.30×10⁻¹⁸; this is not a bound on the direct quadrature error. Separately z=.7+.4i, u=.5, α=.3−.2i, β=.6+.15i gives at order 48 a finite complex-source difference 5.255×10⁻⁶ and sextic difference 2.339×10⁻⁸. These regressions check numerical transport and the conjugation/normalization while the symbolic beta identities, not a fit, give the exact results.

## Exact finite-width real-source transition on the aligned plane

The same coefficient structure also determines the finite nonzero α real zero count, provided the two aligned coordinates (a=zα/2) and (b=zβ) are real. Interchanging the ends of the source segment changes the sign only, so take a>0. Use the normalized response φ in the previous section and write the normalized amplitude as (H(a,b)=∫_{b−a}^{b+a} φ(w)dw). Let w_* be the unique positive simple root of φ. Then:

- For 0<a<w_*, H has three simple real b roots: zero and one of each sign.
- For a>w_*, it has only the simple root b=0.
- For a=w_*, it has only b=0, of multiplicity exactly three.

To prove the finite-width assertion write φ(w)=Σ b_m w^(2m+1), with b_m positive then negative as proved above; let M be its last positive index. For a>0, expansion of the primitive gives

`H(a,b)/(2ab)=Σ_(k≥0)c_k(a)b^(2k),`
`c_k(a)=Σ_(m≥k)b_m W_(m,k),   W_(m,k)=binom(2m+2,2k+1)a^(2(m−k))/(2m+2).`

These operations, even at large finite a, are absolutely justified by the factorial bounds. For any fixed k, the ratio (W_{m,k+1}/W_{m,k}), extended by 0 at m=k, is the strictly increasing function of m≥k given by

`r_m = (2m+1−2k)(2m−2k)/[a²(2k+2)(2k+3)].`

If k>M then all terms of c_k are negative. Otherwise, whenever c_k≤0, compare the next signed sum after multiplying each term by r_m: the positive terms have r_m≤r_M and the negative tail has r_m>r_M. Thus c_(k+1)<r_M c_k≤0. This proves the same one-change rule for the finite-width coefficients, with all sufficiently late ones negative. The constant coefficient is c_0=φ(a)/a since W_(m,0)=a^(2m). If it is positive, the same division by the last positive power of b² used for φ shows exactly one simple positive zero in b². If c_0<0 all coefficients are negative and no such zero exists. If c_0=0 then c_1<0, giving the stated cubic and no other real zeros. The real source alignment is essential; no complex-plane zero count is implied.

There is also an exact local square-root normal form for the disappearing finite-source pair. The identity H_b=φ(a+b)+φ(a−b) gives c_1(a)=φ″(a)/(6a), so φ″(w_*)<0 by the strict coefficient argument; φ′(w_*)<0 from the simple downward first-response crossing. The implicit zero in X=b² at a=w_* therefore has negative slope. For a↑w_* the two nonzero zeros obey

`b_± = ±√[6 φ′(w_*)/φ″(w_*)] √(w_*−a)[1+o(1)].`

This is an actual finite-source transition in the integrated benchmark, not a conjecture based on the first few Taylor orders. At a=0 the amplitude itself vanishes identically because α=0; the separately analyzed f is its normalized first response.

In the real benchmark geometry z=9/10,u=7/10 (η=81/130), the critical width has the exact rational bracket
`39019342167/10737418240 < w_* < 78038684383/21474836480`,
approximately 3.633959420677–3.633959422959. Thus the unscaled positive real source α threshold is approximately 8.075465379283–8.075465384353. The separate exact critical-width replay obtains this by rational bisection, the stated 18-term tail bound with e^x≤(11/4)^ceil(x), and an alternating rational Machin formula box for π, without direct quadrature or floating signs. All exact assertions EXIT0.

The [critical-width rational replay](check_coupled_k23_zero_total_source_critical_width.py) was independently run and returned the exact rational endpoints above. This is a fixed-terminal benchmark with sources aligned as explicitly stated; it does not classify complex zeros.
