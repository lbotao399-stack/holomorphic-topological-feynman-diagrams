# Compact all-source reduction and exact quartic of the coupled position amplitude

Same orientations and field conventions as [COUPLED_K23.md](COUPLED_K23.md). The finite angular recurrence reduces one genuine integration at every Taylor degree; no closed constants beyond the stated polynomial are claimed.

## All-source compact formula for the coupled terminal choice

Use the notation of the exact-period evaluation, with z the fixed external holomorphic coordinate, and r the interpolating ratio of the collapsed path through w. Let C_1=λ_U+rλ_w, C_2=λ_V+(1−r)λ_w. Put

    Δp=(1−h)(s_1−s_2),
    p_1=s_1−h(1−ω)(s_1−s_2), p_2=s_2+hω(s_1−s_2),
    d_1=(1−h)/ω, d_2=(1−h)/(1−ω),
    m_i=h(C_1+C_2)+d_i C_i.

Here m_i is the normalized holomorphic shift before multiplying by the external topological coordinate u; it is ρ(B C)_i. Retain the same Q_0 and W as in the scale reduction. The full Gaussian-first amplitude is

    A = λ_w/8 ∫_(0,1)^5 dr ds_1 ds_2 dω dh
        W h^(−1/2) ω(1−ω) exp[z(p_1C_1+p_2C_2)]
        × { Γ(5/2) u\bar z² Δp h/[2 R^5 Q_0^(5/2)]
           + Γ(3/2)[u³ Δp m_1m_2−u\bar z(d_1m_2−d_2m_1)/2]/
                        [R³ Q_0^(3/2)] }.

This is a bounded-domain integral (not a bounded pointwise integrand). A direct derivation keeps the same combined inverse-scale measure as for the evaluated coefficient. The normalized tilted Gaussian means are E(D)=uΔp and E(A_i)=u m_i/ρ. The only covariance terms are E_c(A_1A_2)=\bar z² h/(2ρ), E_c(D A_1)=−\bar z d_1/(2ρ), and E_c(D A_2)=+\bar z d_2/(2ρ), where E_c means the centered covariance. The resulting cubic moment contains ρ^(−1) in the first term and ρ^(−2) in the second. Since the scale measure is ρ^(5/2) e^(−ρQ_0R²), the two γ integrals give exactly the displayed constants. This uses only Gaussian integration at every positive joint scale; no absolute integration of high-degree unregularized position moments is assumed.

For convergence, p_i lie in [0,1], so the exponential is bounded uniformly on compact subsets of complex source space. The factors d_i may be unbounded at ω endpoints, but ω(1−ω) times m_1m_2, d_1m_2, or d_2m_1 is uniformly bounded on the cube for bounded sources, since at most one pole of each type occurs in a product. The elementary ω formula therefore bounds the absolute integral of the Q_0^(−3/2) terms by a constant times ∫ h^(−1/2) ds_1 ds_2 dh/L_0, finite. For the Q_0^(−5/2) term, perform the ω integration via differentiation in P=h(s_1−s_2)^2 rather than h, giving W∫ω(1−ω)Q_0^(−5/2)dω=(4/3)L_0/(L_0²+P)². Its remaining multiplier is bounded by √h |s_1−s_2|; the inequality √P≤(L_0²+P)^(1/2) bounds the absolute s kernel by a constant times 1/L_0². This is locally integrable at each of the four s-corners, because L_0² is bounded below by a constant times the sum of the two distances to the endpoints. These uniform bounds prove that the compact formula is entire in the sources, with integration and source coefficient extraction interchangeable.

Reflection s_i→1−s_i takes p_i→1−p_i and Δp→−Δp without changing Q_0,W,d_i; under C_i→−C_i, the square-bracket polynomial transforms oppositely when compared at reflected s. Including the factor λ_w outside gives A(λ)=exp[z(λ_U+λ_V+λ_w)]A(−λ). Interchange U,V and r↔1−r changes the sign while exchanging λ_U and λ_V. Thus exp[−z(λ_U+λ_V+λ_w)/2]A is even under simultaneous source reversal and antisymmetric in λ_U,λ_V. For λ_U=γ+β, λ_V=γ−β, λ_w=α, it is divisible by αβ and has even total degree. In particular all uncentered cubic coefficients follow from the quadratic coefficient already evaluated: [αβγ]A=z[αβ]A and [α²β]A=(z/2)[αβ]A. No claim is made that all higher coefficients reduce to the same elementary period space.

## An exact centered quartic coefficient

Define the centered amplitude \widetilde A=exp[−z(λ_U+λ_V+λ_w)/2]A. Set λ_w=α, λ_U=β, λ_V=−β and η=|z|²/R² as before. The compact amplitude gives the exact quartic

    [αβ³] \widetilde A = (π^(3/2) u z/R)
       [(19/2520)(−1+3η/2)+η²/20160].

At first order in α, the effective source vector is (β,−β) and the centered exponent is z Δp β. In the full formula m_1=d_1β and m_2=−d_2β. The contribution from the Γ(3/2) bracket is Γ(3/2)(u z/R³)(−u²+|z|²/2)J/8, where

    J = ∫ W h^(−1/2)(1−h)^4 δ² Q_0^(−3/2) ds_1 ds_2 dω dh.

It combines the quadratic in m times the exponent at degree one and the linear in m times the exponent at degree two. The Γ(5/2) contribution is Γ(3/2)u z |z|⁴ (J/2−4K)/(96R⁵), with

    K = ∫ W h^(1/2)(1−h)^3 δ² Q_0^(−3/2) ds_1 ds_2 dω dh.

For this last term use Γ(5/2)(2/3)=Γ(3/2) and integrate −∂_h Q_0^(−3/2) by parts; the boundary weights h^(1/2)(1−h)^4 vanish. The absolute estimates for the all-source integral also justify the manipulations; the remaining J and K integrands are positive.

Perform the elementary ω integral, substitute h=y², and use the same half-sum a and half-difference b of the angles for s_i. This time the angular numerator supplies δ²; the a integral is ∫_b^(π−b) sin(a)(sin²(a)−sin²(b)) da = (4/3)cos³ b. With x=sin b one finds

    (J,K) = (16/3) ∫_0^1 dx ∫_0^1 dy
       x²(1−x²)^(3/2) [(1−y²)^4, y²(1−y²)^3]/
         [1−(1−y²)x²].

Their geometric series have rational summands after extracting π. In detail the summands for the two double integrals without the common 16/3 are respectively

    3π(k+4)/[(2k+3)(2k+5)(2k+7)(2k+9)],
    (3π/2)/[(2k+3)(2k+5)(2k+7)(2k+9)],   k≥0.

These follow from (1/2)B(k+3/2,5/2) in x and the previous y beta moments. The second series telescopes from
1/[m(m+2)(m+4)(m+6)]=(1/6)(1/[m(m+2)(m+4)]−1/[(m+2)(m+4)(m+6)]), m=2k+3. For the first, the residues of (m+5)/[m(m+2)(m+4)(m+6)] at m=0,−2,−4,−6 are (5,−9,3,1)/48; their sum is zero and the odd harmonic tails cancel. The resulting double integrals are 19π/840 and π/420. Consequently J=38π/315 and K=4π/315. Substitution proves the coefficient as displayed; in particular the axial derivative at fixed u≠0 is −19π^(3/2)sgn(u)/2520.

### Replay extension

Append after the coupled-period replay, which supplies G. It checks exact beta-series partial fractions and independently integrates the two remaining bounded integrals numerically.

The executable version of this comparison is in [check_coupled.js](check_coupled.js).

## Two elementary angular masters for every coupled source coefficient

For each source Taylor coefficient only a polynomial in ω remains after cancelling the explicit fibre factors ω(1−ω) against d_i denominators. With positivity at the endpoints set Q=aω²+bω+c=Q_0, where a=−hδ². Define M_k=∫_0¹ω^kQ^(−3/2)dω, N_k=∫_0¹ω^kQ^(−5/2)dω and J=∫_0¹Q^(−1/2)dω. For a<0:

    M_0 = 2[b/√c − (2a+b)/√(a+b+c)]/(b²−4ac),
    J = [arcsin(√(−a)(ω−ω_0)/√Q_max)]_0^1 /√(−a),
    ω_0=−b/(2a), Q_max=c−b²/(4a).

For all k≥0, expand ∂_ω(ω^k Q^(−1/2)) to obtain the recurrence

    a(k−1)M_(k+1)+b(k−1/2)M_k+c k M_(k−1)
      = [ω^k Q^(−1/2)]_0^1.

At k=0 obtain M_1; degree two is the exceptional case k=1 and is supplied by J=a M_2+b M_1+c M_0. Then every k≥2 reduces the next moment. For N moments N_0=−(2/3)∂_c M_0 at independent (a,b,c) before specializing to the geometric Q_0. Expanding ∂_ω(ω^k Q^(−3/2)) gives

    a(k−3)N_(k+1)+b(k−3/2)N_k+c k N_(k−1)
      = [ω^k Q^(−3/2)]_0^1.

Use it for k=0,1,2, supply exceptional N_4 via M_2=a N_4+b N_3+c N_2, and continue with k≥4. The symbol with subscript −1 always occurs with zero coefficient and is omitted. For a=0 and b≠0 substitute u=√(bω+c) and integrate the finite binomial expansion; all resulting exponents are even and no logarithmic exceptional term is introduced in M or N. For a=b=0 the moments are c^(−p)/(k+1). Thus each Taylor coefficient of the coupled amplitude has an exact elementary reduction of one compact integration, even when the final remaining periods have not been evaluated. Near a=0, use separate charts or interval arithmetic rather than claiming floating-point stability of this algebraic recursion.

### Replay extension

Append after the coupled period controls. Numerical quadrature is an independent check of the analytic recurrence, not its proof.


The executable version of this comparison is in [check_coupled.js](check_coupled.js).

## The second independent centered quartic and complete degree four

Let λ_w=α, λ_U=γ+β, λ_V=γ−β as before. At first order in α, the effective source vector is exactly (γ+β,γ−β). Put δ=s_1−s_2, σ=s_1+s_2−1, t=2ω−1, L=1−h, Δ=Lδ and P=σ+h tδ. The centered exponent is z(Pγ+Δβ) at this order. The two shifted-mean coefficients are m_1=(2h+d_1)γ+d_1β and m_2=(2h+d_2)γ−d_2β.

After expansion of the compact formula, the coefficient [αβγ²]\widetilde A is Γ(3/2)u z/(8R) times (1−η)I_2+η I_1+η² I_0/4. These three integrals carry the common factor W h^(−1/2) with variables (s_1,s_2,ω,h). The extra integrands are respectively

    I_2: [ Δ²(1−h²t²) − 2hΔ L tP ] Q_0^(−3/2),
    I_1: [ L²P²/2 + h L tPΔ ] Q_0^(−3/2),
    I_0: (3/2) h ω(1−ω) Δ² P² Q_0^(−5/2).

The factor 3/2 in I_0 is Γ(5/2)/Γ(3/2); powers of z and \bar z give precisely η²/4 in the overall combination. For I_0, use ∂_h Q_0 = ω(1−ω)δ² and integrate by parts. The integrand after this is Q_0^(−3/2) times [ (L²/2−2hL)P² + 2hL² tδP ]. No boundary contribution survives; the vanishing factor is √h L² and the same integrability estimates as for the compact formula apply.

Write A_0=(1−σ²−(1−h)δ²)/4, so Q_0=A_0−σδt/2−hδ²t²/4 and P²=σ²+4h(A_0−Q_0). Also tδP Q_0^(−3/2)=2t∂_ω[Q_0^(−1/2)]. Denote M_0=∫Q_0^(−3/2)dω, J_0=∫Q_0^(−1/2)dω, and E=1/u_1+1/u_2 where u_i=√[s_i(1−s_i)]. The elementary moments are

    W M_0 = 2(u_1+u_2)/[(u_1+u_2)²+hδ²],
    J_0 = 2 atan(√h |δ|/(u_1+u_2))/(√h |δ|),
    W E = u_1+u_2.

For the second identity complete the square and use the usual inverse-sine primitive, viewing its endpoint arguments as two points on a semicircle. The half-angle tangent is the norm of their difference divided by the norm of their sum; the common factor √[1+(u_1−u_2)²/(hδ²)] cancels, giving √h |δ|/(u_1+u_2). At δ=0 use the continuous limiting value 2/(u_1+u_2).

These identities give the following coefficients after integrating ω (with the outer W h^(−1/2) still implicit):

    I_2: L²[(δ²+4hA_0)M_0 +12hJ_0 − 8hE],
    I_1: L²[(σ²+4hA_0)M_0/2 −6hJ_0 +2hE],
    I_0: (L²/2−2hL)(σ²+4hA_0)M_0
          +(−10hL²+8h²L)J_0+4hL²E.

Use s_i=(1+cos θ_i)/2 and the half-sum a and nonnegative half-difference b as in the leading coefficient. Put x=sin b, C=√(1−x²), h=y², D_b=1−Lx² and

    F=2[C−x² arctanh C], M=4C³/3.

The factors F and M are respectively the a integrals of (sin² a−x²)/sin a and (sin² a−x²)sin a. Crucially σ²+4hA_0=D_b[1−L sin² a], so its M_0 term cancels the denominator before integration. For the J_0 terms, write their coefficient as J_c(h) in the preceding table. At fixed x their y integration is proportional to ∫[J_c(y²)/y]atan(yx/C)dy. Integrate by parts using R(h)=(1/2)∫_1^h J_c(q)dq/q; the arctan boundary terms vanish, and its derivative contributes xC/D_b. Thus no logarithmic or inverse-trigonometric master remains besides the elementary F moment.

The resulting integrands for (I_2,I_1,I_0) on the unit x,y square are:

    I_2: 2L(3h−1)(1/D_b−1)F
          + [L²(6−2h)/D_b − L²(4+12h)] M.
    I_1: L²(1+1/D_b)F
          + [2L²(3h−1)−L³/D_b] M.
    I_0: [7L²−6L+(3L²−2L)/D_b]F
          + [−2L³+16hL²+(2L²−3L³)/D_b] M.

For reproduction, the needed beta-series values divided by π are

    integral    L       L²       L³
    F L^j/D_b   3/2−π²/8   5/6−π²/16   13/20−3π²/64
    M L^j/D_b   not used  1/6          13/90.

They follow from the prior F moments and ∫ x^(2k) M dx=π(2k)!/[2⋅4^k k!(k+2)!]. With m=2k+1 the five summands divided by π are 2/[m(m+2)²], 2(m+3)/[m(m+2)²(m+4)], 2(m+3)(m+5)/[m(m+2)²(m+4)(m+6)], 2/[m(m+2)(m+4)], 2(m+5)/[m(m+2)(m+4)(m+6)], respectively. Ordinary terms with no D_b denominator use ∫Fdx=π/3, ∫Mdx=π/4 and the y beta moments. Partial fractions telescope over odd m except the odd ζ(2) sum. This yields

    I_2/π=48/35−π²/8,
    I_1/π=5/7−π²/16,
    I_0/π=−193/315+π²/16.

Therefore the second independent coefficient is

    B_γ := [αβγ²]\widetilde A = (π^(3/2)u z/(16R))
       [48/35−π²/8 + η(−23/35+π²/16) + η²(−193/1260+π²/64)].

Write B_3 for the previously evaluated [αβ³]\widetilde A. The effective midpoint source is γ+α/2 and the effective antisymmetric source is β+(r−1/2)α. After extracting the explicit α, source reflection and interchange require that the cubic reduced polynomial consist only of β³ and βγ². Averaging over r gives the complete centered degree-four polynomial:

    αβ [ B_3(β²+α²/4) + B_γ(γ+α/2)² ].

### Numerical cross-check

Append after G and assert in the standalone replay. Its doubled integration is a numerical cross-check of the three exact rational/π² answers. A separate direct 48^4 quadrature of the compact integrals also gave (0.4325889763, 0.3059979332, 0.0130434344), versus exact (0.4326853399, 0.3061024600, 0.0130434603); the slow endpoint convergence in I_1 and I_2 is why the analytic reductions, not the raw quadrature, should be preferred.

The executable version of this comparison is in [check_coupled.js](check_coupled.js).
