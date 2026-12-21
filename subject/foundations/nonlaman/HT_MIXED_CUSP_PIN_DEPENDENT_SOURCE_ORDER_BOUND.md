# Cold audit: the pin tower has unbounded shared order, while the family has a bounded pin-dependent source equation

The fixed-coefficient common scalar order formula 2k+3 for actual H_l(s)=∂τ^l H(0,−s), 0≤l≤k, holds up under the following checks. It does **not** rule out a bounded-order ODE whose coefficients depend on τ. In fact, for this same actual family an ODE of order at most four exists with coefficients polynomial in τ and s, after clearing denominators. Both results concern the matched zeroth h-jet source variable s.

## Cold checks on the pin tower

- At k=0 the rank argument refers to a single H_0. Its trivial-line coefficient is 27/(64s); the logarithmic-solution pole is s^−2 with coefficient [X²] of the top symbol, −63/32. Thus neither projection vanishes. The prior 5 and 7 certificates are genuine independent checks for k=1,2.
- The possible x⁰ piece always has coefficient ratio (1,−2,0,0) and is reduced by arcsine integration by parts, not by separately integrating divergent x^−1 pieces. On the logarithmic solution its terms have at most a simple pole, since the only M₂ is multiplied by s and the M₁ term is not multiplied by s. For x¹ terms the upper gamma sum has M₀=F_log at m=0, producing at most s^−1 log s, or an s^−1 pole for m≥1. The top l+2 pole is ≥2 even at l=0, so these exceptions cannot interfere.
- At each x^k degree k≥2, M_q(F_log)=−(q−1)! s^−q+lower terms for q≥1, because applying (−∂s)^q to log s always produces this negative sign. The incomplete gamma subtraction carries the opposite sign, so the top coefficient is positive w times j! Σ_{m≤j}(k+m−2)!/m! = w (k−2)! (k)_j. Taking ∂τ^l and k=l+2 consequently gives (l!)² multiplying the strictly negative top-symbol coefficient. In particular l=0,1,2 coefficients are −63/32, −405/64, −6237/64, respectively. B=∂s+1/s raises the pole by one and multiplies by −(l+1), never zero.
- The arcsine gauge is F''+(1+1/s)F'+F/(2s)=0. A rational Riccati solution w has residue 1 at any finite ordinary pole, because w²+w' cancels its order-two term. A pole at zero would have residue ρ solving ρ²=0 after including w/s; larger poles are excluded by dominance of w². At infinity, w=a+b/s+… requires a=0 or −1 and (2a+1)b+a+1/2=0, so b=−1/2 in both cases. The sum of finite residues then cannot equal b. The order-two block is irreducible over C(s), sufficient for the argument; nothing about algebraic extensions is needed.
- The shared theorem uses the *same* operator independent of the pin index l, with coefficients in C(s). If a τ-dependent operator L(τ) kills H(τ,−s), differentiating produces L(0)H_l=−Σ_{j=1}^l binom(l,j)L^(j)(0)H_(l−j), not a shared homogeneous equation. Divergent fixed common order is compatible with the following bound.

## Constructive pin-dependent bound

Use the exact z_j(τ,x) from the actual rectangle and set I(τ,s)=sH(τ,−s). With v=sxt one has
I(τ,s)=E_arc[x^−1 ∫₀^(sx)e^−v Σ_j z_j(τ,x)v^j dv].
Differentiate the upper endpoint before splitting coefficients:
∂s I(τ,s)=E_arc[e^−sx Σ_j z_j(τ,x)(sx)^j].
No x^−1 singularity remains. This formula, first on real s>0, extends to complex s by compact integration.

Let L(x)=1+3τ(1−x)/(1−τ), P(x)=x(1−x)L(x), and Y=√P, with positive branch on (0,1) for small real τ. After extracting the τ-only scalar 1/(π sqrt[(1−τ)(1−2τ)]), the four integrands on the right are of the form e^−sx R(x) dx/Y, with R belonging to C(τ,s)[x,L^−1]. In fact z_j=(−2/3)^j(V_j/x^j)√L/sqrt[(1−τ)(1−2τ)] and the normalized arcsine density supplies dx/(π√[x(1−x)]). Hence R is a polynomial times L times the extracted rational V_j/x^j, whose only x-denominator factor is L. The apparent x powers are removable by the same rectangular formulas (also certified by diagonal row replay).

Consider the integration-by-parts relation
e^−sx [P q' +(P'/2−sP)q] dx/Y = d_x(e^−sx Y q)
for q∈C(τ,s)[x,L^−1]. Its integral vanishes because Y vanishes at each endpoint, q stays bounded there for small real τ, and the interval contains no root of L. Work over C(τ,s) with τ a formal parameter, so τ and s are nonzero field elements. At the root x_*=1+(1−τ)/(3τ) of L, the q=L^−m test, m≥1, gives highest polar coefficient
(1/2−m) L' x_*(1−x_*) L^−m
up to lower polar orders and polynomial parts. It never vanishes in the field, so remove all L-poles successively. For the remaining polynomial part use q=x^n, n≥0: the highest-degree term comes from −sP q, is degree n+3 and has nonzero coefficient. Hence arbitrary numerators reduce to degree ≤2. The same applies after multiplication by any power of x, i.e. after source differentiation (and differentiating any explicit s-dependent scalar coefficients).

Thus ∂s I and all its source derivatives lie in the C(τ,s)-span of three periods with numerators 1,x,x². Some nonzero rational-coefficient operator of order ≤3 kills ∂s I. Composing with ∂s and with multiplication by s gives a nonzero operator of order ≤4 killing H(τ,−s). This construction supplies a finite function of τ,s for each coefficient, so clearing denominators gives bivariate polynomial coefficients of finite source degree; removing their largest common τ power if necessary keeps nontrivial specialization at τ=0. On a sufficiently small real τ interval away from denominator zeros the integral identities justify the resulting polynomial equation, which extends as an analytic identity through τ=0 because H has the verified analytic τ extension. This is an upper bound, not a generic minimality theorem. It concretely shows that unbounded shared scalar order of all cusp jets does not obstruct even polynomial pin-dependent coefficients.

Compare the [shared fixed-coefficient tower theorem](HT_MIXED_FOUR_TERMINAL_CUSP_ALL_PIN_ORDERS.md). A separate exact symbolic replay checked the displayed leading pivots for pole powers 1 through 7 and monomial degrees 0 through 7; the derivation establishes them for all degrees.
