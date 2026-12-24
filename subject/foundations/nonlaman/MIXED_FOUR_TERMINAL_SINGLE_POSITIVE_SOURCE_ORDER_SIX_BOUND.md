# Single active source β=1: unrestricted order lower bound six

Consider the normalized source-product quotient with one active source β=1 on a fourth-terminal arm, pins (a,b,c,0)=(1,2,3,0), and only the fourth topological displacement. Thus G(κ)=(e^κ−1)/κ. The full physical germ F(z)=−H(−z), z=−δ², has a finite-order annihilator by [proper holonomic integration](MIXED_FOUR_TERMINAL_FINITE_SOURCE_HOLONOMY.md). This note proves that its **minimal order is at least six even over algebraic coefficients**, with no degree cap. The extra input beyond the previously established one exponential rate and tame physical log germ is a two-term fractional decay of the direct lowest-cut continuation. No positive exact telescoper or minimality at six is asserted.

## Two fractional terms on the direct (non-looped) continued cut

Use the lowest-onset coordinates and source normalization from the [exact fixed-source cut](MIXED_FOUR_TERMINAL_ALL_POSITIVE_SOURCE_IRREGULAR_BRANCH.md); set h=−R²=−t^−2. Let θ∈[0,1], V=(a+b)θ+(a+c)(1−θ), T=θ/(b−a)+(1−θ)/(c−a), W=√[θ/(1−θ)], c_*=[(b−a)^(3/2)(c−a)^(1/2)]^−1. The fixed real U range is [0,1/V]. Put λ=t^−2+a², Z=1−UV, P=1+λUT, D'=1−2aU+λU², and κ=(a−λU)Z/D'. Then
C =−λ c_*∫ W dθ ∫ U √P Z^(3/2) (D')^−5/2 G(κ)dU,
C̃ =−c_*∫ W dθ ∫ λ√P √(Z/D') G(κ)/(V−2a+λU)dU.
These are the actual continued Cauchy densities from h just above a²; their analytic continuation to h negative is the fixed onset triangle. In particular the K contribution to the jump is C̃′, not C̃, and the original division by V variance has already become the harmless local factor in its second displayed denominator. The same formulas hold in a small complex t sector about t>0 using the continued square roots; keep U real for estimates.

Define
I=∫_0∞ u^(1/2)(1+u²)^−3/2 du>0,  J=∫_0∞ u^−1/2(1+u²)^−1/2 du>0,
K_A(θ)=J[1/T+3a−V]/4.
For clarity write ⟨f⟩=∫_0^1 W(θ)√T f(θ)dθ. The exact first two terms are
C=−c_* [⟨I⟩ t^(1/2)+⟨K_A⟩ t^(3/2)]+O(|t|^(7/4)),
C̃=C̃_0+4c_*⟨I⟩t^(1/2)−(4/3)c_*⟨K_A⟩t^(3/2)+O(|t|^(7/4)).
The second constant need not be evaluated. Below are details which control the unbounded scaled zones and justify differentiation of the displayed terms.

### Matched estimates (including the relative K density)

Let r=|t|, and split the U integration at r^(3/2) and r^(1/2). On the middle zone use U=t u. The ray of u lies in the opposite small angular sector; throughout this zone Re κ≤−c r^−1/2. Hence G(κ)=−1/κ plus exponentially small error, also when multiplied by any algebraic factors. Set D=1+u². For C, substitution and ordinary first-order expansion give the normalized middle integrand (omitting −c_* W√T)
t^(1/2) u^(1/2) D^−3/2 [1+t((1/(2T)+a)/u−uV/2+3au/D)].
Its second-order remainder is bounded by the leading magnitude times O((|t/u|+|tu|)²), which integrates to O(r^(9/4)) over r^.5≤|u|≤r^−.5. The low and high U zones match the omitted leading tails: in the low zone use x=U/t², where C leading integrand is −c_*W t² x √(1+xT) G(a−x), hence large-x leading −c_*W√T t² x^.5; in the high zone the leading outer integrand is −c_*W√T t² U^−7/2 Z^1.5 G(−Z/U), hence its U→0 leading −c_*W√T t² U^−5/2. The low-zone error after matching is O(r^7/4), using G(a−x)=x^-1+O(x^-2) at large x and relative geometric error O(r²(1+|x|²)); the outer-zone error is O(r^7/4) from relative O(U) and O(r²/U²) near its lower edge, while the U bounded-away-zero region contributes O(r²). The first-order tails omitted in the middle are themselves O(r^7/4). Thus the full first-order integral is valid. Using beta integrals ∫u^−1/2 D^−3/2=J/2, ∫u^1/2·u D^−3/2=J/2, and ∫u^3/2 D^−5/2=J/12, its coefficient is the stated K_A.

For C̃ there are genuine endpoint constants. After removing its sign and c_*W factor, subtract two exact leading models:
inner model t^−2 √(1+xT) G(a−x)/(V−2a+x), x=U/t², integrated on the full positive U half-line;
outer model √T U^−3/2 √Z G(−Z/U), integrated only on 0<U<1/V.
Their integrals are independent of t (for the inner one rotate x back to the positive line; it has no poles in the small sector and decays as x^−3/2). Extend the true integrand and outer model by zero past U=1/V before subtracting the inner model, so there is no lost tail from that extension. The following normalized integrals describe the fractional terms of the subtracted middle expression after factoring √T:
at t^.5, the coefficient integrand is
u^−3/2 √D − u^−3/2 − u^−1/2;
at t^1.5 it is
(1/(2T)+3a−V) u^−5/2 (√D−1) − a u^−1/2/√D + (V/2)u^−1/2(√D−u).
Both are absolutely integrable at 0 and infinity. These expressions are obtained by first-order expansion of the exact rational approximation G≈−1/κ in the middle and subtracting the two model expansions.

For an explicit uniform remainder check, in the u≤1 portion set η=t/u. Relative to t^.5 √T u^−3/2, the exact middle rational factor is
(1+a²η²u²)√(1+η/T+a²η²u²)√(1+u²−2aηu²+a²η²u⁴)
 / [√(1−ηu²V)(1+(V−2a)η+a²η²u²)(1−aη+a²η²u²)].
At u=0 its factor is precisely the rational inner model. Their difference is divisible by u² as an analytic function of (u²,η), so the first-order difference has remainder O(u²η²)=O(r²). For u≥1 use ζ=1/u, ν=tu, and factor out t^.5 √T u^−1/2. The corresponding rational factor has limit (1−ν V)^−1/2 at ζ=0, precisely the outer model, because all its other factor corrections contain ζ². The middle remainder of this difference is O(ζ²ν²)=O(r²). The unused model on each half has a plain uniformly convergent Taylor expansion. Thus the central remainder after integration is o(r^1.5).

For explicit tail matching of the subtracted terms, at low U use x=U/t². The exact C̃ integrand divided by the inner model differs from 1 by (1/2)t²x²+O(r²(1+|x|)+r⁴|x|⁴) at large x up to r^−.5: the D'^−1/2 factor supplies −(1/2)t²x² and the reciprocal asymptotic of G supplies +t²x². The leading difference is therefore (1/2)√T t² x^.5, exactly the next low-u term of t^.5[u^−3/2√D−u^−3/2]. The integrated errors are O(r^7/4); subtracting the outer model contributes the remaining −t^.5 u^−1/2 low-tail term. At high U up to a fixed small radius, the exact-minus-outer leading difference is (1/2)√T t² U^−5/2, by the same half-power/reciprocal calculation. Its errors are O(r² U^−3/2+r⁴ U^−9/2), again integrated O(r^7/4). Subtracting the inner model contributes −t^.5 u^−3/2 there. For U bounded away from zero the difference from the outer model is O(r²) with its original integrable Z endpoint weight. On U>1/V only the subtracted inner tail remains, matching the same large-u term; the residual t^.5 u^−5/2 integral there is O(r²). The first-order integrand tails contribute O(r^7/4), so none is lost. These estimates are uniform in θ (T,V bounded away from their bad values) and in a fixed small complex t sector: for large x in the relevant rays G(a−x) has its reciprocal expansion with exponential error; G′ logarithmic derivatives have the corresponding bounds; all contours in u or x can be rotated back after subtraction without crossing the poles at imaginary u or negative x. This establishes the remainder claimed for C̃, including endpoint and relative contributions.

Evaluate the two convergent subtracted integrals by elementary integration by parts:
∫ [u^−3/2√D−u^−3/2−u^−1/2]du = 2∫[u^1/2/√D−u^−1/2]du = −4I.
Both ∫u^−5/2(√D−1)du and ∫u^−1/2(√D−u)du equal 2J/3 (integration by parts for the first, u↦1/u for the second). The first-order coefficient is therefore (4/3)K_A. This verifies the signs in the displayed C̃ formula: there is an overall negative factor in the density.

### Actual fractional cut coefficients and derivative validity

Because the remainders are holomorphic with those uniform bounds on smaller sectors, Cauchy estimates allow any fixed number of derivatives, with the usual power losses. The differential conversion is ∂h=(t³/2)∂t. The divided physical jump is
ρ=C+4hC′+(4/3)h² C″−(2/3)h C̃′.
On a term t^p the C Euler part has coefficient 1−2p+p(p+2)/3, and the C̃ part is (t/3)∂t. Thus
ρ(−t^−2)= (c_*/4)⟨I⟩ t^(1/2) −(5 c_*/12)⟨K_A⟩t^(3/2)+O(|t|^(7/4)).
Both coefficients are nonzero in the fixed d=(1,2,3) fixture: a=1, T=θ+(1−θ)/2, V=3θ+4(1−θ), and 1/T+3a−V=1/T−1+θ>0 on [0,1]. This is a genuine tame continued branch with two distinct fractional ladders; it is not asserted to be separate solutions in its two displayed terms.

## Euler and exponential Newton tests force order at least six

Every candidate minimal monic algebraic annihilator L is unramified at infinity: the principal intact F has convergent analytic plus one logarithm, the infinity monodromy γ fixes S=γF−F, and a finite coefficient-preserving power makes S itself solve L; γ^−1F=F−S then shows γL=L by minimality. The lowest-threshold jump Δ is likewise annihilated on that branch (local analytic onset/monodromy fixes Δ, so use a coefficient-preserving power). The direct continuation of Δ is precisely the tame fractional jump just calculated. The once-looped one-positive-source contour gives the established nonzero exponential jump with exp(R/2) (the inactive split factors are one, hence only an algebraic power changes); its fixed-order derivative ratios are R^jρ_exp^(j)/ρ_exp→(−1/4)^j. The principal F has nonzero constant limit and its log difference S has nonzero leading z^−1 since β=1>0 and q1=−(2/3)∫ w_base(G+MG′)<0.

For L=Σ a_j(z)D_z^j with Laurent degrees d_j at infinity, set E=max_j(d_j−j), and form its Euler leading polynomial Q(p)=Σ_{d_j−j=E} lc(a_j) p^{\underline{j}}. The principal F and S give Q(0)=Q(−1)=0. The direct tame jump gives Q(−1/4)=Q(−3/4)=0 separately: both fractional coefficients are nonzero, and after applying the Euler leading term the second power is only half an integer below the first in z, while all further coefficient Laurent corrections shift by integers. The remainder decays faster than the second power and its differentiated versions have the same property. Hence deg Q≥4. This uses two powers of one tame branch, not a claim they are independent solutions.

Set m=max_j(2d_j−j) and let j0 be the smallest active j at this maximum. Since 2E≥m−j0, for j>j0 one has 2(d_j−j)≤m−j<m−j0≤2E. Thus deg Q≤j0, so j0≥4. The exponential branch yields a root −1/4 of the leading exponential characteristic polynomial P(X)=Σ_{2d_j−j=m} lc_{−∞}(a_j)X^j. Active j share one parity, so +1/4 is another root. The zero root has multiplicity ≥j0≥4; these two nonzero roots force deg P≥6 and hence order(L)≥6. This is degree-uncapped and includes rational equations in δ after algebraic pullback. The leading characteristic reflected root is not a claim of another actual growing branch.

## Independent differentiated-density quadrature
For β=1 on the fourth terminal arm, direct numerical targets for the coefficients of t^(1/2),t^(3/2) are C:(−0.8777802869895888,−0.8885765876316669) and ρ:(0.2194450717473972,−0.37024024484652784). At R=80,320,1280,5120,20480 the direct first/second jump coefficient estimates are respectively (0.2244009673,0.3964716468), (0.2194707214,0.0082078981), (0.2193031079,−0.1817136819), (0.2193911389,−0.2761360804), (0.2194292892,−0.3232275252). The second C coefficient at the largest R is −0.8653258872, approaching −0.8885765876. Slow convergence of the coefficient after subtraction is expected from higher endpoint powers. The exact proof above does not rely on these estimates. The quadrature below differentiates the exact original C integrand and uses the exact C̃′ identity, with a square-root terminal transformation; it does not differentiate the asymptotic expansion to produce its test data.

[Differentiated-density numerical replay](mixed_four_terminal_single_positive_fractional_replay.py).

The analytical lower bound is unchanged for any fixed β>0 on any single branch arm at these same pins: on the continued negative κ region G(κ) approaches −exp(β a_source)/(β κ), multiplying both proven fractional coefficients by the same strictly positive factor. The split G+MG′ still has a strictly positive principal infinity density, and the looped exponential pair has rate β/2. The explicit sample above keeps β=1 and a fourth-terminal arm only.
