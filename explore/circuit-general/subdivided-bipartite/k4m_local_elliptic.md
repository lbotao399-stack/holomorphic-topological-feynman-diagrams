# Local regular-tetrahedron alternating star: exact elliptic reduction

Revision a2a2f09724735498075b8050a9ec0b02d33f87c7 conventions. This is the already integrated **single degree-four local alternating leaf coefficient** at regular unit tetrahedral external geometry. It is not the complete K4,5 diagram, not an arithmetic classification of a special value, and not an elliptic-period claim about the eventual outer Feynman integral. See [the underlying graph and star derivation](k4m_frontier.md) for the underlying signed integrations and absolute-convergence checks. Replay [`k4m_local_elliptic.py`](k4m_local_elliptic.py) with SymPy; [`k4m_star_series.py`](k4m_star_series.py), which uses only the Python standard library, supplies the independent exact initial coefficients and numerical enclosure.

## Function and differential operator

S(x)=Σ c_n x^n is the positive normalized Dirichlet series. The physical local coefficient in the repository's convention is −√2 π^(5/2) S(1). The first c_n are 1/96, 1/128, 149/28672, 169/49152, 13467/5767168. Let θ=x d/dx, all primes below ordinary derivatives in the argument shown, and Y=(2θ+3)S. Its first Taylor coefficients are 1/32, 5/128, 1043/28672, 507/16384, 148137/5767168, with Y''(0)=1043/14336.

Exact cyclic reduction of the rational rank-six system gives rank four (first four cyclic rows already independent at x=1/2). The scalar annihilator factors on the right by 2θ+3. In ordinary derivative form its monic third-order left part factors as (d/dx+ρ′/ρ)(d²/dx²+b₁ d/dx+b₀), where

    ρ = x³(x−4)(x−3)(x−2)²(x−1)/(x³+4x²−12x+16),
    b₁=(x−2)(7x²−31x+18)/(x(x−4)(x−3)(x−1)),
    b₀=(35x⁴−310x³+1008x²−1432x+720)/(4x(x−4)(x−3)(x−2)²(x−1)).

The integration constant is zero because ρ vanishes to order three at zero and Y is analytic there, while b₁,b₀ have poles of at most order one and two. Consequently Y′′+b₁Y′+b₀Y=0 exactly.

At x=0,1,2,3,4 the exponents of Y are respectively (−2,0),(0,0),(−1,2),(−1,0),(0,0). For the potential resonances of distinct exponents, normalizing the smaller Frobenius leading coefficient to 1 gives nonzero obstructions 3/16 at 0, −9/8 at 2, and 9/8 at 3. At equal exponents 1 and 4 a logarithm follows from the simple-pole residue b₁=1. Thus all five are actual logarithmic singularities (even if the particular normalized branch is analytic at 0). At infinity exponents (5/2,7/2) have zero resonance obstruction; monodromy is scalar −1, so infinity is projectively apparent but not an ordinary point before a scalar algebraic twist. In the rank-four scalar equation a cubic leading coefficient also produces apparent scalar singularities, not additional rank-two geometry.

## Rational gauge, quadratic descent, and explicit standard elliptic pullback

Define f=2/x−1/[2(x−1)]+1/(x−2)+1/(x−3)−1/(x−4), R=x(x−1)(x−3)(x−4)/(x−2), U=R(Y′+fY). This is an invertible differential gauge over Q(x): determinant of (U,U′) relative to (Y,Y′) is 9x²(x−3)/(2(x−2)). The inverse row is

    Y = −(x−2) U/(3x) − 2(x−4)(x−1) U′/(9x).

Set z=(x−2)². U is a pullback of W(z), which solves

    W″+(1/z+1/(z−1)+1/(z−4)) W′ + 3(5z−8) W/[16z(z−1)(z−4)] = 0.

This Heun equation has cross ratio 4 (four-point configuration invariant 35152/9, which is not the modular j below), repeated exponents 0 at z=0,1,4, and exponents 3/4,5/4 at infinity. The quadratic branch at infinity doubles the exponent difference and agrees with the projectively apparent point in x. A direct scalar rational pullback of the original Y equation would retain zero exponent differences at cusps, so it cannot replace the differential gauge above.

Set P=3z³−36z²+96z−64, Q=(3z−4)(9z³−72z²+192z−128), and

    T(z)=27 z⁶(z−4)²(z−1)/P³,    T−1=Q²/P³.

In the universal elliptic variable T=1728/j, W is the standard Gauss pullback with prefactor P^(−1/4): apply the Gauss equation with a=1/12,b=5/12,c=1. The exact two rational coefficient identities are tested, and T matches H12 in [Vidunas and Filipuk, Table 4](https://arxiv.org/pdf/1204.2730) after changing their coordinate to 4/z−1. Near x=0 (z=4) the normalized branch is

    U=(3/8) [−64/P(z)]^(1/4) · ₂F₁(1/12,5/12;1;T(z)),

where the fourth root is 1 at z=4, and continuation is taken along the analytic Heun branch. A naive principal hypergeometric branch across apparent pullback points is not intended.

## Branch-safe real elliptic period and final local quadrature

Set g₂=−P/3 and g₃=Q/27. For 1<z<4 the real curve η²=4ξ³−g₂ξ−g₃ has discriminant −z⁶(z−4)²(z−1)<0 and unique real affine root e(z). Let Ω(z)=∫_{e(z)}^∞ dξ/√(4ξ³−g₂ξ−g₃), with positive integrand. Taking the closed period 2Ω, the exact polynomial reduction of derivatives of dξ/η and ξdξ/η gives the same Heun equation, independently of the H12 pullback. At z=4 the cubic is 4(ξ−8/3)(ξ+4/3)² and Ω(4)=π/4. This finite branch normalizes U=(3/(2π))Ω((x−2)²), with U(0)=3/8. The z=1 endpoint is logarithmic. Integrating (2θ+3)S=Y then using the inverse gauge and integration by parts after subtracting U(0) yields the exact local value

    S(1) = 5/24 + (1/18) ∫₀¹ (x−4) x^(−3/2) [U(x)−3/8] dx.

The subtraction makes the x=0 boundary integrable; the x=1 logarithm is integrable. This provides a single explicit integral of a real elliptic period, stronger than the earlier convolution representation of the same local number.

## Obstruction to reducing the primitive to an algebraic combination of this period and its derivative

Let A₂,B₂ be the ordinary ODE coefficients of U in x, and suppose (x−4)x^(−3/2)U were the derivative of A U+B U′ with algebraic A,B. At x=1 U has a genuine logarithmic divergence, so U′/U has inverse-log behavior and is nonalgebraic (Puiseux expansions exclude it). Thus the two coefficients must separately match. Eliminate A and set B=√x b:

    −b″+(A₂−1/x)b′+[1/(4x²)+A₂/(2x)+A₂′−B₂]b=(x−4)/x².

A field trace over C(x) would turn an algebraic solution b into a rational one (divide the trace by the degree; derivations commute with trace). A rational solution cannot have poles at ordinary points. At a finite nonzero singular j=1,2,3,4, the indicial leading coefficient on (x−j)^r is −(r−1)², so it has no pole. At zero that coefficient is −(r−1/2)², also excluding poles given that the RHS has only a double pole. Thus b is polynomial. At infinity the leading coefficient on x^d is −(d−2)(d−3) and the RHS is O(1/x), so d≤3. At j=1,2,3,4 the double-pole coefficient of the b term is −1, forcing b(j)=0. This gives b=0, impossible. Thus the weighted elliptic primitive is a genuine functional extension beyond algebraic linear combinations of U,U′. Special value simplification at x=1, irrationality of that value, and survival of this period type after the full tetrahedral integration all remain open.
