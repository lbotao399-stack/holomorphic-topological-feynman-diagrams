# Certified mixed-source sign switch of the marked K4 block

For the marked endpoint cubic of [the marked endpoint moment theorem](DETACHED_K4_GENERAL_MARKED_MOMENTS.md), retain the zero-sum source λ=(-μ,+μ,ℓ,−ℓ) and reflect edge 01 alone. Its exact cubic is μ(μ²−κℓ²)/8. The positive constant κ now satisfies the explicit strict rational bracket

    1 + 835/860160 < κ < 4 − 7/128.

Consequently at μ=1, the ℓ=1/2 marked coefficient has the reference strict sign and the ℓ=1 coefficient the opposite strict sign. The unmarked source cubic is unchanged at both parameters. The proof uses exact positive truncations and comparison integrals, not a quadrature error model.

## Positive reduction

Use root-split variables B in (0,1), x,y in (0,1), X=x(1−x), Y=y(1−y), P=B(1−B), m=Bx+(1−B)y, v=BX+(1−B)Y, A=m(1−m). Then A=v+P(x−y)². The five-edge weighted tree polynomial is Pv+f A and its internal determinant is P+f. In these variables the unnormalized three-dimensional measure is

    dω=P sqrt(XY)/(v A^(3/2)) dB dx dy,
    ∫dω=π,

by the exact detached K4 reference period. At fixed B,x,y, put f=(Pv/A)u/(1−u); its normalized conditional weight is (3/2)sqrt u du. This gives z=1−v/A in [0,1), R=P/(P+f)=(1−u)/(1−zu), and the exact formula

    κ=(1/π) ∫ [(x−y)² E_u R² + 4 A/P E_u R] dω.

Indeed p−q=P(y−x)/(P+f) for the ordinary internal absorption fractions, and (d+e)(b+c)=A in the grounded-edge notation. The pointwise inequalities 1−u≤R≤1−u+zu follow by multiplication by 1−zu (the upper difference has numerator z(1−z)u²). Therefore 2/5≤E_u R≤2/5+3z/5 and E_u R²≤1.

## Upper bound

Define J=∫sqrt(XY)/(v sqrt A) dBdxdy and L=∫sqrt(XY)/A^(3/2) dBdxdy. The exact formula gives

    κ ≤ 1 + (4J−(12/5)L)/π.

Since A≥v, integrate the bound for J first in B:

    J ≤ ∫ sqrt(XY) / v^(3/2) dBdxdy
      = 2 ∫ dxdy/(sqrt X + sqrt Y)
      ≤ B(3/4,3/4)^2 ≤ π.

The final Cauchy bound is the square of ∫[x(1−x)]^-1/4 dx against integrands 1 and [x(1−x)]^-1/2. For L let x,y carry the normalized beta(3/2,3/2) density and B be uniform independent; set ζ=1−4A=[B(2x−1)+(1−B)(2y−1)]². The centered semicircle variance is 1/4, so Eζ=1/6. The positive binomial inequality (1−ζ)^−3/2≥1+3ζ/2 gives L≥(π²/8)(5/4). Even the weaker L≥9π²/64 (using Eζ≥1/12) is enough and yields κ≤5−27π/80<4−7/128 by π>25/8. The inequalities can also be used with the stronger L≥5π²/32, giving κ≤5−3π/8<245/64; the simple bracket above is the stated working one.

## Lower bound

The exact formula also gives κ≥(8/5)J/π. In the same independent beta/uniform probability, let η=1−4v=B(2x−1)²+(1−B)(2y−1)². Then

    J=(π²/8) E[(1−η)^−1(1−ζ)^−1/2]
      ≥ (π²/8) E[(Σ_{j=0}^4 η^j)(1+ζ/2)].

The exact expectation on the last line is 172199/107520. To reproduce, each even semicircle moment of degree 2i is Catalan(i)/4^i and odd moments vanish, while E[B^i(1−B)^j]=i!j!/(i+j+1)!. Expand η^j; for its ζ term the cross semicircle product is odd in each variable and vanishes, leaving the two single-square terms. The accompanying exact-arithmetic checker runs this finite sum. Since π>25/8, we obtain the lower bracket as claimed.

## Actual mixed-source sign-switch witness in the signed tree channel

Use the three-K4 path with distinct middle articulation sites 0,1 of [the distinct-articulation tree](DISTINCT_ARTICULATION_SIGN_CORRELATION.md). Keep the leaf sources and signed images fixed at their reference choices. Change only the middle block source to λ=(-1,+1,ℓ,−ℓ). The localized amplitude relative to ℓ=0 is exactly 1−κℓ², so the two specified ℓ values give opposite signs in the SAME fixed signed channel. At ℓ=1/2 the magnitude is strictly greater than (7/512)/7776; at ℓ=1 it is strictly greater than (835/860160)/7776. Both exceed 10^-9. In this signed graph the same mollified-tent high-pivot modulus as for the original rank-nine example bounds the omitted-prefix error by <10^-9 at 0<δ/A≤10^-466 (total absolute source at most 8<19). Thus both strict opposite signs also hold for the actual signed-channel inward lower chain at that finite width. This does not prove that one fixed physical image-summed assignment switches sign; Walsh inversion alone does not imply that statement. The exact bracket, finite-width comparison, and rational moments are checked in check_detached_k4_marked_kappa_bracket.py.

[Exact κ comparison and finite-width replay](check_detached_k4_marked_kappa_bracket.py).
