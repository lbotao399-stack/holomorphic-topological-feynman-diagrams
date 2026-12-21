# Rational denominator defect excludes all large fully nonresonant two-pair ties in an infinite arithmetic class

The earlier exact degree argument makes the cosine of any physical signed S₂/S₃ common zero rational. Write that candidate (t=u/v) reduced, (v>0). Orient k=(x,y), l=(X,Y) with (0<x<X); put (P=xX), (S=x²+X²), (D=X²−x²), (d=X−x). Write
```
N=S v−2P u,  E=v/gcd(v,P),  K=v²/gcd(v²,N).
```
Here E measures the part of the cosine denominator beyond P, and K its residue deficit in the quartic condition. We prove:

1. For any fixed positive H, no simultaneous physical zero with (KE≤H) can occur at sufficiently large x, with explicit thresholds below.
2. In particular this yields **all-aspect eventual no-gap for odd P coprime to 6 whose nonzero prime exponents are odd** (including all squarefree P coprime to 6). One explicit x threshold for this class is (x>100cdot72cdot2374^4). This very conservative threshold is not claimed optimal.
3. Any hypothetical unbounded sequence of true rational simultaneous candidates must have (KE→∞). At primes ℓ≥5 this requires either an exotic denominator valuation at an even prime exponent or contributions from the other primes. No full closure of arbitrary exponent patterns is asserted.

All statements are about actual integer labels and the complete signed two-pair sum of this fixed graph.

## Finite rational target from any bounded defect

The denominator constraints already proved give (v ∣ 2P²) and (v>D/7). By definition (m_0=K N/v²) is an integer. Therefore
```
θ*=S/P−2t=N/(Pv)=m₀ v/(KP).
```
If its reduced denominator is b, then
`b≤ KP/gcd(v,KP)≤ K E P/v<7H P/D.`
Also (v≤EP≤H P), so D/P<7H and therefore (ho=X/x<7H+1).

The ratio cannot approach 1 too far at large x. Indeed for (d/x≤1/(14H)),
```
|b(θ*−2)|≤ b[d²/P+2|t|]
 <7H d²/D+98H P/D²
 ≤(7H/2)d/x+49H/(2d²).
```
If (d²≥98H), this is <1, forcing θ*=2 since bθ* is integral. That gives (t=d²/(2P)), which together with (|t|<7/D) forces (d³<14x); this is impossible when x≥300 by the strengthened exact balanced-sector theorem. If (d²<98H), the same theorem directly excludes the case once (x≥2(98H)^{3/4}). Thus for large x, (ho>1+1/(14H)).

Now set (ho_-=1+1/(14H)), (eta=ho_--1/ho_->0). We have (b<7H/eta), (ho<7H+1), and (|t|≤7/(eta x²)). As x grows, (	heta_*) is strictly above 2 (the fixed positive margin (ho_-+1/ho_--2) dominates 2|t|). Its numerator m in reduced form is also uniformly bounded since (	heta_*<7H+3). Thus there are finitely many possible rational targets
`c_m=-5/8−1/[9θ_*²(θ_*²−2)]`.
A valid uniform upper bound for their reduced denominators M is (72 m_{max}^4), where (m_{max}) is any integer larger than ((7H+3)7H/eta).

By the exact critical shear, (c=c_*(t)=-5/8-ε(ho,t)). At t=0, the same epsilon as a function of θ=S/P is (1/[9θ²(θ²−2)]) with absolute derivative at most 1/18 for θ≥2 (use (θ²−2≥θ²/2)). The t derivative at fixed rho is at most 1/3 on the physical strip; also (|	heta-	heta_*|=2|t|). Thus (|c-c_m|≤(4/9)|t|). The determinant equation gives (|c-y/x|=|X-tx|/(xC)≤3/x²), since (C=S−2tP≥X²/2). Consequently
`|y/x-c_m|≤[3+28/(9η)]/x².`
Unless it is an exact equality, rational spacing gives a lower bound (1/(Mx)), impossible for (x>[3+28/(9η)]M). But exact equality forces x to be the reduced denominator M (because gcd(x,y)=1), also excluded for x>M. This proves the bounded-defect theorem. The thresholds can be made entirely explicit rational by using the displayed rational bounds, plus squaring or cubing the positive quantity in the one harmless near-balanced threshold.

## Exact prime-valuation alternatives and odd-exponent case

Let ℓ≥5 divide v, (k=v_ℓ(v)>0), and (e=v_ℓ(P)>0) (forced by (v ∣ 2P²)). Unimodularity means only one of x,X is divisible by ℓ and the complementary y or Y is a unit. Hence (x⁴+X⁴) is a unit, and so is the linear t coefficient of (8W+5C), reducing to either (-8Xy) or (-8xY). Therefore (v_ℓ(8W+5C)=-k). The exact quartic equation R=0 gives
`v_ℓ(C)=4e−3k`,
since (v_ℓ(1−t²)=-2k). If k<e, the actual valuation of C is 0, impossible since 4e−3k>0. If k=e it gives (v_ℓ(C)=e); then (v_ℓ(N)=2e), so ℓ contributes nothing to K or E. If k>e the actual valuation is e−k, and the equality requires (k=3e/2): an even e is mandatory. In that exotic case (v_ℓ(N)=e), so ℓ contributes (ell^{2e}) to K and (ell^{e/2}) to E.

For P coprime to 6 with all nonzero prime exponents odd, every ℓ≥5 in the denominator is therefore regular. Since P is odd, (v ∣ 2P²) allows at most one factor 2. If v is even, u odd and S even force (v_2(N)=1), so the factor 2 contributes exactly two to K and two to E. Therefore (KE≤4) in this entire arithmetic class.

For H=4, the near-ratio cutoff is (57/56) and the upper ratio is below 15. We have (b<28/(113/3192)<791), and can take (m_{max}=2374): indeed (m=bθ_*<28(S+P)/D), and ((ρ²+ρ+1)/(ρ²−1)) decreases for ρ>1, with value 9577/113 at 57/56. The spacing constant (3+28/(9eta)) is <100. The threshold (x>100cdot72cdot2374^4) dominates every preliminary requirement above, proving the stated all-aspect eventual closure.

## Exact constant replay

```python
from fractions import Fraction as Q
import sympy as s
r=s.symbols('r',positive=True)
g=1/(9*r*r*(r*r-2))
assert s.factor(s.diff(g,r)+4*(r*r-1)/(9*r**3*(r*r-2)**2))==0
eta=Q(57,56)-Q(56,57)
assert eta==Q(113,3192)
assert 28/eta<791
assert 28*(Q(57,56)**2+Q(57,56)+1)/(Q(57,56)**2-1)<2374
assert 3+Q(28,9)/eta<100
assert Q(57,56)+Q(56,57)-2>Q(14,1)/(eta*2000**2)
print('bounded-defect constants verified')
```

## Extension through a quadratic nonresidue at even prime exponents

The odd-exponent hypothesis can be weakened substantially. Keep P coprime to 6. For each prime ℓ≥5 with *even* positive exponent in P, let U be the complementary first coordinate (X if ℓ|x, and x if ℓ|X). If (U⁴+16) is a quadratic nonresidue modulo ℓ for every such prime, all denominators are again regular, so (KE≤4) and the same explicit eventual all-aspect closure applies.

To prove it, assume an exotic valuation (k=3e/2), with e even and e≥2. In F the constant term has nonnegative valuation, the linear coefficient is a unit (its reduction in the relevant frame is (24 U⁴) times the square of the unit second coordinate, up to sign), the quadratic coefficient has valuation 2e, and the cubic coefficient has valuation (2e+v_ℓ(52A)), where (A=(x+y)(x+2y)−(X+Y)(X+2Y)). At v_ℓ(t)=−3e/2, the linear term has strictly lower valuation than the quadratic term, so the cubic term must match it. Thus (v_ℓ(52A)=e), forcing A≡0 modulo ℓ even when ℓ=13 (then (v_ℓ(A)=e−1≥1)). If ℓ|x, the determinant implies (y²≡X^{-2}) modulo ℓ and A≡0 gives (2Y²+3XY+X²−2y²=0 mod ell). The discriminant is (X²+16y²=(X⁴+16)/X²), which must be a square (or zero). The alternative orientation is identical after exchanging the reciprocal vectors. This contradicts the stipulated quadratic nonresidue.

This extends beyond the squarefree and odd-exponent classes genuinely: for first coordinates powers (7^{2a}) and (23^b), with b≡3 or 5 mod6, the only even-exponent prime 7 has complementary coordinate (23^bequiv1) or 4 mod7, so (U⁴+16equiv3) or 6, both nonsquares. The earlier standalone parity proof leaves their odd/odd residue class (the coordinate squares are 1 and 17 mod32), whereas this valuation closure applies for all sufficiently large min coordinates. It does not assert that any other modular obstruction is necessary.
