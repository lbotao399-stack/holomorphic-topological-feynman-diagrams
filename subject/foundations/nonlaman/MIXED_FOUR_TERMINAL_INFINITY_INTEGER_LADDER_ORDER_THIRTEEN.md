# Seventh Euler root at infinity from the independent integer ladder (physical order >=13)

Pin d=(1,2,3), beta=1 on one z arm as before. Available same-action multiplicity is three at each ±1/4, and the prior fractional calculation gives six Euler roots at infinity. A seventh follows from the integer Taylor ladders of the two actual tame germs J9 (the analytic Q-pair period, continued to the real complementary interval) and S_top. Their t² and t⁴ ratios have opposite signs. This concerns formal asymptotic coefficients of actual branches, not another ordinary monodromy direction, and does not lower upper 18.

## J9 integer coefficients from the two end finite parts

Use h=-t^-2, a=3, epsilon=h-a², T=1-theta/2, V=5-theta=3+2T, and the proven real V→P complementary interval, suppressing its common nonzero phase/doubling. The matched middle model from [the fractional-ladder proof](MIXED_FOUR_TERMINAL_INFINITY_FORMAL_LADDERS_ORDER_TWELVE.md) implies that all integer powers come exclusively from the two endpoint scalings, with finite parts of the model coefficient integrals. This follows from the same half-integral monomial antiderivative: central finite parts contribute fractional powers; the scaled end integrals contribute even integer powers. Terms with pure monomial model tails in the full half-line have zero finite part, consistently with analytic regularization.

At the low end fix v, put z=v-V, and expand in r=t². Then kap=-z+r k1+r² k2+..., where d=(v-a)², k1=z v(v-a), k2=-k1 d. The low C starts at (c_*W/√T) r z^(3/2)G(-z), with first prefactor correction LC=3a²/2+v/(2T)−5d/2. The low Kprime starts at −(c_*W/(2√T)) r z^-1/2 J(-z), with successive prefactor corrections L1,L2 from
`(1+a² r)(1+(a²−v/T)r)^(-1/2)(1+d r)^(-3/2)`.
Its first term has zero integral (the exact boundary primitive in the previous note). In the final jump the C Euler multipliers are -1/3 at t² and +1 at t⁴, and the Kprime shifts by -2/3 times h. For the low end use
G(-z)=(1-e^-z)/z,
G'(-z)=1/z²−e^-z(1/z+1/z²),
J(-z)=−1/z+e^-z(2+1/z),
J'(-z)=−1/z²+e^-z(2+1/z+1/z²),
J''(-z)=−2/z³+e^-z(2+1/z+2/z²+2/z³).
The rational parts are pure monomials and have zero full finite part, and the exponentials give gamma moments. After extracting c_* W sqrt(pi), the low coefficients of t² and t⁴, at a=3,V=3+2T, are
`P2=-(6Ta+3T+2)/(6 T^(3/2))`,
`P4=-(780 T³+929 T²+81 T+14)/(8 T^(5/2))`.
The symbolic replay below derives P4 directly from the prefactor and phase expansion.

At the high end put v=(1+a²r)x/r so 0<x<T is fixed. The leading kap is k=(a x−1)/x and its first correction is k1=(a x−1)[(2a−V)x−1]/x³. Both C (at t²) and Kprime (at t⁴) share x^(-7/2)(T−x)^(-1/2), with relative prefactor corrections
`HC=-(3Vx+2a²x²−10ax+5)/(2x²)`,
`HK=-(-Vx+4a²x²−6ax+3)/(2x²)`.
The t² jump bracket is -(G+J)/3=-(2/3)e^k. At t⁴ the bracket is HC G−HK J/3+k1(G'−J'/3). Its algebraic part after G=(e^k−1)/k is exactly 5k/3, with no pole at k=0; this has zero finite-part weighted integral, since FP∫_0^T x^(j−7/2)(T−x)^(-1/2) dx=T^(j−3)B(j−5/2,1/2)=0 for j=−1,0. The exponential bracket is
`e^k[-5k/3+(4/3)k1/k−(2/3)HK−(2/3)k1]`,
which has no apparent pole because k1/k is rational with only x=0 pole, suppressed by e^k. Substitute x=T/(1+z): the remaining moments are polynomials times z^-1/2 exp(-z/T) and give exact gamma values. After extracting c_*W sqrt(pi) exp(a−1/T), the high coefficients are
`Q2=-(3T²+4T+4)/(6 T^(5/2))`,
`Q4=-(180T^6+303T^5+213T^4+48T³+152T²−48T+16)/(24 T^(11/2))`.
Both are strictly negative on T∈[1/2,1] (e.g. 152T²-48T+16 has negative discriminant and positive leading coefficient). So both integrated t²,t⁴ coefficients of J9 are negative, up to the same nonzero common phase and normalization, and their ratio is positive (numerical check ≈25.584, not used).

## Contrasting S_top and the additional indicial power

For S_top let M,B be the positive simplex first and second moments, V=B−M², all on the fixed full simplex. Expand its C,Kprime at large positive h and continue to h=-t^-2. The first integer coefficient in t is +[G(M)+J(M)]/3 averaged against the positive base weight, hence strictly positive. Its t⁴ coefficient has pointwise density
`(M²/3−5V/3)G(M) − M(4M²+V)G'(M)/3 + (2M² V/3)G''(M)`.
Here 1≤M≤3, 0≤V≤1 (variance of a measure supported on [1,3]), G'≥G/2 by the increasing exponential tilt on [0,1], and G''≤G' since u²≤u there. The density is bounded above by `[(M²−M³)/3−5V/3]G` and strictly negative in the interior. Thus S_top's t⁴/t² ratio is negative, unlike J9. In the integer mod-t² class, take a constant combination of J9 and S_top to cancel their first t² term; its t⁴ term remains nonzero. Fractional parts do not interfere with this class because integer Laurent coefficients in h and D_h preserve it. Therefore the same indicial polynomial must have root p=−2 in addition to the six previously proved roots (0,−1 and four fractional ones). The leading characteristic polynomial has at least seven zero multiplicities and at least the two triple reflected roots ±1/4: order ≥13. No extra ordinary monodromy direction or new exponential rate was counted.

## Symbolic replays

```python
import sympy as s
z,V,a,T=s.symbols('z V a T',positive=True);v=z+V;d=(v-a)**2
k1=z*v*(v-a);k2=-k1*d
LC=3*a*a/2+v/(2*T)-s.Rational(5,2)*d
l1=a*a/2+v/(2*T)-s.Rational(3,2)*d
l2=s.Rational(3,8)*(a*a-v/T)**2+s.Rational(15,8)*d*d+s.Rational(3,4)*(a*a-v/T)*d-a*a*((a*a-v/T)/2+s.Rational(3,2)*d)
# e^{-z} multipliers for G, G', J, J', J'' at kap=-z
G0=-1/z; G1=-1/z-1/z**2
J0=2+1/z;J1=2+1/z+1/z**2;J2=2+1/z+2/z**2+2/z**3
P=s.expand(z*z*(LC*G0+k1*G1)-(l2*J0+(l1*k1+k2)*J1+k1*k1*J2/2)/3)
It=sum(term/z**k*s.gamma(k+s.Rational(1,2)) for term in s.Add.make_args(P) for k in [term.as_powers_dict().get(z,0)])
print(s.factor(It/s.sqrt(s.pi)))
x=s.symbols('x')
LC=-(3*V*x+2*a*a*x*x-10*a*x+5)/(2*x*x)
LK=-(-V*x+4*a*a*x*x-6*a*x+3)/(2*x*x)
k1=(a*x-1)*(-V*x+2*a*x-1)/x**3
rat=(LC+LK/3)*x/(1-a*x)+s.Rational(4,3)*k1*x*x/(1-a*x)**2
print(s.factor(rat));print(s.series(rat,x,0,3).removeO().expand())

```

```python
import sympy as s
a,V,T,x,z=s.symbols('a V T x z',positive=True)
E=-( -V*x+4*a*a*x*x-6*a*x+3)/(2*x*x)
k=(a*x-1)/x; kp=k*((2*a-V)*x-1)/x**2
F=s.factor(-5*k/3+s.Rational(4,3)*kp/k-s.Rational(2,3)*E-s.Rational(2,3)*kp)
print('exp coeff',F)
for P in [s.Rational(-2,3),F]:
 I=s.expand(s.cancel((1+z)**2*P.subs(x,T/(1+z))/T**3))
 out=sum(c*s.gamma(n+s.Rational(1,2))*T**(n+s.Rational(1,2)) for (n,),c in s.Poly(I,z).terms())
 print(s.factor(out/s.sqrt(s.pi)))

```

### Regularization conventions at both ends

The finite parts here are precisely the constants left after subtraction of endpoint powers using the matched intermediate tails in the companion ladders note. At the low end the natural coordinate is z=v−V≥0; the overlap cutoff can instead be written in v=z+V, without changing a constant finite part: all tail powers are half-integral, and re-expanding a fixed translation produces powers differing by integers, never exponent zero or a logarithm. The same applies to converting the high overlap coordinate to x=t²v/(1+a²t²), an analytic rescaling whose factor is retained in the displayed HC,HK expansion; the endpoint x=T is fixed and has its original inverse-square-root weight. Pure half-integral monomials on the low full half-line have zero finite part (their two cutoffs subtract the same explicit primitive, with no constant). Half-integral monomials times exp(−z) have the finite part Γ(p) by Taylor subtraction at zero with enough terms and ordinary exponential convergence at infinity, equivalently analytic continuation of Euler's gamma integral. At the high end the only algebraic remnants are the monomials x^-1 and x^0 times x^(-7/2)(T−x)^(-1/2); their corresponding beta finite parts vanish because the Gamma denominator is a pole while the numerator is finite. This is compatible with the same endpoint-power subtraction, not a choice of arbitrary finite normalization. The surviving high exponential decays superalgebraically at x=0 and has the unchanged integrable square-root endpoint at x=T, so its gamma evaluation needs no further regularization. Uniform complex-sector estimates for the remainders are those of the fractional-ladders matching proof and justify h differentiation of these coefficient expansions.

[Independent integer coefficient and strict sign check](mixed_four_terminal_integer_ladder_sign_check.py). Separate cold replays regenerated the low gamma expression, high beta finite-part term and high exponential polynomial before the specialization; the extra checker reproduces the pointwise strict signs. The [ordinary branch-span dimensions](MIXED_FOUR_TERMINAL_PHYSICAL_MONODROMY_EXACT_SIX_SEVEN.md) are unaffected.
