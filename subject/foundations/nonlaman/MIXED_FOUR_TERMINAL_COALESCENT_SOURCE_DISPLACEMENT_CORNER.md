# Exact hypergeometric source/displacement corner of the physically continued cut

This is a nonzero independently computable cross-chart check, not a reduction of the pinned finite-source order interval. It uses the actual continued divided spectral jump, not the principal uncut germ. The limits are sequential: double-scale source and displacement at distinct positive collinear holomorphic pins, then coalesce the last two of those three pins. The terminal with zero holomorphic coordinate remains distinct throughout.

## Starting exact differential and convergence

Use the once-counterclockwise-infinity continuation and orientation of the zero-displacement exterior chart. Let the three positive pin coordinates be 0<a<b<c, h=-r²<0, and write β=r x for one active z-arm source. Define
V=(a+b)θ+(a+c)(1−θ), w=V−a, T=θ/(b−a)+(1−θ)/(c−a), ε=h−a²,
Q=(v−a)²−h, P=v−εT, W=√(θ/(1−θ)), and c_*=(b−a)^(−3/2)(c−a)^(−1/2).
On the real portion near v=a the exact C amplitude is −i c_* (−ε) times the integral of
W √P (V−v)^(3/2) Q^(−5/2) G(βκ) dv dθ,
where G(y)=(e^y−1)/y and κ=(a v+ε)(v−V)/Q. The flattened contour has argument +π for v−V, giving the displayed −i, and passes between a±ir. With v=a+ru,
βκ=x[−aw u/(1+u²)+r(a u²+w)/(1+u²)−r² u/(1+u²)].
It follows that the finite corner coefficient is
lim_{r→0} r⁴ C(−r²;rx)= f(x)
= −i c_* a² ∫₀¹ W √(a+a²T) w^(3/2) ∫_R G(−aw x u/(1+u²)) (1+u²)^(−5/2) du dθ.

For the exact differentiated jump this limit can be taken with up to two Euler derivatives: insert a smooth cutoff supported at |v−a|<δ, with δ small enough to miss P=0 and V for every θ. On the cutoff support W times (1+u²)^(-5/2) dominates the scaled expression and its first two r∂r (at fixed x) and x∂x derivatives, locally uniformly in complex x. Derivatives of smooth factors depending on a+ru remain bounded because |ru|≤δ; derivatives of the βκ expression are bounded uniformly on all real u. The r∂r derivatives tend pointwise to zero. On the complement, Q is uniformly separated from zero and the fixed P-detour may be deformed smoothly with r². All unscaled Euler derivatives are bounded there, with an integrable v-infinity tail and integrable θ and V endpoints. The scaled K′ term is negligible: on the cutoff the ratio of its algebraic prefactor to that of C is Q/[2ε(v−V)²] and J(y)=G(y)+2y G′(y) is bounded for bounded y. Thus r⁴ K′=O(r²) there, and the complement contributes O(r⁴). No division by G is needed.

Write E=x∂x. The exact jump is ρ=C+4h C_h+(4/3)h² C_hh−(2/3)h K′ with h derivatives at fixed β. On r⁻⁴ f(x), h∂h acts by −(4+E)/2. Therefore
lim r⁴ ρ(−r²;rx) = (E+1)(E+3) f(x)/3.
This order of differentiation and limiting is essential: at fixed x the same Euler derivative would incorrectly erase both E terms.

## Coalescent ordered pin limit and scalar ODE

In the expression for f only, take c↓b. The endpoint weight W is unchanged, its integral is π/2, and T=(b−a)⁻¹, w=b. All other factors are uniformly bounded for c in a short interval above b, so dominated convergence applies. Put
N=−i(π/2)a² b^(3/2)√(ab/(b−a))/(b−a)²,
q=(abx)²/16, and let D=q∂q.
Expanding the entire G and using u parity gives the exact even moments
∫_R u^{2n}(1+u²)^(−2n−5/2) du = Beta(n+1/2,n+2).
Consequently the normalized coalescent jump is
lim_{c↓b} lim_{r↓0} r⁴ ρ(−r²;rx) = (4N/3) Y(q),
Y(q) = ₂F₃(2,5/2; 3/2,5/4,7/4; q).
Indeed its consecutive Taylor coefficient ratio is
Y[n+1]/Y[n]=(n+2)(n+5/2)/[(n+1)(n+3/2)(n+5/4)(n+7/4)].
The displayed fourth-order ODE certificate is
[D(D+1/2)(D+1/4)(D+3/4)−q(D+2)(D+5/2)]Y=0,  Y(0)=1.

This certificate is not minimal: 5/2=3/2+1, hence Y=(1+2D/3) Z for Z=₁F₂(2;5/4,7/4;q). It even yields a scalar certificate of order at most three. A compact exact rational elimination is provided below. No minimum is asserted.

## Cross-chart relation to the ambient connection

Before either limit, β is a constant with respect to h differentiation. The integrand still splits exactly into the old rational and exponential sectors by G(βκ)=exp(βκ)/(βκ)−1/(βκ), and the same C/K′ jump row applies; the exponential connection replaces d+dκ by d+β dκ. At the double scale, the rational leading term in C vanishes by u→−u in the symmetric finite part of the split; the unsplit G gives the unambiguous entire transform. On the normalized contour the combination r⁴ cancels the Q^(-5/2) scaling and dv. This directly identifies the new function as a nonzero limit of the old physical row paired with its analytically continued cycle. In pullback coordinates (β,x), h=−β²/x² and h∂h=−E/2, and r⁻⁴=x⁴/β⁴ is the explicit scalar gauge. No nonsingular specialization of the 18-dimensional frame at β=0 or c=b is asserted; both limits lie on degenerations, and the fourth-order certificate does not imply an order improvement at β=1, d=(1,2,3). For an uncut test one would additionally need a limit of the relative Cauchy chain, not supplied here.

## Exact replay

```python
from fractions import Fraction as F
from math import factorial
import sympy as s

# Beta-moment coefficient, original q variable:
B = F(4, 3)
Y = []
for n in range(8):
    Y.append(B * 16**n * (2*n+1)*(2*n+3) / (4*factorial(2*n+1)))
    B *= (n+F(1,2))*(n+2)/((2*n+F(5,2))*(2*n+F(7,2)))
assert Y[0] == 1
for n in range(1,8):
    assert n*(n+F(1,2))*(n+F(1,4))*(n+F(3,4))*Y[n] == (n+1)*(n+F(3,2))*Y[n-1]
print(Y[:4])

# Rational order-three elimination. State column (Z,DZ,D²Z),
# D³Z=2q Z+(q−3/16) DZ−D²Z.
q=s.symbols('q')
A=s.Matrix([[0,1,0],[0,0,1],[2*q,q-s.Rational(3,16),-1]])
R=[s.Matrix([[1,s.Rational(2,3),0]])]
for _ in range(3):
    R.append((q*R[-1].diff(q)+R[-1]*A).applyfunc(s.factor))
B=s.Matrix.vstack(*R[:3])
print(s.factor(B.det()))
c=(R[3]*B.inv()).applyfunc(s.factor)
print(tuple(c))
assert (c*B-R[3]).applyfunc(s.cancel)==s.zeros(1,3)
# Then D³Y-c[2]D²Y-c[1]DY-c[0]Y vanishes.
```

The exact third-order coefficients in ascending derivative order are
c[0]=2q+60q/(16q+45), c[1]=q−11/16+45/[2(16q+45)], and c[2]=−45/(16q+45).
The cycled determinant is 5/12+4q/27=(16q+45)/108. The extra finite candidate q=−45/16 is an apparent cyclic-coordinate singularity: the original three-dimensional polynomial Euler connection is regular there. This concerns the corner equation only.
