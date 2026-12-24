# The distinct-pin corner has order eight over algebraic constants, seven over complex constants

For the previously constructed normalized distinct-pin corner, the exact minimal scalar orders over Q(q) and Qbar(q) are both eight. Over C(q) the already proved minimum is seven. The same numbers hold after q=x²/16 (for these rational function fields in x). This is not a claim about operators with coefficients algebraic as functions of the variable, nor about the fixed nonzero-source amplitude.

## The two concomitants are actually first/second-kind closed elliptic periods

Use the curve W²=F(w)=w(w−2)(w−3)(w−6) with W>0 on 2<w<3. The cycle γ follows the positive sheet from 2 to 3 and returns on the negative sheet. Then
2 m_k = ∮_γ w^(k+2)(w−3)(w−6) dw/W.
The factor two and the sign of the compact contour are common to all moments. This cycle is nontrivial in the compact elliptic curve because ∮_γ dw/W is strictly positive and finite.

Reduce polynomial numerators by exact differentials d(w^j W), whose numerator against dw/W is j w^(j−1)F+(1/2)w^j F′. The reduction rows for k=0,2,4 in basis (1,w,w²) are
```
[3/2, 15, -37/8]
[-26919/160, 23841/80, -52911/640]
[-34133031/8960, 3881367/640, -8905497/5120]
```
The normalized Taylor coefficients are y0=1, y1=(32/21)m2/m0, y2=(256/495)m4/m0. Multiply each concomitant by its nonzero rational scalar denominator (and drop its overall sign), and multiply both by 2 m0. The resulting two differential rows reduce to
```
[164021760, -180423936, 32804352]
[264567098880, -724041255168, 131643864576]
```
In both rows the coefficient of w is exactly −11/2 times that of w². The w term alone would represent a third-kind residue at the two points over w=∞, but these two combinations are residue-free. Specifically
d(W/w)=(w²−11w/2+18/w)dw/W.
With X=12−36/w and Z=36W/w² we have Z²=X³−36X and dw/W=dX/Z. Thus in periods w²−11w/2 is equivalent to (X−12)/2 by an exact differential. Let ω=dX/Z and η=X dX/Z. The final two rows of coefficients on (ω,η) are
```
[-32804352, 16402176]
[-525296088576, 65821932288]
```
whose determinant is 6456753060839424000. Consequently the two concomitants have an algebraic projective ratio if and only if the period and quasi-period of this one cycle have an algebraic ratio; the relevant 2×2 linear change is invertible. All reductions preserve the same cycle γ; poles of the exact primitive at w=0 and infinity are off that cycle.

## Applicable theorem and its precise hypotheses

Use Huber–Wüstholz, *Transcendence and Linear Relations of 1-Periods*, Proposition 16.5(2), p. 149 of the publicly available author manuscript, https://home.mathematik.uni-freiburg.de/arithgeom/preprints/huber-einsmotive.pdf . In this proposition the closed abelian period space is taken over Qbar. For a simple abelian variety B of dimension g(B), the contribution is 4g(B)^2/e(B), with e(B)=dim_Q End^0(B). Here take the pure abelian 1-motive of E:Z²=X³−36X, an elliptic curve over Q. Its endomorphism algebra has e=2 because (X,Z)↦(−X,iZ) realizes the imaginary quadratic automorphism, and the complex endomorphism algebra of an elliptic curve has dimension at most two over Q. The theorem gives exactly two dimensions over Qbar for the span of all closed first- and second-kind periods.

The classes (ω,η) are a basis of algebraic de Rham H¹: η is second kind with a double pole at the Weierstrass point at infinity, and no holomorphic adjustment can make it exact since a primitive would have one simple pole on an elliptic curve. The CM automorphism has eigenvalues i and −i on these forms. The real cycle γ is nonzero; γ and its CM translate span H₁(E,Q) since the automorphism squares to −1 there. It follows that the two values ∮γ ω and ∮γ η generate all closed first/second-kind periods over Qbar. Since their space has exactly two dimensions by the cited theorem, these two numbers are linearly independent over Qbar. This verifies the required theorem hypothesis and rules out every algebraic relation between the two concomitants; no conjecture, third-kind period theorem, or numerical irrationality test is used.

## From transcendence to the rational-field differential minimum

The earlier order-eight certificate applies. Exclude an order-seven operator over algebraic constants using the uniqueness argument below, without requiring a classification of all hyperexponential adjoint solutions.

For x, an order-seven operator over either rational function field Qbar(x) or Q(x), normalized to be monic in the Euler derivation x∂x, is unique by the lower bound. Reflection x↦−x preserves the actual even germ and the Euler derivation; this normalized operator must be invariant. Its coefficients therefore descend to the corresponding field in q=x²/16, contradicting the previous paragraph. No claim is made over larger algebraically ramified variable extensions.

## Symbolic replay of all geometric coefficients

```python
from sympy import *
w=Symbol('w');P=w*(w-2)*(w-3)*(w-6)
def reduce(f):
 f=expand(f)
 while degree(f,w)>=3:
  k=degree(f,w)-3
  e=expand(diff(w**k,w)*P+w**k*diff(P,w)/2)
  f=expand(f-LC(Poly(f,w))/LC(Poly(e,w))*e)
 return [f.coeff(w,i) for i in range(3)]
M=Matrix([reduce(w**(k+2)*(w-3)*(w-6)) for k in [0,2,4]])
print(M, M.det())
n=Symbol('n')
r=lambda n:(n+2)*(n+Rational(5,2))/((n+1)*(n+Rational(3,2))*(n+Rational(5,4))*(n+Rational(7,4)))
print(r(0),r(0)*r(1))
A=Matrix([[13654848,-3409063*r(0),370755*r(0)*r(1)],[24770601024,-15955468319*r(0),1960812315*r(0)*r(1)]])
print(A*M);print((A*M).rank())

assert M.det()==-Rational(2224179,10)
U=A*M
assert all(2*U[j,1]+11*U[j,2]==0 for j in range(2))
V=Matrix([[U[j,0]-6*U[j,2], U[j,2]/2] for j in range(2)])
assert V.det()==6456753060839424000
X=12-36/w
assert cancel(36**2*P/w**4-X**3+36*X)==0
assert cancel(diff(P,w)/(2*w)-P/w**2-(w*w-Rational(11,2)*w+18/w))==0
```

An equivalent direct primary citation is Gisbert Wüstholz, *Elliptic and abelian period spaces*, §3.4, Theorem 2 (p. 338) and the CM torsion generators listed immediately before §3.2 (pp. 334–335): https://www.research-collection.ethz.ch/server/api/core/bitstreams/607210dc-654c-473a-b4e7-e9c19f8b2a3a/content#page=11 . In the torsion case that space has dimension four over Qbar and is generated by 1, 2πi, and the closed first/second-kind periods. For E here take any distinct torsion marked points, e.g. O and (0,0), solely to apply this statement; the actual cut has not been altered and the infinity-pole pair need not be torsion. The same CM eigenvalue argument exhibits generators 1, 2πi, ∮γω, ∮γη and proves the required independence. Under the usual Weierstrass form y=2Z the invariants are g2=144,g3=0, and the two displayed differential bases differ from the standard generators only by nonzero algebraic scalars. This is an independent primary path to the same dimension-two consequence.

For the order-seven quotient implication one can avoid classifying any other adjoint solutions: over C(q) the monic order-seven actual annihilator is unique by the order-seven lower bound, so an operator over Qbar(q) would be the normalized version of the already constructed R. In L8=(D+(Du)/u)R (R leading coefficient c8), compare coefficients of D⁷: the D⁶ coefficient of R is c7−D c8−c8(Du)/u. Algebraic rational-function coefficients of R would imply (Du)/u∈Qbar(q). Since u is a linear combination of the verified independent rational u1,u2, solving for its projective coefficient in this logarithmic derivative forces that coefficient into Qbar. This contradicts the explicit same-cycle concomitant ratio. Thus no completeness assertion for adjoint solutions is required for the rational-field lower bound.
