# N11 antipodal logarithm: unique transverse tuning and codimension-two unfolding

Use the explicit slopes and bracket x_L=44272/100000, x_R=44274/100000 of [the two-moment N11 example](ELEVEN_TERMINAL_ANTIPODAL_TWO_MOMENT_LOG.md), with distinct split η=10^−14. In this note K_n=κ_n/E[v^(n/2)] as there, so zeros and signs agree. All geometric parameters are for the actual N11 signed channel, with exposed +i direct and −i subdivided.

## Exact derivative certificate

First set η=0 for the grouped arithmetic. Let Z∼Beta(1/2,9/2), U=u+(w−u)Z, V=x(10Z−1), u=√(1+x²), w=√(1+81x²). Let M_{r,s}=E[U^r V^s]. The previously derived cubic active moment gives the compact exact formula
K₃=−M_{2,1}+M_{1,2}−M_{0,3}/2+M_{1,0}/6−M_{0,1}/4 .
Here the two last coefficients come from E[v^(1/2)(1−v)]/E[v^(3/2)]=1/6 for v∼Beta(5/2,1/2).
Differentiate the finite two-binomial formula for M_{r,s} from the previous note, using u′=x/u and w′=81x/w. Perform interval operations on [x_L,x_R] with 96-bit rational square-root brackets exactly as in the previous checker. Propagate pairs (value,derivative) by
(A,A′)+(B,B′)=(A+B,A′+B′),
(A,A′)(B,B′)=(AB,A′B+AB′),
sqrt(A,A′)=(sqrt(A),A′/(2sqrt(A))).
Division by the strictly positive square-root interval uses reciprocal endpoint reversal. Seed (X,X′)=([x_L,x_R],[1,1]). For exact replay use the same finite moment interval sum and combine its five dual outputs by the displayed K₃ coefficients. Exact BigInt interval comparisons give
−149/100 < K₃′([x_L,x_R]) < −148/100
in the sense that both output endpoints lie strictly in that enclosing interval. The approximate directed output [−1.484451,−1.482384] is only for readable scale, not part of the certificate.

For the distinct η perturb, on the shared angular simplex |ΔU|,|ΔV|≤3η and also |ΔU′|,|ΔV′|≤3η. Indeed the only perturbed slopes have derivative −1 in x and m↦m/√(1+m²) is 1-Lipschitz, while V′ in fact is unchanged. Both configurations have |U|,|V|≤5 and |U′|,|V′|≤9. For a product of n=r+s≤3 factors, differentiate and telescope each term. The pointwise difference of the derivatives is bounded by
n[3η·5^(n−1)+9(n−1)3η·5^(n−2)]≤1035η
(with the second term zero if n=1). The sum of absolute coefficients in K₃ is less than three, so |ΔK₃′|<4000η. Consequently the distinct split derivative stays in (−3/2,−29/20), strictly negative. The previous exact endpoint signs then give a **unique** tuned x_* in the bracket, and κ₃ has a simple zero with respect to x (the conversion between K₃ and κ₃ is a fixed positive beta moment).

## Independent direction and physical unfolding

Use a second local parameter y which shifts only the positive inactive path slope from +9x to +9x+y. Its Dirichlet weight is 1/2 out of total 5. The balancing formula for the first active moment gives K₁=−E[V]=−y/10 exactly on this two-parameter family. In particular ∂x K₁=0 and ∂y K₁=−1/10. At the tuned (x_*,0), the Jacobian determinant of (K₁,K₃) with respect to (x,y) is K₃′/10≠0. All these radial coefficients are real analytic in the full eight inactive slopes with the exposed pins fixed: they are finite polynomials in slopes and √(1+m_i²) with fixed beta factors. Therefore, near this distinct configuration, the locus κ₁=κ₃=0 is a smooth real-analytic submanifold of codimension two (six-dimensional in the inactive slope variables). κ₅<0 continues to hold in a neighborhood, so every sufficiently nearby point on this submanifold still has the leading physical log.

The two potentially preceding pole coefficients give equivalent transverse coordinates. Indeed at β=3 and k=5, the κ₁ jet enters first at ε^−2 and the κ₃ jet first at ε^−1; each leading coefficient is the nonzero Vandermonde coefficient of [the general antipodal moment criterion](ODD_ANTIPODAL_LEADING_LOG_MOMENT_CRITERION.md), times B. The ε^−1 coefficient may also contain a multiple of κ₁ from its next expansion term, but no higher jet; the analytic even radial sector supplies no divergent half-powers. Thus the linear dependence of the two pole coefficients on (κ₁,κ₃) is triangular with nonzero diagonal, up to analytic geometry-dependent coefficients. At the tuned point their differential has rank two as well. Multiplying by the physical odd height factor ℓ=−σ, the direct chord, and the locally nonzero auxiliary square-root factor preserves this triangular invertibility. This is a transverse unfolding of the actual leading-log singularity into pole terms. Scope is local at the stated N11 configuration, with no global uniqueness or differential-rank claim.

## Exact standalone derivative replay

```python
from fractions import Fraction as F
from math import isqrt, comb
def A(P,Q):return (P[0]+Q[0],P[1]+Q[1])
def M(P,Q):
 v=[a*b for a in P for b in Q];return min(v),max(v)
def N(P):return (-P[1],-P[0])
def rec(P):assert P[0]>0;return (1/P[1],1/P[0])
def C(n):return ((F(n),F(n)),(F(0),F(0)))
def a(P,Q):return A(P[0],Q[0]),A(P[1],Q[1])
def m(P,Q):return M(P[0],Q[0]),A(M(P[0],Q[1]),M(P[1],Q[0]))
def pow(P,n):
 r=C(1)
 for _ in range(n):r=m(r,P)
 return r
D=2**96
def sqr(P):
 lo,hi=P[0]; val=F(isqrt(lo.numerator*D*D//lo.denominator),D),F(isqrt(hi.numerator*D*D//hi.denominator)+1,D)
 return val, M(P[1],M((F(1,2),F(1,2)),rec(val)))
X=((F(44272,100000),F(44274,100000)),(F(1),F(1)))
U=sqr(a(C(1),pow(X,2)))
W=sqr(a(C(1),m(C(81),pow(X,2))))
G=a(W,m(C(-1),U))
E=[F(1)]
for n in range(1,8):E.append(E[-1]*F(2*n-1,2*(n+4)))
def MOM(r,s):
 v=C(0)
 for i in range(r+1):
  for j in range(s+1):
   z=comb(r,i)*comb(s,j)*(-1)**(s-j)*10**j*E[i+j]
   v=a(v,m(C(z),m(pow(U,r-i),pow(G,i))))
 return m(v,pow(X,s))
K=C(0)
for r,s,z in [(2,1,-1),(1,2,1),(0,3,F(-1,2)),(1,0,F(1,6)),(0,1,F(-1,4))]:
 K=a(K,m(C(z),MOM(r,s)))
lo,hi=K[1]
assert F(-149,100)<lo<hi<F(-148,100)
assert F(-3,2)<lo-F(4000,10**14)<hi+F(4000,10**14)<F(-29,20)
print('N11_TRANSVERSE_DERIVATIVE_PASS',float(lo),float(hi))
```
