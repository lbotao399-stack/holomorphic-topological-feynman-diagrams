# Distinct-pin corner: rigorous scalar order interval [7,12]

This sharpens the double-scaled corner only, not the full fixed-source pinned problem. Use x=β/r, q=x²/16; the lower bound holds over C(x) for the pulled-back function and over C(q) for its even form. The upper certificate is over Q(q), hence also over Q(x) after pullback. No statement over arbitrary ramified algebraic coefficient fields is made.

## Order twelve, with vanishing initial defects

Use the exact moment transfer and signed minors of the distinct-pin connection note. Up to one common nonzero scalar the primitive polynomials in that note are
```
p0(n)=663552*(n+2)*(n+3)*(2*n+5)*(2*n+7)*(4*n+11)*(40*n+153)
p1(n)=-2304*(n+1)*(n+3)*(2*n+3)*(2*n+7)*(4*n+7)*(4480*n^3+38896*n^2+109408*n+100035)
p2(n)=2*(n+1)*(n+2)*(2*n+3)*(2*n+5)*(4*n+7)*(4*n+9)*(4*n+11)*(31360*n^3+310672*n^2+1020904*n+1112883)
p3(n)=-(n+1)*(n+2)*(n+3)*(2*n+3)*(2*n+5)*(2*n+7)*(4*n+7)*(4*n+9)*(4*n+11)*(4*n+13)*(4*n+15)*(40*n+113)
```
For D=q∂q the homogeneous annihilator is ∑_{j=0}³ q^(3−j) p_j(D−j). The potentially missing start equations at n=−3,−2,−1 vanish termwise for j with n+j≥0, by direct substitution in the four polynomials. No auxiliary Euler factor is needed. The exponent degrees 6,8,10,12 imply exact order twelve for this operator. Its highest ∂q¹² coefficient is the nonzero rational constant [n¹²]p3 times q¹². To replay, run the signed-minor code in the distinct-pin connection note; evaluate list(map(s.factor,p)), then assert all(h.subs(n,i)==0 for i in (-3,-2,-1) for j,h in enumerate(p) if i+j>=0).

## Two further singular points of the analytically continued density

Here λ is dual to x, not to q. Start from the compact Laplace density f of the lower-five note. For 1<λ<3/2 set Π=−Eλ f, with Eλ=λ∂λ. The endpoint term from differentiating f is zero because H(1)=0; the differentiated integrable inverse square root gives
Π(λ)=∫_{2λ}³ (w−λ)(6−w)(3−w) / sqrt((6−w)(3−w)(w−2)(w−2λ)) dw.
All irrelevant overall constants are the same on analytic continuation; μ=−(Eλ−2)Π exactly. The square root is positive inside the initial interval. Substitute w=2λ+(3−2λ)v, 0<v<1, cancel the pair of factors from w−2λ and 3−w, and use the analytic continuation of the common factor 3−2λ rather than its absolute value. The remaining radical from (6−w)(w−2) is positive for the entire swept real interval with 1<λ<3. This verifies continuation through the shrinking cycle at λ=3/2 (the analytic continuation is not the physical density extended by zero at that endpoint). The resulting formula for λ>3/2 has the integration over [3,2λ] with positive sqrt and an overall sign that can be tracked from (3−2λ); for the nonvanishing proof any common nonzero sign is immaterial. In fact Π is positive on both sides near this threshold because the explicit substituted expression contains (3−2λ)² times an integral of positive functions.

Now λ→3 from below. Put δ=6−2λ, t=6−w. The piece near w=6 takes the form
∫_δ^ε sqrt(t)/sqrt(t−δ) A(t,δ) dt
with A real analytic and A(0,0) nonzero. In the positive continuation just specified A(0,0)=3 sqrt(3)/2: the non-vanishing multiplier is (w−λ)√((w−3)/(w−2)) evaluated at w=6, λ=3. Set t=u+δ and differentiate in δ. The endpoint term at u=ε−δ is bounded. The term from A differentiation is bounded, since √(u+δ)/√u is integrable with bounded integral, and replacing A(u+δ,δ) by A(0,0) in the singular derivative leaves another bounded integral. The remaining term is A(0,0)/2 times ∫₀^{ε−δ} du/[√u√(u+δ)]=−(A(0,0)/2) log δ+O(1). Thus the continued Π has a genuine δ log δ contribution, and μ=−(Eλ−2)Π is logarithmically singular at λ=3. The original compact distribution is zero there, but a continued germ from a smooth slab is not. Reflecting the initial even density gives the same result at λ=−3.

## Why the continued points count for the lower bound

Let a nonzero rational x-operator of order m annihilate the corner. Clear denominators first to a polynomial-coefficient identity ∑ p_j(x)∂_x^j Y=0. Compact distribution injectivity transforms this to ∑ p_j(−∂λ)λ^j μ=0; its highest derivative coefficient is a nonzero polynomial of degree ≤m. Distribution regularity forces this polynomial to vanish at the five singularities of the original distribution shown in the lower-five note. On the smooth source slab the same transformed equation is a holomorphic germ identity, hence persists on analytic continuation regardless of branch or traversed apparent singularity. At an ordinary point its continued solutions are holomorphic; therefore it also must vanish at both ±3 just proved. These seven points are distinct. The pullback q=x²/16 preserves differential order over the rational fields, so the lower bound is valid in both stated coordinates. Neither this proof nor the order-12 upper uses the three-dimensional discrete state as a scalar differential rank.

## Independent local elliptic density connection

On a smooth positive λ-slab, μ satisfies a third-order ordinary ODE with missing zeroth term: for y=μ′, the coefficient triple in derivative orders 0,1,2 is
3(2λ³+5λ²+24λ−72), 12λ(2λ³−3λ²−9λ+12), 4λ²(λ−3)(λ−1)(2λ−3).
This is a statement about analytic density germs, not a distribution-level annihilator across cut endpoints. It is not used in the lower bound. The equation reflects λ→−λ on a negative slab. The independent exact reduction below uses a quartic curve basis of three classes, allowing the infinity residue, and integrates exact differentials only on the closed lifted compact cycle.

```python
import sympy as s
x,w=s.symbols('x w'); K=s.QQ.frac_field(x); P=lambda q:s.Poly(q,w,domain=K); D=P(w-2*x); B=P((w-2)*(w-3)*(w-6)); F=B*D; KX=K.gens[0]
def red(N,m):
 for j in range(m,0,-1):
  yy=s.Rational(1,2)-j
  V=(N*s.invert(B,D)).rem(D).mul_ground(1/yy)
  N=(N-((V.diff()*D+V.mul_ground(yy))*B+(V*D*B.diff()).mul_ground(s.Rational(1,2)))).exquo(D)
 while N.degree()>=3:
  U=P(w**(N.degree()-3)); R=U.diff()*F+(U*F.diff()).mul_ground(s.Rational(1,2))
  N-=R.mul_ground(N.LC()/R.LC())
 return s.Matrix([[N.nth(i) for i in range(3)]])
A=s.Matrix.vstack(*(red(P(w**i),1) for i in range(3)))
def der(row): return (row.diff(x)+row*A).applyfunc(s.cancel)
pi=red(P((w-x)*(w-3)*(w-6)),0); rho=(2*pi-x*der(pi)).applyfunc(s.cancel)
for z in [pi,rho]:
 rows=[z]
 for j in range(3): rows.append(der(rows[-1]))
 p=[s.cancel((-1)**j*s.Matrix.vstack(*(rows[k] for k in range(4) if k!=j)).det()) for j in range(4)]
 den=s.lcm([s.denom(t) for t in p]);p=[s.cancel(t*den) for t in p]; q=s.gcd_list(p);p=[s.factor(t/q) for t in p]
 print('coeffs',p,flush=True)
 print('degrees',[s.degree(t,x) for t in p],flush=True)

```
