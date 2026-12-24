# Any remaining physical two-pair cancellation must have rational cosine

This applies to the fixed-source torus graph, fully nonresonant shortest two-pair ties. Earlier results prove all unique, triple, and resonant shells protected. This note does not claim full closure of the remaining rational case. It proves a specific genuinely arithmetic reduction: if the signed total second and third coefficients of a physical integer-labeled open two-pair tie both vanish, its reciprocal cosine t has algebraic degree one over the rationals. Writing t=u/v in lowest terms with v>0 then gives the explicit denominator restrictions (v ∣  2(xX)^2), (v>|X²−x²|/7).

## Preliminaries and small-coordinate closure

Choose positive first reciprocal coordinates x<X, determinant δ=±1, and set
```
P=xX, S=x²+X², D=X²−x², d=X−x, B₄=x⁴+X⁴, β=S/(2P).
```
Equal first coordinates were already ruled out by the exact critical shear. For prospective simultaneous zeros the completed 10,000 exact targeted scan together with the extreme-aspect theorem proves that x≤1045 is impossible with no bound on X,y,Y. We will only need x≥1000 in the large-coordinate proof. Also (X⁴<8x⁵) is necessary by the independent extreme-aspect theorem.

The earlier arithmetic balanced argument, up to the rational-spacing step, already gives for x≥300 and (d³≤x²/4) that the primitive difference must be ((d,Y-y)=(36,−23)). Here no asymptotic comparison is necessary: substitute
`X=x+36,y=−(23x+δ)/36,Y=y−23`
into the exact F,R polynomials (definitions below). The exact resultant for either sign of δ has degree 39. Its rational roots are −36,−18,0 and −16 when δ=−1, or −36,−18,0 and −20 when δ=+1; multiplicities are 8,2,8,1, respectively. Thus no positive integer x is a root, and the **entire balanced sector x≥300, (d³≤x²/4)** is protected. The standalone symbolic replay is below. Therefore any residual candidate for x≥1000 also obeys (d³>x²/4).

The only possible endpoint common factors t=±1 were previously classified by (l ∓ k) equal to ±(0,1) or ±(8,−5). For x<X and x≥1000, the sum cannot be one of these, while the difference (8,−5) falls in the now-protected balanced sector (d=8). Hence both endpoint factors are nonzero in the remaining large-coordinate case.

## Endpoint ratios and the forced leftover root

Use the exact polynomials F,G from the earlier signed-sum formulas and
```
C(t)=S−2Pt,   W(t)=xy+XY−t(xY+Xy),  h=1−t²,
R=9 B₄ C(8W+5C)+8P⁴ h²,   G−15P² h F=−8δR .
```
The cubic coefficient of F is (f_3=-52P² A) with (A=(x+y)(x+2y)−(X+Y)(X+2Y)), and its quadratic coefficient is (f_2=-4P²δ). A nonresonant unimodular basis has A≠0 by the consecutive integer square-product argument from the parity theorem. The quartic R has quartic coefficient (r_4=8P⁴) and no cubic term. Where endpoint factors are nonzero,
`R(±1)/F(±1)=3 B₄(X∓x)²/(δS)`.
These have the same sign. If F divides R, its linear quotient is ((r_4/f_3)(t-f_2/f_3)), whose endpoint signs are opposite since (|f_2/f_3|=1/(13|A|)<1). Thus no irreducible cubic physical common-root factor is possible.

For a shared monic quadratic (Q(t)=t²+u t+v), write (F=f_3 Q(t)(t-s)) and (R=r_4 Q(t)(t²-u t+w)); the second factor in R uses its missing cubic term. Set (a=f_2/f_3=delta/(13A)), (kappa=-39 A B₄/(2δ P² S)). Evaluating the ratio at ±1 and subtracting gives (u=-kappa(S+2P s)), while u−s=a. The only possible leftover root is therefore
`s=−β+(β−a)/(1+2κP)`.
The denominator is nonzero since B₄≥P S and (|2κP|≥39|A|). We now exclude F(s)=0 uniformly at every remaining x≥1000.

## Explicit dominant coefficient bound at the forced root

From physical (c=c_*(t)∈(-21/32,-5/8)) and the transformed y,Y formulas,
```
A=−D(1+c)(1+2c)−δ(3+4c)(2P−tS)/C(t)+2D(1−t²)/C(t)² .
```
Here (-(1+c)(1+2c)≥3/32), (|3+4c|≤1/2), and (|(2P−tS)/C|≤1). Therefore A≥D/16 when D≥16. It follows (|1+2κP|>2D), so (|s+β|<β/D). Our remaining aspect bounds imply (D d²=d³(x+X)>x³/2>2S) when x≥1000, using (X<2x^{5/4}). Consequently (β/D<(β-1)/2) and
```
s<−1,  β/2≤|s|≤2β,  |1−s²|≥d²/(2P),  S≤C(s)≤3S .
```
Set (c(s)=W(s)/C(s)) and (alpha(s)=8c(s)+5). The exact difference (c(s)-c(t)=δD(s-t)/[C(s)C(t)]) gives (|c(s)-c(t)|≤5/(2P)) from the above bounds and |t|<1/2. Thus (-1/3≤alpha(s)≤1/12), using x≥1000 and the physical interval for alpha.

The exact compact F identity from the geometric obstruction remains a rational polynomial identity at s (where C(s)>0):
```
F(s)=−(13/8)P² s (−D) h_s(3−2α−α²)−104δ² P² s (−D) h_s²/C(s)²
 +δ {2P²h_s(15−13h_s S/C(s))+α[3S C(s)+26s h_s P²(sS−2P)/C(s)]},
 h_s=1−s² .
```
The first coefficient (3−2α−α²≥2). The relative magnitude of the δ² term against the first is at most (32|h_s|/C(s)²≤8/P²<1/2), since (C(s)≥2P|s|). Hence the combined magnitude of these two terms is at least (E_0=(13/8)P²|s|D|h_s|).

The three terms linear in δ have combined absolute magnitude relative to E₀ strictly less than
```
101 β/D + 15 S/(D d²) + 11 β/D
 < 112/(xd) + 120/x^(3/4) < 1 .
```
For the first bound use (|h_s| S/C(s)≤2β²), and (|s|≥β/2); for the middle use (|α|≤1/3), (C(s)≤3S), and (E_0≥(13/64) S D d²); for the last use ((|s|S+2P)/C(s)≤β+1). Then (β/D≤1/(xd)) and (S/D≤X/d); the arithmetic aspect conditions give (15X/d³<120/x^{3/4}). The final strict inequality follows at x≥1000, for instance from (x^{3/4}>160). Thus F(s)≠0 and the quadratic common-root alternative is excluded. Taken with the exact bounded closure this leaves only rational t as claimed.

For t=u/v lowest terms, clear denominators in R=0 to see (v² ∣  8P⁴(v²-u²)^2). Since gcd(v,v²−u²)=1, (,v² ∣ 8P⁴), equivalently (v ∣ 2P²). Also t≠0 and |t|<7/D by the geometric obstruction, so (v>D/7). These constraints do not imply the existence of an integer-labeled rational candidate.

## Exact balanced-difference replay and rational constants

```python
import sympy as s
x,X,y,Y,t,A,B,dx,dy,m=s.symbols('x X y Y t A B dx dy m')
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(P,A,B,dx,dy,m).terms()
def calc(n,j,N,J):
 h=1-t*t; a=N-t*n;b=J-t*j;d=n-j
 F=(15*j*a**3-(6*j+15*n)*a*a*b+(-9*j+6*n)*a*b*b+9*n*b**3)+h*(a*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+b*(33*j*j*n-42*j*n*n+9*n**3))
 G=0
 for (i,k,q,_,e),c in terms:
  r=2-(i+k-(1-q))//2
  G+=c*a**i*b**k*d**e*j**(5-i-k-e)*h**r*(a if q else -n)
 return F,G
f,g=calc(x+y,y,X+Y,Y)
F,G=calc(X+Y,Y,x+y,y)
pf=s.Poly(s.expand(-X**2*f+x*x*F),t)
pg=s.Poly(s.expand(-X**4*g+x**4*G),t)


h=1-t*t; C=x*x+X*X-2*t*x*X; W=x*y+X*Y-t*(x*Y+X*y)
Rprime=9*(x**4+X**4)*C*(8*W+5*C)+8*x**4*X**4*h*h
for d in [-1,1]:
 v={X:x+36,y:-(23*x+d)/36,Y:-(23*x+d)/36-23}
 p=s.fraction(s.factor(pf.as_expr().subs(v,simultaneous=True)))[0]
 q=s.fraction(s.factor(Rprime.subs(v,simultaneous=True)))[0]
 G=s.Poly(s.resultant(p,q,t),x)
 expected={-36:8,-18:2,0:8,(-16 if d==-1 else -20):1}
 assert G.degree()==39 and G.ground_roots()==expected
 print('fixed difference resultant verified',d,expected,flush=True)
assert 160**4<1000**3
assert s.Rational(112,1000)+s.Rational(120,160)<1
```
