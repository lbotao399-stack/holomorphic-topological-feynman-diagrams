# An unbounded arithmetic exclusion criterion for fully nonresonant two-pair seams

Let k=(x,y), l=(X,Y) be any fixed unimodular reciprocal basis in the original fixed-source torus problem, and assume both pairs have distinct nonzero absolute projected source labels. Normalize the reciprocal lengths to tie, with cosine t∈(−1/2,1/2). This note gives a simple sufficient p-adic criterion on their integer coordinates that rules out any shared root of the exact second and third relative coefficients, and hence any larger-than-shortest first action on the entire open seam. It is not a necessary criterion, and does not claim a general two-pair closure.

Suppose a prime p not equal to 2,3,13 divides x. Then X,y are units modulo p by unimodularity. Define
```
A₀=2y²−(X+Y)(X+2Y),
C=−65X³−299X²Y−442XY²+122Xy²−208Y³+208Yy².
```
Require all five quantities A₀, 13A₀−24y², 5X+8Y−8y, 5X+8Y+8y, C to be units modulo p. Under these explicit conditions, there is no common root of F_Σ,G_Σ, even algebraically over characteristic zero. The alternative criterion with k and l swapped follows by symmetry.

For example, modulo 7 the classes X=y=1 and Y=0 or 2 both pass. The actual integer family k=(7r,7r+1), l=(7r+1,7r+2) for r≥1 has determinant −1 and lies in the second class, with all four coordinates unbounded and no zero/repeated absolute label. Thus this covers more than a fixed-fan eventual bound and is independent of coordinate-box scans. Many other congruence classes pass, but no distribution or exhaustion assertion is needed.

## Proof by two p-adic root regimes

Work with exact cleared relative polynomials F,G from the distinct-label coefficient recipe, multiplied by the common unit δ=xY−yX if necessary. Explicitly, if f,g are the polynomial numerators in the frame of k and f',g' those in the frame of l before inserting the physical reciprocal determinant, set F=−X² f+x² f', G=−X⁴ g+x⁴ g'. Their physical denominators are nonzero on the stated open seam. A characteristic-zero common factor would have a common root in an algebraic closure of Q_p, so it is enough to exclude both regimes there. Write v for the p-adic valuation.

* **Integral root, v(t)≥0.** Modulo p, the exact F is its x=0 specialization `3X⁴y(−5X−8Y+8ty)`. Its only possible reduction is t₀=(5X+8Y)/(8y). Put R=G+(24X⁴−48X³tx)F. As an integer polynomial in all coordinates, x² divides R exactly. Therefore at a common root the reduction of R/x² must be zero. At t=t₀ and x=0 that quotient is exactly
`3X⁶(−5X−8Y+8y)(5X+8Y+8y) C/(16y³)`,
nonzero by the residue hypotheses. The argument applies also to integral roots in ramified extensions: reduction is taken in the algebraic closure of the residue field and the linear equation still forces the same t₀.

* **Nonintegral root, v(t)<0.** Put e=v(x)>0. The constant term of F has v≥0, its linear coefficient is a unit (the x=0 value is 24X⁴y²), its quadratic coefficient has valuation at least 2e, and its cubic coefficient has valuation exactly 2e since its x²-normalized value is −52X²A₀. The quadratic term is strictly higher in valuation than the cubic term at v(t)<0, and the constant term is strictly higher than the linear term. A zero forces equality of the other two valuations, hence v(t)=−e. Write w=xt, a unit. Both xF(w/x) and xG(w/x) are integer polynomials in x and w. Their x=0 specializations satisfy
```
Fbar=−52X²A₀w³+24X⁴y²w,
Gbar+15X²w²Fbar=576X⁷y²w(2w−X).
```
A shared root thus forces w=X/2 and Fbar=0 in the residue field. But Fbar(X/2)=−X⁵(13A₀−24y²)/2, nonzero by hypothesis.

This eliminates all p-adic common roots and therefore all real simultaneous leading/next coefficient zeros, without assuming anything about further physical sectors. At a given real t, if F is zero then G is nonzero and the minimal action survives at the next power. The exact sufficient physical no-gap conclusion does not assert interchange of small-ρ limits across distinct shapes.

## Exact identities replay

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

w=s.symbols('w')
A0=2*y*y-(X+Y)*(X+2*Y)
C=-65*X**3-299*X*X*Y-442*X*Y*Y+122*X*y*y-208*Y**3+208*Y*y*y
F0=pf.as_expr().subs(x,0)
assert s.expand(F0-3*X**4*y*(-5*X-8*Y+8*t*y))==0
t0=(5*X+8*Y)/(8*y)
R=s.Poly(pg.as_expr()+(24*X**4-48*X**3*t*x)*pf.as_expr(),x)
assert R.nth(0)==R.nth(1)==0
assert s.cancel(R.nth(2).subs(t,t0)-3*X**6*(-5*X-8*Y+8*y)*(5*X+8*Y+8*y)*C/(16*y**3))==0
Fbar=s.cancel(x*pf.as_expr().subs(t,w/x)).subs(x,0)
Gbar=s.cancel(x*pg.as_expr().subs(t,w/x)).subs(x,0)
assert s.expand(Fbar-(-52*X*X*A0*w**3+24*X**4*y*y*w))==0
assert s.expand(Gbar+15*X*X*w*w*Fbar-576*X**7*y*y*w*(2*w-X))==0
assert s.cancel(Fbar.subs(w,X/2)+X**5*(13*A0-24*y*y)/2)==0
for values in [{X:1,y:1,Y:0},{X:1,y:1,Y:2}]:
 assert all(int(q.subs(values))%7 for q in (A0,13*A0-24*y*y,5*X+8*Y-8*y,5*X+8*Y+8*y,C))
print('all p-adic exclusion identities verified exactly')
```

## Exact classification of the repeated spurious endpoint gcd factors

Although t=±1 is outside the physical open interval, exact gcd searches often detect these roots. They admit a complete structural explanation. For ε=±1 write a=X−ε x, b=Y−ε y. The same generic numerator convention gives
```
F(ε)=3 δ a (X²+x²)(5a+8b),
G(ε)=−72 δ a³ (X⁴+x⁴)(5a+8b).
``
By unimodularity, l−ε k is primitive. Thus the shared root at ε occurs precisely when l−ε k=±(0,1) or l−ε k=±(8,−5). No other endpoint gcd is possible. These arithmetic factors neither correspond to valid shortest ties nor signal physical gaps. The p-adic unit exclusion of (5X+8Y)±8y in the main result is consistent with this exact degeneracy at primes dividing x.


Independent exact replay verified the stated bounds and identities. These results are scoped to the described parameter regions.
