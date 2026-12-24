# Geometric exclusion for signed sums of two fully nonresonant shortest pairs

Let k=(x,y), l=(X,Y) be canonical reciprocal shortest representatives with common length λ, normalized mutual cosine |t|<1/2, and determinant δ=xY−yX=±1. Assume both pairs have distinct nonzero absolute source labels. Their complete signed relative second and third coefficients arise from exact numerators F,G as in the homogeneous/p-adic notes. The normalization used here is
`S₂=2F/[27 δ x²X²(1−t²)]`, `S₃=G/[108 δ x⁴X⁴(1−t²)²]`.
The determinant factor is a unit; F,G are the numerators built as −X² f+x² f' and −X⁴ g+x⁴ g' from the ordered frames. Define
```
h=1−t²,  S=x²+X²,  P=xX,  E=x²−X²,
C=S−2tP,  W=xy+XY−t(xY+Xy),  c=W/C=Q12/Q11.
```

**Exact similarity identity.** In the physical model considered here,
```
G−15 P² h F = −576 δ (x⁴+X⁴) C (W+5C/8) − 64 δ P⁴ h².
```
It is an exact identity of polynomials before imposing |δ|=1 and independently replayed below. Therefore a signed simultaneous zero can occur only on the exact candidate shear
`c_* = −5/8−P⁴h²/[9(x⁴+X⁴)C²].`
Because (C≥2|P|(1−|t|)), (x⁴+X⁴≥2P²), and |t|<1/2, every such common root must lie in
`−21/32<c<−5/8.`
In particular there can be no gap in any fully nonresonant open two-pair shape outside this narrow shear interval. The signed remainder at a leading-prefactor root is explicitly determined by the difference c−c_*. This is a global geometric exclusion, not a bounded scan or a theorem inside the entire remaining strip.

## A second uniform geometric restriction

For the exact candidate shear put α=8c_*+5, so −1/4<α<0. Pass from the integer variables to c using Y=(δ+Xy)/x and y=xc−δ(X−tx)/C. With this substitution the exact compact F identity is
```
F=
−(13/8)P² t E h(3−2α−α²) −104δ² P² t E h²/C²
+δ {2P² h(15−13hS/C)+α[3SC+26 t h P²(tS−2P)/C]} .
```
At t=0 its last bracket is (4P²−(8/3)P⁴/(x⁴+X⁴)≥(8/3)P²>0), and the other terms vanish. Thus a simultaneous zero cannot have exact orthogonality. Also if x²=X², unimodularity forces |x|=|X|=1 and c=W/C is a half-integer, which is impossible in the necessary shear interval. In the remaining cases the two terms of F not linear in δ have the same sign and total magnitude at least (39/8)P²h|tE|. For the bracket multiplying δ,
```
|2(15−13hS/C)|≤17,
|α| 3SC/(P²h)≤8/3,
|α|⋅26|t|⋅|tS−2P|/C≤39/4.
```
Indeed S/C≤2, hS/C∈[1−|t|,1+|t|], |P|≤S/2, x⁴+X⁴≥2P², and the exact expression for α applies to the second inequality. Because |δ|=1, at a zero these estimates imply
`0<|t|<7/|x²−X²|.`
This is a second, independent-in-scale exclusion for potential signed two-pair cancellations.

## One arithmetic representative at most for each first-coordinate pair

Orient x,X>0 (nonzero by resonance exclusion). For prescribed first coordinates and determinant sign, all integer solutions are related by (y,Y)→(y+sx,Y+sX), s∈ℤ. The corresponding c(t) translates by s. Also (c'(t)=δ(X²−x²)/C²), so the entire variation of the base c(t) over the open cosine interval is at most 4/S. For x²≠X² one has S≥5, and 4/S+1/32<1. There is thus **at most one integer representative of the common shear family** whose c(t) ever enters the required interval, even allowing different t for different representatives. Additionally, at the possible concurrent zeros, (|c(t)-c(0)|<28/S²) by the cosine bound. These are exact necessary constraints; they do not prove that the single remaining representative lacks a simultaneous root.

Every arbitrary Gram satisfying the two-pair shortest tie assumptions but violating one of these necessary conditions retains the true shortest action. Triple endpoints involve an extra mode and are already closed by independent proofs; no two-mode asymptotic is extended through them here.

## Exact symbolic replay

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

D=s.symbols('D')
F=s.Poly(s.cancel(pf.as_expr().subs(Y,(D+X*y)/x)),y)
G=s.Poly(s.cancel(pg.as_expr().subs(Y,(D+X*y)/x)),y)

h=1-t*t; c=s.symbols('c')
C=x*x+X*X-2*t*x*X
ys=x*c-D*(X-t*x)/C
Z=s.factor(F.as_expr().subs(y,ys))

a=s.symbols('a')
P=x*X; S=x*x+X*X; E=x*x-X*X
expected=-s.Rational(13,8)*P**2*t*E*h*(3-2*a-a*a)-104*D*D*P**2*t*E*h*h/C**2 + D*(2*P**2*h*(15-13*h*S/C)+a*(3*S*C+26*t*h*P**2*(t*S-2*P)/C))
assert s.cancel(Z.subs(c,(a-5)/8)-expected)==0
RR=s.expand(pg.as_expr()-15*x*x*X*X*h*pf.as_expr())
WW=x*y+X*Y-t*(x*Y+X*y); det=x*Y-X*y
assert s.expand(RR+576*det*(x**4+X**4)*C*(WW+5*C/8)+64*det*x**4*X**4*h*h)==0

assert s.cancel(s.diff(WW/C,t)-det*(X*X-x*x)/C**2)==0
assert s.Rational(8,39)*(17+s.Rational(8,3)+s.Rational(39,4))<7
assert s.Rational(4,5)+s.Rational(1,32)<1
print('global shear restriction, compact leading coefficient, and residual bounds checked')
```


Independent exact replay verified the stated bounds and identities. These results are scoped to the described parameter regions.
