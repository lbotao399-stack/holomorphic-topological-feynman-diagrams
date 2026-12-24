# The exotic rational-cosine valuation occurs for the full exact coefficient system over Q₇

This establishes a concrete arithmetic limitation, **not a physical integer counterexample**. In the remaining fully nonresonant two-pair problem, an exotic prime valuation of a rational cosine would have (e=v_p(xX)>0) even and (k=-v_p(t)=3e/2). The exact cleared signed coefficient equations themselves admit this valuation over a p-adic field, with unimodular determinant exactly one. Thus ruling it out requires information beyond local solvability of the exact resultant system — e.g. simultaneous global integrality and the real cosine chamber.

## Explicit normalized fixture and Hensel proof

Use first reciprocal coordinates x=49, X=2 and write
```
Y=28+49z,     y=(49Y−1)/2,     t=w/343.
```
The determinant xY−Xy is identically 1 for every z. Let F be the cleared signed cubic second coefficient and
```
R=9(x⁴+X⁴)C(8W+5C)+8x⁴X⁴(1−t²)²,
C=x²+X²−2txX, W=xy+XY−t(xY+Xy).
```
The exact third identity (G−15 x²X²(1−t²) F=-8R) makes F=R=0 equivalent to F=G=0. Direct exact polynomial substitution puts (7³F) and (7⁴R) in (mathbb Z_7[z,w]), with reductions
```
fbar=w(2 w²z+3w²−2),    gbar=2w²(w−1)(w+1).
```
At (z,w)=(3,1), both vanish modulo 7. Their Jacobian there reduces to [[2,4],[0,4]] and has determinant 1 modulo 7 (the raw integer Jacobian can be represented by [[2,25],[0,4]]). Multivariate Hensel therefore supplies a unique lifted common zero in this residue ball. The reduction of (A/49), (A=(x+y)(x+2y)−(X+Y)(X+2Y)), at this lift is 1, so (v_7(A)=2). Also (v_7(xX)=2) and (v_7(t)=-3). These meet the exotic condition exactly.

The normalized p-adic cosine need not be a rational number and the lifted y,Y need not be ordinary integers. In fact the chosen horizontal pair independently belongs to a real no-gap sector. The example proves local consistency of both exact coefficients, not a contradiction to any real or physical theorem.

## The same local phenomenon is not tied to small first coordinates

More generally let x be any 7-adic integer with (x/49≡1 mod 7) and (X≡2 mod 7). Put (y=(xY-1)/X). Choose (Y_0≡0 mod 7) with (A(Y_0)≡0 mod 49), possible since (partial_YA≡1 mod 7) there. Write (Y=Y_0+49z), (t=w/343). Then (A/49≡a+z mod 7), where a is the residue at z=0. The same normalized dominant terms have reductions (w(2w²(a+z)-2)) and (2w²(w²-1)). At (w≡1,z≡1-a) their Jacobian is invertible. Thus infinitely many horizontal coordinate classes have exotic local solutions. This does not promise that the 7-adic solutions can simultaneously satisfy real-location or global integer-order constraints.

## Exact replay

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


p=s.Integer(7)
x0=p**2;X0=s.Integer(2);z,w=s.symbols('z w')
Y0=28+p*p*z;y0=(x0*Y0-1)/X0
C=x*x+X*X-2*t*x*X; W=x*y+X*Y-t*(x*Y+X*y)
R=9*(x**4+X**4)*C*(8*W+5*C)+8*x**4*X**4*(1-t*t)**2
subs={x:x0,X:X0,y:y0,Y:Y0,t:w/p**3}
f=s.Poly(s.expand(p**3*pf.as_expr().subs(subs,simultaneous=True)),z,w)
g=s.Poly(s.expand(p**4*R.subs(subs,simultaneous=True)),z,w)
def m(poly):
 return s.Poly.from_dict({k:int(c.p)*pow(int(c.q),-1,int(p))%int(p) for k,c in poly.terms()},(z,w),modulus=int(p))
a,b=m(f),m(g)

assert s.cancel(a.as_expr()-w*(2*w*w*z+3*w*w-2))==0
assert s.cancel(b.as_expr()-2*w*w*(w*w-1))==0
J=s.Matrix([a.as_expr(),b.as_expr()]).jacobian([z,w]).subs({z:3,w:1})
assert int(a.eval(z,3).eval(w,1))%7==0
assert int(b.eval(z,3).eval(w,1))%7==0
assert J.det()%7==1
Aval=s.cancel(((x0+y0)*(x0+2*y0)-(X0+Y0)*(X0+2*Y0))/p**2)
assert int(s.numer(Aval.subs(z,3)))*pow(int(s.denom(Aval.subs(z,3))),-1,7)%7==1
print('normalized exotic equations and Hensel Jacobian verified')
```

## This fixture's local cosine is provably not rational

One can eliminate y linearly by the quartic relation (equivalently set (c=c_*(t))). With (P=xX,S=x²+X²,E=x²-X²,B_4=x⁴+X⁴), set (L=9B_4C²,M=-8P⁴h²). Then (alpha=M/L) in the compact F formula; multiplying (F/(P²h)) by (8L²) gives the following polynomial in t alone:
```
J=−13tE(3L²−2LM−M²)−832tEhL²/C²
  +δ[16(15−13hS/C)L²+8ML(3SC/(P²h)+26t(tS−2P)/C)].
``
All displayed denominators cancel exactly. At the certified fixture x=49,X=2,δ=1, this polynomial is primitive irreducible of degree nine up to a nonzero constant. Its Hensel cosine therefore has degree nine over the rationals, even though it is an element of Q₇. This strengthens the scope distinction: the fixture is an actual algebraic local solution but **cannot** be a rational physical possibility. It does not prove rational cosine impossible for different first coordinates.

```python
import sympy as s
t=s.symbols('t');x,X,delta=map(s.Integer,[49,2,1])
P=x*X;S=x*x+X*X;E=x*x-X*X;B4=x**4+X**4;h=1-t*t;C=S-2*t*P
A=9*B4*C*C;B=-8*P**4*h*h
J=s.cancel(-13*t*E*(3*A*A-2*A*B-B*B)-832*t*E*h*A*A/(C*C)+delta*(16*(15-13*h*S/C)*A*A+8*B*A*(3*S*C/(P*P*h)+26*t*(t*S-2*P)/C)))
q=s.Poly(J,t).primitive()[1]
assert q.degree()==9 and q.is_irreducible and not q.ground_roots()
print('fixture cosine is an irreducible degree-nine algebraic number')
```
