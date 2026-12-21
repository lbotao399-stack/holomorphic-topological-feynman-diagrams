# Every distinct-label first-prefactor cubic has generically nonzero next coefficient

For the specific fixed-source torus graph, let k be primitive with n=a·k,m=b_source·k nonzero and n≠±m. Normalize its reciprocal length to 1 by common Gram scaling. Use orthonormal a=(n,A), b_source=(m,B), d=(A,−n)/(nB−mA). The physical Gram condition is nB−mA≠0. Then **on every algebraic component of the exact second-prefactor zero cubic, the next relative coefficient S3 is not identically zero**. Hence for a uniquely shortest pair, any possible action larger than its reciprocal length action occurs only at finitely many normalized shapes per k, hence a locally finite collection of scale rays across the uniquely shortest chambers. No actual example of all-order first-density cancellation is claimed. Ties are not covered by this argument.

## Cubic irreducibility, with exactly one primitive exception

The polynomial numerator F for S2 was given in the shortest-action audit. Write F=F3+l_A A+l_B B, with homogeneous cubic F3 and
`
l_A=(m−n)(19m²+9mn−52n²),  l_B=3n(m−n)(11m−3n).
`
These are not both zero under our assumptions. Over C (and hence over R), any reducible cubic has a linear factor. Since F is odd, an affine-linear factor not through zero forces its reflection to divide F too; the remaining linear factor then passes through zero. A through-origin linear divisor must divide the nonzero linear part, so reducibility is equivalent to F3(l_B,−l_A)=0. Exact substitution gives
`
−468 n (m−n)^5 (m+n)(19m+61n)(19m²−46mn−37n²).
`
The quadratic's two ratios are irrational (discriminant 64·77). The sole new rational possibility is n/m=−19/61; primitivity and source-basis unimodularity make n=−19,m=61 up to pair sign. At that ratio
`F=3(A−B)(305A²+278AB+57B²+1106560).`
The conic is irreducible also over C: its homogeneous augmented matrix has determinant (305·57−139²)·1106560≠0. Thus it is enough to show nondivisibility by the one irreducible cubic in the ordinary case, and by each of the two components in the exceptional case.

## Exact third-coefficient construction and witnesses

Use K=2π, h=1/ξ, ρ=K h, normalized simplex phase, center c_bar, variance V, and the analytic multiplier H at (−i,0). Define U=15H/8+3i H_x/2+H_yy/2, D=5H/4+iH_x/2, e=K²V/2, and write c∇ for directional differentiation along c_bar. The exact third coefficient of one triple residue group is the real phase average of
`
−K³(c∇)³ H/6 + K³ V(c∇)D + K²(c∇)²U/2
− e [K²(c∇)²H/2 − K² V D − K(c∇)U]
+ e²[U−K(c∇)H]/2 + [K⁴V²/8−e³/6]H.
`
It follows by expanding the shifted mass, multiplier and first correction to the cubic-pole Gaussian integral; terms from unshifted higher Watson operators drop because the distinct-label leading phase average, real V average and required translated-center average vanish exactly. The m2 relative third coefficient is 8 times its simple-pole first Watson functional −H/8−iH_x/2+H_yy/2. Its multiplier at zero shift is −8(d·w)((a+b_source)·w)/[(s+9)(s+4)^3]; inversion makes its first shift dependence even in ρ.

For distinct integer labels x_j, the exact moment rule used by the replay is
`
E[P(t) exp(iK Σ t_j x_j)] = 2/(iK)^2 · Σ_j P(e_j+(iK)^−1 ∂_x) (1/∏_(l≠j)(x_j−x_l)).
`
This follows by polynomial differentiation of the simplex divided difference, evaluating all endpoint exponentials at one. The replay implements derivatives of the two linear denominators by a binomial/product rule, treating K exactly. No repeated-label extrapolation or phase rescaling is used. All expressions are rational functions of A,B with denominator nB−mA times nonzero fixed label differences. Clearing this denominator, S3 has polynomial degree at most seven (V³ times H and related terms are the highest possible weighted terms).

An exact complex test point suffices for polynomial nondivisibility, even when it is not a real Gram. At A=0, take B²=(m−n)(3n−11m)/3, which enforces S2=0. The replay simplifies the complete S3 there to
`8(47m+n)/[27(m−n)].`
Its denominator nB−mA is nonzero except when n/m=11/3; its value is nonzero except when n/m=−47. For those two rational ratios use B=0 and A²=−l_A/(15m) instead (this is on F=0 and A≠0). The full S3 there is
`−8(33m³+215m²n−52mn²−676n³)/[135m²(m−n)]`,
which equals −11676568/135 at (n,m)=(-47,1) and −896456/1215 at (11,3). For the reducible case (−19,61), the first A=0 witness is a nonzero point on the conic and has nonzero S3; the separate line A=B has S3 exactly 59/135 at A=B=1 (in fact the replay gives this constant along the line). Thus neither component is shared with the cleared S3 polynomial.

By Bézout, the zero sets of F and the cleared S3 have at most 3·7=21 isolated normalized complex intersections for each fixed primitive label pair, counting multiplicity; fewer need satisfy the real physical shape constraints or lie in a shortest chamber. Any compact SPD set has only finitely many possibly shortest integer vectors, so the remaining possibilities up to overall Gram scaling are locally finite. On the complement of these finite points along each cubic, first-density nonvanishing already follows from S3. At the finite candidates themselves one needs higher-order information; a genuine gap requires the entire first-action analytic density to vanish. This proof makes no claim about cancellations between tied modes.

## A=0 symbolic replay

```python
import sympy as s
from math import factorial as F,comb
n,m,Y,K=s.symbols('n m Y K',real=True,nonzero=True)
x,y=s.symbols('x y'); i=s.I; t=s.symbols('t:3',real=True)
from functools import lru_cache
@lru_cache(None)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
def moment(p,labels):
 total=[]
 for j in range(3):
  ll=[]
  for d,coeff in s.Poly(s.expand(p.subs(t[j],t[j]+1)),*t).terms():
   degree=sum(d)+2
   c=s.re(coeff*i**(-degree))
   if c:ll.append(2*c/K**degree*Dder(tuple(labels),j,d))
  total.append(s.factor(s.together(sum(ll))))
 return s.factor(s.together(sum(total)))
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))
a=s.Matrix([n,0]);b=s.Matrix([m,Y]);d=s.Matrix([0,-1/Y])
outs=[]
for vs,I,labels in [([a,b,-b],b,[n,m,-m]),([b,a,-a],a,[m,n,-n])]:
 q=x*x+y*y; H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
 U=15*H/8+3*i*s.diff(H,x)/2+s.diff(H,y,2)/2
 D=5*H/4+i*s.diff(H,x)/2
 c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
 derv=lambda p,k:sum(comb(k,j)*c[0]**j*c[1]**(k-j)*eval0(s.diff(p,x,j,y,k-j)) for j in range(k+1))
 e=K*K*V/2
 P3=-K**3*derv(H,3)/6+K**3*V*derv(D,1)+K*K*derv(U,2)/2-e*(K*K*derv(H,2)/2-K*K*V*eval0(D)-K*derv(U,1))+e*e*(eval0(U)-K*derv(H,1))/2+(K**4*V*V/8-e**3/6)*eval0(H)
 out=moment(P3,labels); print('group',out,flush=True);outs.append(out)
G=s.factor(s.together(sum(outs)+s.Rational(8,27)));print('full',G,flush=True)
Hroot=s.factor(s.together(G.subs(Y**4,((m-n)*(3*n-11*m)/3)**2).subs(Y**2,(m-n)*(3*n-11*m)/3)))
print('root',Hroot,flush=True)

```

## B=0 symbolic replay (the exceptional witness ratios)

```python
import sympy as s
from math import factorial as F,comb
n,m,Y,K=s.symbols('n m Y K',real=True,nonzero=True)
x,y=s.symbols('x y'); i=s.I; t=s.symbols('t:3',real=True)
from functools import lru_cache
@lru_cache(None)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
def moment(p,labels):
 total=[]
 for j in range(3):
  ll=[]
  for d,coeff in s.Poly(s.expand(p.subs(t[j],t[j]+1)),*t).terms():
   degree=sum(d)+2
   c=s.re(coeff*i**(-degree))
   if c:ll.append(2*c/K**degree*Dder(tuple(labels),j,d))
  total.append(s.factor(s.together(sum(ll))))
 return s.factor(s.together(sum(total)))
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))
a=s.Matrix([n,Y]);b=s.Matrix([m,0]);d=s.Matrix([-1/m,n/(m*Y)])
outs=[]
for vs,I,labels in [([a,b,-b],b,[n,m,-m]),([b,a,-a],a,[m,n,-n])]:
 q=x*x+y*y; H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
 U=15*H/8+3*i*s.diff(H,x)/2+s.diff(H,y,2)/2
 D=5*H/4+i*s.diff(H,x)/2
 c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
 derv=lambda p,k:sum(comb(k,j)*c[0]**j*c[1]**(k-j)*eval0(s.diff(p,x,j,y,k-j)) for j in range(k+1))
 e=K*K*V/2
 P3=-K**3*derv(H,3)/6+K**3*V*derv(D,1)+K*K*derv(U,2)/2-e*(K*K*derv(H,2)/2-K*K*V*eval0(D)-K*derv(U,1))+e*e*(eval0(U)-K*derv(H,1))/2+(K**4*V*V/8-e**3/6)*eval0(H)
 out=moment(P3,labels); print('group',out,flush=True);outs.append(out)
q=x*x+y*y; HH=-8*(d[0]*x+d[1]*y)*((n+m)*x+Y*y)/((q+9)*(q+4)**3)
Smp=8*eval0(-HH/8-i*s.diff(HH,x)/2+s.diff(HH,y,2)/2)
G=s.factor(s.together(sum(outs)+Smp));print('full',G,flush=True)

lA=19*m**3-10*m*m*n-61*m*n*n+52*n**3
Hroot=s.factor(s.together(G.subs(Y**4,(-lA/(15*m))**2).subs(Y**2,-lA/(15*m))))
print('root',Hroot,flush=True)
print('special',[(p,q,Hroot.subs({n:p,m:q})) for p,q in [(-47,1),(11,3)]],flush=True)

```

## Exceptional line replay for (−19,61)

```python
import sympy as s
from math import factorial as F,comb
n,m=s.Integer(-19),s.Integer(61);K=s.symbols('K',real=True,nonzero=True);Y=s.symbols('Y',real=True,nonzero=True)
x,y=s.symbols('x y'); i=s.I; t=s.symbols('t:3',real=True)
from functools import lru_cache
@lru_cache(None)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
def moment(p,labels):
 total=[]
 for j in range(3):
  ll=[]
  for d,coeff in s.Poly(s.expand(p.subs(t[j],t[j]+1)),*t).terms():
   degree=sum(d)+2
   c=s.re(coeff*i**(-degree))
   if c:ll.append(2*c/K**degree*Dder(tuple(labels),j,d))
  total.append(s.factor(s.together(sum(ll))))
 return s.factor(s.together(sum(total)))
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))
LA=19*m**3-10*m*m*n-61*m*n*n+52*n**3; LB=33*m*m*n-42*m*n*n+9*n**3
r=s.factor(-LA/LB);a=s.Matrix([n,Y]);b=s.Matrix([m,r*Y]);d=s.Matrix([Y,-n])/(n*r*Y-m*Y);print('line ratio',r,flush=True)
outs=[]
for vs,I,labels in [([a,b,-b],b,[n,m,-m]),([b,a,-a],a,[m,n,-n])]:
 q=x*x+y*y; H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
 U=15*H/8+3*i*s.diff(H,x)/2+s.diff(H,y,2)/2
 D=5*H/4+i*s.diff(H,x)/2
 c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
 derv=lambda p,k:sum(comb(k,j)*c[0]**j*c[1]**(k-j)*eval0(s.diff(p,x,j,y,k-j)) for j in range(k+1))
 e=K*K*V/2
 P3=-K**3*derv(H,3)/6+K**3*V*derv(D,1)+K*K*derv(U,2)/2-e*(K*K*derv(H,2)/2-K*K*V*eval0(D)-K*derv(U,1))+e*e*(eval0(U)-K*derv(H,1))/2+(K**4*V*V/8-e**3/6)*eval0(H)
 out=moment(P3,labels); print('group',out,flush=True);outs.append(out)
q=x*x+y*y; HH=-8*(d[0]*x+d[1]*y)*((n+m)*x+(1+r)*Y*y)/((q+9)*(q+4)**3)
Smp=8*eval0(-HH/8-i*s.diff(HH,x)/2+s.diff(HH,y,2)/2)
G=s.factor(s.together(sum(outs)+Smp));print('full',G,flush=True)
print('line Y=1',s.factor(G.subs(Y,1)),flush=True)

```
