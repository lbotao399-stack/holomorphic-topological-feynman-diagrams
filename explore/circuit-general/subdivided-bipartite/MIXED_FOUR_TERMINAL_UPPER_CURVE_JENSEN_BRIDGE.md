# Jensen curvature bound closes the upper-constant gap for b ≥ 9/5

For the original separated four-terminal middle source, **H is strictly negative at every finite real phase on the upper constant curve for every b≥9/5**. This extends the existing b≥5 theorem through the entire intermediate interval [9/5,5] with no positive-phase quadrature. The remaining b_C<b<9/5 is not covered by this theorem except the earlier local collision result.

## Curvature measure and its exact Jensen envelope

Use F=mathcalH/(b²√L(0)), G=e^(−ξ)F and G_j=G^(j)(0). On the upper C=0 curve the exact decreasing pushed density is negative throughout the interior. Hence
G''(s)=−∫_0^1 e^(−s w) dμ(w),
where dμ is the ordinary positive squared-endpoint-weight curvature measure, w=1−u. Its mass is −G_2>0 and its first moment is G_3>0; put a=G_3/(−G_2). For s≥0, Jensen gives G''(s)≤G_2 e^(−a s). Thus for any A≥a,
G(s) ≤ G_0+G_1 s+G_2(A s−1+e^(−A s))/A².
Also G′(s)≤G_1+G_2(1−e^(−A s))/A. Because G''<0 globally, when G_1>0 and G_0<0, all negative phases are negative.

- On the single chart b∈[9/5,2], t∈[.966,.9791], use A=21/40. The exact certificate proves G_1>0, G_2<0, G_3≤−A G_2, G_1+G_2/A<0, and G_0−G_2/A²<0 on the upper curve there. The envelope is at most G_0−G_2/A² for all s≥0, which proves negativity.
- On the five charts covering b∈[2,5], use A=11/20. Exact signs give G_1>0, G_2<0, G_3≤−A G_2, G_1<−(5/3)G_2, and 5G_1²<4G_0G_2. The basic exponential inequality e^(11/4)>12 (proved by its positive polynomial lower bound) gives (1−e^(−5A))/A>5/3, so G′(5)<0. For 0≤s≤5 the envelope integral (As−1+e^(−As))/(A²s²)=∫_0^1(1−v)e^(−Asv)dv decreases in s and is greater than 1/5 at its right endpoint (even dropping the positive final exponential). Therefore G(s)≤G_0+G_1s+G_2s²/5. The checked discriminant is negative and the parabola opens down, ruling out any s∈[0,5]. For s>5 strict concavity and G′(5)<0 rule out a later zero.

## Exact on-curve derivative reduction and continuous certificate

Let M_k be the tilted arcsine moment of x^k with density (1−q x)^(-1/2), divided by its positive zeroth moment, so M_0=1, M_1=m. The endpoint-vanishing derivative of x^(k+1/2)(1−x)^(1/2)(1−q x)^(1/2) yields
(k+1/2) M_k − (k+1)(1+q) M_(k+1) + (k+3/2)q M_(k+2)=0.
For the (1−q x)^(-3/2) moments J_k, the same normalized denominator gives J_0=(1−q m)/(1−q), J_(k+1)=(J_k−M_k)/q. The J_0 identity follows from the zero integral of the derivative of √[x(1−x)]/√(1−q x), combined with the two adjacent J recurrences; the (+1/2) moments are M_k−q M_(k+1). Thus all four F derivatives at zero reduce exactly to linear forms in m times the same positive arcsine zeroth moment. The substitution m=−A_poly/B_poly is made **only because C=0**. After the binomial conversion from F derivatives to G derivatives, multiply the resulting rational forms by the positive common denominator 30240 b t^4(b−1)(b+1)^2(t+1)(−B_poly). This gives explicit polynomials. The asserted inequalities, including the quadratic discriminant, reduce to polynomial signs, checked by exact tensor Bernstein coefficients.

The five [2,5] charts are [2,2.25]×[.951,.967], [2.25,2.5]×[.940,.955], [2.5,3]×[.923,.942], [3,4]×[.898,.924], and [4,5]×[.883,.900]. Each entire segment of the true upper curve is enclosed: the endpoint pin signs are certified by the exact positive moment series and the known monotonicity of t_*. All polynomial coefficients have the required strict sign on each full chart. The separate [9/5,2] certificate uses the same reduction with the simpler asymptotic Jensen bound. Both replays passed exact assertions. This procedure uses zero-phase derivatives only and does not identify any of these off-curve polynomial expressions with the physical amplitude away from C=0.

## Exact replays

Run with Python and SymPy. The first replay checks the five moderate-ratio rectangles. The second checks the single lower-ratio rectangle.

```python
import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L

q=(bs+1)*t/(bs*(1+t));ps=[2,2,1,0]
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j/bs**2*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
AP=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BP=-bs**3*t*t-2*bs**3*t-bs**3-12*bs**2*t*t+10*bs**2*t+6*bs**2+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
m=s.symbols('m')
M=[s.S(1),m]
for k in range(12):
 M.append(s.factor(((k+1)*(1+q)*M[k+1]-(k+s.Rational(1,2))*M[k])/((k+s.Rational(3,2))*q)))
J=[s.factor((1-q*m)/(1-q))]
for k in range(12):J.append(s.factor((J[k]-M[k])/q))
def moment(k,p):
 if p==1:return M[k]
 if p==0:return M[k]-q*M[k+1]
 return J[k]
fs=[]
for n in range(4):
 f=s.factor(sum(s.factorial(n)/s.factorial(n-j)/(n+1)*v*moment(k+n-j,p) for j,(p,U) in enumerate(zip(ps,Qs)) if j<=n for (k,),v in U.terms()))
 fs.append(f)
G=[s.factor(sum(s.binomial(n,j)*(-1)**(n-j)*fs[j] for j in range(n+1)).subs(m,-AP/BP)) for n in range(4)]

from fractions import Fraction as F
from math import comb,factorial
from itertools import product
D0=30240*bs*t**4*(bs-1)*(bs+1)**2*(t+1)*(-BP)
H=[s.Poly(s.cancel(D0*g),bs,t).as_expr() for g in G]
tests=[H[1],-H[2],-3*H[1]-5*H[2],-20*H[3]-11*H[2],4*H[0]*H[2]-5*H[1]**2]
def check_sign(b,tv,sign):
 q0=(b+1)*tv/(b*(1+tv));assert q0<F(7,8)
 def mom(k):
  def c(n):return F(comb(2*n,n)*comb(2*(n+k),n+k),4**(2*n+k))*q0**n
  v=sum(c(n) for n in range(160));return v,v+8*c(160)
 a,d=mom(0),mom(1)
 A=F(AP.subs({bs:b,t:tv}));B=F(BP.subs({bs:b,t:tv}))
 vals=[A+B*d[0]/a[1],A+B*d[1]/a[0]]
 assert min(sign*v for v in vals)>0
u,v=s.symbols('u v')
def bern(expr,b0,b1,t0,t1):
 pp=s.Poly(expr.subs({bs:b0+(b1-b0)*u,t:t0+(t1-t0)*v}),u,v)
 n,m=pp.degree_list()
 cs=dict(pp.terms())
 return {(i,j):sum(cs.get((a,b),0)*s.Rational(comb(i,a)*comb(j,b),comb(n,a)*comb(m,b)) for a in range(i+1) for b in range(j+1)) for i in range(n+1) for j in range(m+1)}
rows=[('2','2.25','.951','.967'),('2.25','2.5','.940','.955'),('2.5','3','.923','.942'),('3','4','.898','.924'),('4','5','.883','.900')]
for row in rows:
 b0,b1,t0,t1=map(F,row)
 check_sign(b1,t0,-1);check_sign(b0,t1,1)
 checks=[min(bern(g,b0,b1,t0,t1).values())>0 for g in tests]
 print(row,checks,flush=True);assert all(checks)
assert sum(F(11,4)**n/factorial(n) for n in range(6))>12
assert (F(11,4)-1)/(F(11,4)**2)>F(1,5)
```

```python
import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L

q=(bs+1)*t/(bs*(1+t));ps=[2,2,1,0]
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j/bs**2*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
AP=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BP=-bs**3*t*t-2*bs**3*t-bs**3-12*bs**2*t*t+10*bs**2*t+6*bs**2+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
m=s.symbols('m')
M=[s.S(1),m]
for k in range(12):
 M.append(s.factor(((k+1)*(1+q)*M[k+1]-(k+s.Rational(1,2))*M[k])/((k+s.Rational(3,2))*q)))
J=[s.factor((1-q*m)/(1-q))]
for k in range(12):J.append(s.factor((J[k]-M[k])/q))
def moment(k,p):
 if p==1:return M[k]
 if p==0:return M[k]-q*M[k+1]
 return J[k]
fs=[]
for n in range(4):
 f=s.factor(sum(s.factorial(n)/s.factorial(n-j)/(n+1)*v*moment(k+n-j,p) for j,(p,U) in enumerate(zip(ps,Qs)) if j<=n for (k,),v in U.terms()))
 fs.append(f)
G=[s.factor(sum(s.binomial(n,j)*(-1)**(n-j)*fs[j] for j in range(n+1)).subs(m,-AP/BP)) for n in range(4)]

from fractions import Fraction as F
from math import comb,factorial
from itertools import product
D0=30240*bs*t**4*(bs-1)*(bs+1)**2*(t+1)*(-BP)
H=[s.Poly(s.cancel(D0*g),bs,t).as_expr() for g in G]
tests=[H[1],-H[2],-3*H[1]-5*H[2],-20*H[3]-11*H[2],4*H[0]*H[2]-5*H[1]**2]
def check_sign(b,tv,sign):
 q0=(b+1)*tv/(b*(1+tv));assert q0<F(7,8)
 def mom(k):
  def c(n):return F(comb(2*n,n)*comb(2*(n+k),n+k),4**(2*n+k))*q0**n
  v=sum(c(n) for n in range(160));return v,v+8*c(160)
 a,d=mom(0),mom(1)
 A=F(AP.subs({bs:b,t:tv}));B=F(BP.subs({bs:b,t:tv}))
 vals=[A+B*d[0]/a[1],A+B*d[1]/a[0]]
 assert min(sign*v for v in vals)>0
u,v=s.symbols('u v')
def bern(expr,b0,b1,t0,t1):
 pp=s.Poly(expr.subs({bs:b0+(b1-b0)*u,t:t0+(t1-t0)*v}),u,v)
 n,m=pp.degree_list()
 cs=dict(pp.terms())
 return {(i,j):sum(cs.get((a,b),0)*s.Rational(comb(i,a)*comb(j,b),comb(n,a)*comb(m,b)) for a in range(i+1) for b in range(j+1)) for i in range(n+1) for j in range(m+1)}

tests=[H[1],-H[2],-21*H[1]-40*H[2],-40*H[3]-21*H[2],-441*H[0]+1600*H[2]]
rows=[('1.8','2','.966','.9791')]
for row in rows:
 b0,b1,t0,t1=map(F,row);check_sign(b1,t0,-1);check_sign(b0,t1,1)
 checks=[min(bern(g,b0,b1,t0,t1).values())>0 for g in tests]
 print(row,checks,flush=True);assert all(checks)
```
