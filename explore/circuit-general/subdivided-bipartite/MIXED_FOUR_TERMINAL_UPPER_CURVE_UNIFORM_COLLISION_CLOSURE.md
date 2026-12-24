# Uniform collision-endpoint closure: the entire finite upper constant curve is zero-free

For the original separated middle four-terminal source, at **every finite upper constant crossing** b>b_C and t=t_*(b), H is strictly negative at all finite real phases. The [previous positive-curvature-series theorem](MIXED_FOUR_TERMINAL_UPPER_CURVE_POSITIVE_CURVATURE_SERIES_BRIDGE.md) covered b≥1.55. The proof below is uniform down to t→1 and covers **every** b_C<b≤1.55, closing the gap without any repeated near-endpoint ratio charts. This is not a claim about C>0 or C<0 off the curve, about actual collision-pin graph identification, or about the lower constant curve.

## Exact endpoint chart and physical weights

Put ε=1−t, w=1−x (x is the original arcsine variable), L=1+a w with a=(b+1)t/(b−t). The exact high-derivative calculation uses the positive-normalized physical phase source
F(s)=E_arc[∫_0^1 e^(s x v) sum_(j=0)^3 (s x v)^j R_j(w) dv],
R_j(w)=(1−t) V_j(w,t/b) [2/(1+b)]^j (1−w)^(-j)√L.
This is the normalized mathcalH, differing from the previous F by the single positive factor b²√L(0); all sign comparisons and affine envelopes are unchanged. The apparent x denominators in R_j cancel identically in the finite rectangular extraction. The exact constant-curve sign check at b=31/20,t=.9985 gives C>0 there, hence t_*(31/20)>.9985. By strict decrease of the upper t_*(b), and b_C>1.533, the entire missing segment lies in the one endpoint chart 1.533≤b≤1.55, .9985≤t<1. On its C=0 portion G′(0)>0, where G=e^(−s)F. The replay proves this via its on-curve exact rational elimination m=−A_poly/B_poly and Bernstein signs on the one closed endpoint rectangle.

## One beta-derivative test uniform as ε→0

Taylor expand R_j=c_j+d_j w+E_j(w), with c_j=R_j(0), d_j=R_j'(0), and |E_j(w)|≤D_j w² on 0≤w≤1. The following **uniform exact** bounds suffice:
(D_0,D_1,D_2,D_3)=(17,7/2,3/10,(7/40)ε).
For the check put S_j=R_j/√L and divide S_3 by ε before differentiating. The derivative formula
R_j'' L^(3/2)=L² S_j''+a L S_j'−a² S_j/4
and its ε-divided counterpart reduce |R_j''|≤2D_j to a polynomial square comparison: if the right rational numerator/denominator is N/D, test (2D_j)^2 L³D²−N²>0 (use D_3/ε for the divided case). After exact factor cancellation the four test denominators are 1,1,25,25; every numerator has strictly positive tensors of Bernstein coefficients on the single (b,t,w) rectangle. No estimated numerical derivatives are used.

Choose the integer n=ceil√[3/(2ε)] and write h=1/n, z=εn². For 0<ε≤.0015 we have n≥32 and 3/2≤z≤8/5, by the two scalar rational inequalities in the replay. Let I_n=E_arc[x^n]>0 and set β_k=(1/2)_k/(n+1)_k, the exact mean of w^k under the tilted beta density proportional to x^n times the original arcsine weight. Also let a_j(n)=(n)_j/(n+1) with falling factorial (n)_j. From the exact phase formula, F_n/I_n=∑ a_j(n) E_n R_j, and F_(n+1)/I_n=∑ a_j(n+1) E_n[(1−w)R_j]. Thus for either linear combination below, its normalized contribution is E_n[(d+c w)R_j]. Use:
- d=a_j(n)−a_j(n+1), c=a_j(n+1), to test F_n−F_(n+1)>0;
- d=(n+1)a_j(n)−n a_j(n+1), c=n a_j(n+1), to test (n+1)F_n−n F_(n+1)<0.

The exact linear Taylor contribution is d(c_j+d_j β_1)+c(c_j β_1+d_j β_2); the absolute error is ≤D_j(|d|β_2+c β_3). Here c≥0 and the sign of d is known exactly by explicit rational factorization (positive for j=0 in the first test, positive for j=0,1 in the second, negative otherwise). Insert n=1/h and t=1−z h², add the four contributions and errors, and divide the first strict lower expression by h (positive physically). All expressions are rational, with exact extensions through h=0 after cancellation. The replay verifies that the lower bound for the first test and the negative upper bound for the second test have strictly positive Bernstein tensors on the **single** box [1.533,1.55]×[0,1/32]×[3/2,8/5] in (b,h,z). Denominator signs are checked factorwise (the factors come from b−t and positive beta/integer denominator terms). Enlarging that algebraic box need not extend the Taylor assumptions: actual pins also obey ε≤.0015, where the Taylor bounds were proved. The physical n can become arbitrarily large; only h is bounded.

## Full-phase conclusion and overlap

At C=0 the sharp decreasing-density theorem gives G''<0 and the positive-curvature-series affine bound from the previous bridge:
G(s)≤(N+2)F_(N+1)−(N+1)F_(N+2)+s[F_(N+2)−F_(N+1)] for s≥0.
Set N=n−1. The two beta tests make the intercept and slope strictly negative, hence positivity of phase cannot create any zero. Since G′(0)>0 and G(0)<0, strict concavity also gives G(s)<0 at every negative real s. All exact replays passed. The endpoint theorem reaches b=1.55 itself, where it meets the positive-curvature-series bridge, so the union covers the entire finite upper constant curve. This is an explicit uniform proof at the singular endpoint, not an appeal to an unquantified collision neighborhood.

## Three independent exact replays

Run each section separately with Python and SymPy.

### Taylor remainder bounds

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


w=s.symbols('w'); Tj=[s.factor(s.cancel((1-t)*v.subs(r,w)*(2/(1+bs))**j/(1-w)**j)) for j,v in enumerate(V)]

from fractions import Fraction as F
from itertools import product
from math import comb
def bcoeff(expr,vars,box):
 pp=s.Poly(expr,*vars); dd=pp.degree_list();aa={i:F(c) for i,c in pp.terms()}
 for k,n in enumerate(dd):
  lo,hi=map(F,box[k])
  U=[[sum(F(comb(j,l)*comb(i,l),comb(n,l))*lo**(j-l)*(hi-lo)**l for l in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)]
  aa={i:sum(U[i[k]][j]*aa.get(i[:k]+(j,)+i[k+1:],0) for j in range(n+1)) for i in product(*[range(m+1) for m in dd])}
 return aa,dd
def split(a,de,k):
 L={};R={};n=de[k]
 for i in product(*[range(x+1) if j!=k else [0] for j,x in enumerate(de)]):
  ix=lambda j:i[:k]+(j,)+i[k+1:]
  seq=[a[ix(j)] for j in range(n+1)]
  L[ix(0)]=seq[0];R[ix(n)]=seq[-1]
  for j in range(1,n+1):
   seq=[(x+y)/2 for x,y in zip(seq,seq[1:])]
   L[ix(j)]=seq[0];R[ix(n-j)]=seq[-1]
 return [L,R]
def prove(expr,vars,box,depth=10,axes=None):
 co,ds=bcoeff(expr,vars,box);todo=[(co,0)];leaves=0
 axes=axes or range(len(vars))
 while todo:
  a,k=todo.pop()
  if min(a.values())>0:leaves+=1;continue
  assert k<depth
  todo.extend((v,k+1) for v in split(a,ds,axes[k%len(axes)]))
 return leaves
a=(bs+1)*t/(bs-t); L=1+a*w
caps=[s.Rational(17),s.Rational(7,2),s.Rational(3,10),s.Rational(7,40)]
Bbox=[('1.533','1.55'),('.9985','1'),('0','1')]
for j,R in enumerate(Tj):
 S=s.cancel(R/(1-t)) if j==3 else R
 nn,dd=s.fraction(s.cancel(L**2*s.diff(S,w,2)+a*L*s.diff(S,w)-a*a*S/4))
 pol=s.factor((2*caps[j])**2*L**3*dd**2-nn**2)
 N,D=s.fraction(pol)
 Dsgn=s.sign(D.subs({bs:s.Rational(154,100),t:s.Rational(999,1000),w:0}))
 # Any residual denominator comes from b−t or its square/cube, both nonzero on box.
 assert Dsgn==1 or Dsgn==-1
 print('R2',j,prove(Dsgn*N,(bs,t,w),Bbox,12,axes=[2,2,0,2,1]),flush=True)
```

### Adjacent derivative signs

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


w=s.symbols('w'); Tj=[s.factor(s.cancel((1-t)*v.subs(r,w)*(2/(1+bs))**j/(1-w)**j)) for j,v in enumerate(V)]

from fractions import Fraction as F
from itertools import product
from math import comb
def bcoeff(expr,vars,box):
 pp=s.Poly(expr,*vars); dd=pp.degree_list();aa={i:F(c) for i,c in pp.terms()}
 for k,n in enumerate(dd):
  lo,hi=map(F,box[k])
  U=[[sum(F(comb(j,l)*comb(i,l),comb(n,l))*lo**(j-l)*(hi-lo)**l for l in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)]
  aa={i:sum(U[i[k]][j]*aa.get(i[:k]+(j,)+i[k+1:],0) for j in range(n+1)) for i in product(*[range(m+1) for m in dd])}
 return aa,dd
def split(a,de,k):
 L={};R={};n=de[k]
 for i in product(*[range(x+1) if j!=k else [0] for j,x in enumerate(de)]):
  ix=lambda j:i[:k]+(j,)+i[k+1:]
  seq=[a[ix(j)] for j in range(n+1)]
  L[ix(0)]=seq[0];R[ix(n)]=seq[-1]
  for j in range(1,n+1):
   seq=[(x+y)/2 for x,y in zip(seq,seq[1:])]
   L[ix(j)]=seq[0];R[ix(n-j)]=seq[-1]
 return [L,R]
def prove(expr,vars,box,depth=10,axes=None):
 co,ds=bcoeff(expr,vars,box);todo=[(co,0)];leaves=0
 axes=axes or range(len(vars))
 while todo:
  a,k=todo.pop()
  if min(a.values())>0:leaves+=1;continue
  assert k<depth
  todo.extend((v,k+1) for v in split(a,ds,axes[k%len(axes)]))
 return leaves
a=(bs+1)*t/(bs-t); L=1+a*w
caps=[s.Rational(17),s.Rational(7,2),s.Rational(3,10),s.Rational(7,40)]

h,z=s.symbols('h z');n=1/h
sub={t:1-z*h*h}
adjbox=[('1.533','1.55'),('0',F(1,32)),(F(3,2),F(8,5))]
R0=[s.factor(x.subs(w,0).subs(sub)) for x in Tj]
R1=[s.factor((x.diff(w).subs(w,0)+a*x.subs(w,0)/2).subs(sub)) for x in Tj]
B0=s.S(1);beta=[B0]
for k in range(3):beta.append(s.factor(beta[-1]*(s.Rational(1,2)+k)/(n+1+k)))
def ip(j,n):return s.prod(n-i for i in range(j))/(n+1)
def rational_proof(R,vs,box,label):
 num,den=s.fraction(s.factor(R)); fd=s.factor_list(den);sgn=s.sign(fd[0])
 for f,k in fd[1]:
  if k%2:
   c=bcoeff(f,vs,box)[0].values()
   if min(c)>=0 and max(c)>0:pass
   elif max(c)<=0 and min(c)<0:sgn=-sgn
   else:raise RuntimeError(('denominator unresolved',f))
 print(label,prove(sgn*num,vs,box,12,axes=[1,1,0,1,2]),flush=True)
for typ in range(2):
 V=E=0
 for j in range(4):
  l,r=ip(j,n),ip(j,n+1)
  d=s.factor(l-r) if typ==0 else s.factor((n+1)*l-n*r)
  c=r if typ==0 else n*r
  sg=s.sign(d.subs(h,s.Rational(1,100)))
  assert sg==(-1 if (j>0 if typ==0 else j>1) else 1)
  ff=s.fraction(s.factor(sg*d))[0]
  coef=bcoeff(ff,(h,),[(0,F(1,32))])[0].values()
  assert min(coef)>=0 or max(coef)<=0
  V+=d*(R0[j]+R1[j]*beta[1])+c*(R0[j]*beta[1]+R1[j]*beta[2])
  E+=caps[j]*(z*h*h if j==3 else 1)*(sg*d*beta[2]+c*beta[3])
 R=s.cancel((V-E)/h) if typ==0 else s.cancel(-V-E)
 rational_proof(R,(bs,h,z),adjbox,('adjacent',typ))
# Demonstrate the compact n window: n=ceil(sqrt(3/(2epsilon))).
assert F(3,2)/F(3,2000)>31**2
assert (F(8,5)-F(3,2)-F(3,2000))**2>4*F(3,2)*F(3,2000)
```

### Endpoint pin and initial derivative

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

# Work on the exact C=0 curve first so no symbolic m variable remains.
K2=s.QQ.frac_field(bs,t); kconv=K2.from_sympy
Qq=kconv(q); M=[K2.one,kconv(-AP/BP)]
for k in range(42):
 M.append(((k+1)*(1+Qq)*M[k+1]-(s.Rational(k)+s.Rational(1,2))*M[k])/((s.Rational(k)+s.Rational(3,2))*Qq))
J=[(1-Qq*M[1])/(1-Qq)]
for k in range(42):J.append((J[k]-M[k])/Qq)
def moment(k,p):
 if p==1:return M[k]
 if p==0:return M[k]-Qq*M[k+1]
 return J[k]
def f(n):
 return sum((kconv(s.factorial(n)/s.factorial(n-j)/(n+1)*v)*moment(k+n-j,p) for j,(p,U) in enumerate(zip(ps,Qs)) if j<=n for (k,),v in U.terms()),K2.zero)
from fractions import Fraction as F
from math import comb,factorial
from itertools import product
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
 pp=s.Poly(expr,bs,t);n,m=pp.degree_list()
 aa={i:F(v) for i,v in pp.terms()}
 # combined exact affine shift and Bernstein maps
 def mat(n,a,b):
  return [[sum(F(comb(j,k)*comb(i,k),comb(n,k))*a**(j-k)*(b-a)**k for k in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)]
 U=mat(n,b0,b1);V=mat(m,t0,t1)
 BB=[[sum(U[i][k]*aa.get((k,j),0) for k in range(n+1)) for j in range(m+1)] for i in range(n+1)]
 return {(i,j):sum(BB[i][k]*V[j][k] for k in range(m+1)) for i in range(n+1) for j in range(m+1)}
@__import__('functools').lru_cache(None)
def tests(N):
 a=f(N+1);b=f(N+2)
 vals=[f(1)-f(0),a-b,(N+1)*b-(N+2)*a]
 return [s.fraction(s.factor(v.as_expr())) for v in vals]
def check(N,b0,b1,t0,t1):
 b0,b1,t0,t1=map(F,(b0,b1,t0,t1))
 check_sign(b1,t0,-1);check_sign(b0,t1,1)
 checks=[]
 for n,d in tests(N):
  pol=s.factor_list(d);sgn=1 if pol[0]>0 else -1
  for fac,k in pol[1]:
   if k%2:
    cc=bern(fac,b0,b1,t0,t1).values()
    assert min(cc)>0 or max(cc)<0
    if max(cc)<0:sgn=-sgn
  mm=min(bern(sgn*n,b0,b1,t0,t1).values())
  checks.append(mm>0)
 print(N,b0,b1,t0,t1,checks,flush=True);assert all(checks)

check_sign(F(31,20),F(1997,2000),-1)
aa,bb=s.fraction(s.factor((f(1)-f(0)).as_expr()))
B0,B1,T0,T1=map(F,('1.533','1.55','.9985','1'))
ps=s.factor_list(bb);sgn=s.sign(ps[0])
for k,l in ps[1]:
 if l%2:
  a=bern(k,B0,B1,T0,T1).values()
  assert min(a)>0 or max(a)<0
  if max(a)<0:sgn=-sgn
assert min(bern(sgn*aa,B0,B1,T0,T1).values())>0
print('t*(1.55)>.9985 and G1>0 on upper curve in entire endpoint rectangle',flush=True)
```
