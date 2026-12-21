# Every shortest shell containing a vertical reciprocal pair keeps its action

Use the fixed-source torus convention and scale the primal Gram to Q=[[1,c],[c,b]], Δ²=b−c²>0. The representative vertical pair has squared reciprocal numerator 1 and length 1/Δ. The two mass-one group contributions at the first Watson order are both (8c+5)/9 in common relative units. The only possible cancellation at power ρ^(3/2) is therefore c=−5/8. All other pairs in the shortest shell are higher order at this power.

At c=−5/8, the squared reciprocal numerator of (1,−1) is b−1/4; vertical can be shortest only if b≥5/4. For |u|≥2 the numerator b u²−2cuv+v²≥(b−c²)u²≥55/16>1. For u=±1 the unique closest integer v to cu is respectively −1 and +1. Thus on the cancellation line there is either only the vertical pair (b>5/4) or precisely one additional tied pair represented by (−1,1) (b=5/4). No triple occurs at the vertical first-order zero.

The exact second vertical coefficient including the circle-mode-2 term is (685+904c)/108−(40+64c)π²/(108Δ²), equal to 10/9 on this line even as b varies. In the sole tie case the other pair has zero a label. Its length-normalized second coefficient is (2/27)[19+(−9α²−6αβ+15β²)/T²], with T=√55/8, α=5/8 and β=1 in the transverse representative chart; this equals 56/27. Hence the tied relative sum is 86/27>0, at power ρ^(5/2), and the shortest action survives. At a triple containing vertical, its first coefficient already cannot vanish, regardless of the other two pairs. This is a fixed-shell result for the specified real lateral-average comparison, not a statement about the imaginary Borel jump.

The following weighted residue replay independently reproduces the first group factors and full second vertical coefficient. The [corrected b=4 case](../torus/vertical-first-zero-second-saddle-positive.md) is a special instance, not a restriction on the polynomial identity.

```python
import sympy as s
from math import factorial
P=s.pi;i=s.I
cx,cy,V,v,t=s.symbols('cx cy V v t',real=True)
N=4
r=s.symbols('r',positive=True)
c=s.symbols('c',real=True)
a0=2*P/r
def C(f):return {(0,0):s.sympify(f)}
def add(*args):
 o={}
 for a in args:
  for k,x in a.items():o[k]=o.get(k,0)+x
 return o
def mul2(a,b):
 o={}
 for (j,l),x in a.items():
  for (m,n),y in b.items():
   k=(j+m,l+n)
   if 2*k[0]+k[1]<=N:o[k]=o.get(k,0)+x*y
 return o
def mul(*A):
 o=C(1)
 for a in A:o=mul2(o,a)
 return o
def sc(a,b):return {k:x*b for k,x in a.items()}
def fun(a,q):
 b=dict(a);c=b.pop((0,0),s.S(0));o=C(0);pw=C(1)
 for n in range(N+1):
  coef=s.exp(c)/factorial(n) if q=='exp' else s.binomial(q,n)*c**(q-n)
  o=add(o,sc(pw,coef));pw=mul(pw,b)
 return o
h={(1,0):s.S(1)}; z={(0,1):s.S(1)}; p=mul(z,z)
u=add(C(1),p); k=fun(add(mul(u,u),sc(mul(h,h),a0**2*V)),s.Rational(1,2))
x=add(sc(k,-i),sc(h,-a0*cx));y=add(mul(z,fun(add(C(2),p),s.Rational(1,2))),sc(h,-a0*cy))
a=add(mul(x,x),mul(y,y));den=mul(a,add(a,C(4))); dinv=fun(den,-1)
dx=mul(sc(x,4),add(a,C(2)));dxx=add(sc(add(a,C(2)),4),sc(mul(x,x),8))
q=sc(k,-2*i); exp=fun(sc(mul(h,fun(add(k,u),-1)) ,-a0**2*V),'exp')
def moment(g):
 g=2*s.integrate(s.expand(g),(t,0,1-v))
 powers=[0]
 for n in range(1,s.degree(g,v)+1):powers.append(s.simplify((-1+n*powers[-1])/(4*i*P)))
 return s.simplify(s.re(sum(c*powers[int(k[0])] for k,c in s.Poly(g,v).terms())))
S2=[]
for A in (0,1):
 J=add(sc(x,r),sc(y,A+c));D=add(sc(x,-(1+c)/r),y)
 num=sc(mul(D,J),-2); nx=add(sc(J,2*(1+c)/r),sc(D,-2*r)); nxx=C(4*(1+c))
 H=mul(num,dinv)
 Hx=mul(add(nx,sc(mul(H,dx),-1)),dinv)
 Hxx=mul(add(nxx,sc(mul(H,dxx),-1),sc(mul(Hx,dx),-2)),dinv)
 K=mul(H,fun(q,-3)); Kp=add(mul(Hx,fun(q,-3)),sc(mul(H,fun(q,-4)),-3))
 Kpp=add(mul(Hxx,fun(q,-3)),sc(mul(Hx,fun(q,-4)),-6),sc(mul(H,fun(q,-5)),12))
 S=mul(sc(mul(u,fun(add(C(2),p),s.Rational(-1,2)),exp),8*s.sqrt(2)), add(sc(K,i),sc(mul(h,Kp),-2),sc(mul(h,h,Kpp),-i)))
 sy=c if A else 1+c; py=1+c if A else c
 Cx=r*(1-2*v);Cy=sy*t+(1-t-2*v)*py
 Vars=r*r + sy**2*t+py**2*(1-t)-Cx**2-Cy**2
 for n in (1,2):
  parts=[]
  for j in range(n+1):
   l=n-j
   g=s.expand(S.get((j,2*l),0)).subs({cx:Cx,cy:Cy,V:Vars},simultaneous=True)
   parts.append(s.simplify(moment(g)*s.rf(s.Rational(1,2),l)))
  print(A,n,s.factor(sum(parts)),flush=True)
  if n==2:S2.append(sum(parts))

print('S2 full=',s.factor(sum(S2)-16*(1+c)/27))


```
