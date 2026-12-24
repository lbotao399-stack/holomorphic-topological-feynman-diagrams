# Protected resonant uniquely-shortest directions (proof dependencies)

These are the orientations with a zero or repeated absolute source-projection label. The reciprocal primitive representatives, up to sign, are vertical, horizontal, zero-a and opposite-label. The [vertical result](torus_vertical_shortest_shells_no_action_gap.md) handles that direction even when tied.

## Unique horizontal

Normalize Q=[[1,c],[c,b]]. Unique shortest horizontal implies b<1 and |c|<1/2 by comparing the vertical and the two nearest nonaxial vectors. The exact relative second coefficient is 2N/[27b(b−c²)], with N=(24c−61)b²+(76c²−52c)b+52c³. For c=0 it is −122/27. On a physical zero with c≠0, N(c²)>0 and the concavity in b put it on the larger root. The exact general third jet (including the simple circle-mode-2 contribution) is

`g=−(216b³c+1307b³+360b²c³−2119b²c²+780b²c+1172bc⁴−1560bc³+780c⁵)/[108b(b−c²)²].`

For c>0 put x=b/c. The zero condition gives c=x(61x+52)/(24x²+76x+52), and g reduces exactly to −8(464x³+1761x²+1976x+676)/[27x²(8x+5)]<0. For c<0 put w=−c and x=b/w. N(3w/4)>0 implies x>3/4. The signed numerator of g reduces modulo N to −32w³F/(24w+61)², where
`F=(576w⁴−82224w³−37755w²+2951w+33124)x+73632w³+6604w²−33124w`.
Its x coefficient is positive on [0,1/2], and the degree-four Bernstein coefficients of F(w,3/4) on this interval are (24843,671333/32,1556221/96,174581/16,87713/16), all positive. Thus the third coefficient is again strictly negative at the second-order cancellation.

## Zero a-label and opposite labels

In the length-one zero-a frame let the active b source be (1,α) and the other source (0,β). At a second-coefficient zero, 24(α−β)β=19−9(α−β)², and the exact next relative coefficient is (8/81)[193−168(α−β)β]≥160/27.

In the opposite-label case align a by a sign but retain its original multiplier sign; use aligned transverse values A,B. The second-coefficient zero gives (A+B)²+4(A+B)(A−B)=28, so B(A+B)=(5(A+B)²−28)/8≥−7/2. The exact third-coefficient value at this zero is −(8/135)[36B(A+B)+221]≤−152/27. These are signed physical Watson coefficients including the simple term, not a phase-continuation prescription through repeated endpoints.

Independent weighted symbolic replays below check the horizontal, zero-a and opposite jets in that order. A separate exact substitution reproduced the two horizontal reductions and Bernstein vector.


```python
import sympy as s
from math import factorial
P=s.pi;i=s.I
cx,cy,V,v,t=s.symbols('cx cy V v t',real=True)
N=6
r,T=s.symbols('r T',positive=True)
al=s.symbols('al',real=True)
a0=2*P/T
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
def int1(g,x,c):
  g=s.Poly(s.expand(g),x)
  if g.is_zero:return s.S(0)
  pw=[0] if c else [s.S(1)]
  for n in range(1,g.degree()+1): pw.append(s.simplify((1-n*pw[-1])/c) if c else s.S(1)/(n+1))
  return s.expand(sum(a*pw[k[0]] for k,a in g.terms()))
def moment(g,A):
  if not A:return s.simplify(s.re(int1(2*s.integrate(s.expand(g),(v,0,1-t)),t,2*P*i)))
  z=s.Poly(s.expand(g),t); rate=-2*P*i
  F=s.expand(sum((-1)**j*s.diff(g,t,j)/rate**(j+1) for j in range(z.degree()+1))) if not z.is_zero else s.S(0)
  return s.simplify(s.re(2*(int1(F.subs(t,1-v),v,-2*P*i)-int1(F.subs(t,0),v,-4*P*i))))
S2=[]
for A in (0,1):
 Icy=al if A else r
 J=add(sc(x,T*A),sc(y,Icy));D=add(sc(x,al/(T*r)),sc(y,-1/r))
 num=sc(mul(D,J),-2); nx=add(sc(J,-2*al/(T*r)),sc(D,-2*T*A)); nxx=C(-4*al*A/r)
 H=mul(num,dinv)
 Hx=mul(add(nx,sc(mul(H,dx),-1)),dinv)
 Hxx=mul(add(nxx,sc(mul(H,dxx),-1),sc(mul(Hx,dx),-2)),dinv)
 K=mul(H,fun(q,-3)); Kp=add(mul(Hx,fun(q,-3)),sc(mul(H,fun(q,-4)),-3))
 Kpp=add(mul(Hxx,fun(q,-3)),sc(mul(Hx,fun(q,-4)),-6),sc(mul(H,fun(q,-5)),12))
 S=mul(sc(mul(u,fun(add(C(2),p),s.Rational(-1,2)),exp),8*s.sqrt(2)), add(sc(K,i),sc(mul(h,Kp),-2),sc(mul(h,h,Kpp),-i)))
 Cx=T*(1-t-2*v if A else t)
 Cy=r*t+al*(1-t-2*v) if A else al*t+r*(1-t-2*v)
 Vars=((T*T+al*al)*(1-t)+r*r*t if A else (T*T+al*al)*t+r*r*(1-t))-Cx**2-Cy**2
 for n in (1,2,3):
  parts=[]
  for j in range(n+1):
   l=n-j
   g=s.expand(S.get((j,2*l),0)).subs({cx:Cx,cy:Cy,V:Vars},simultaneous=True)
   parts.append(s.simplify(moment(g,A)*s.rf(s.Rational(1,2),l)))
  print(A,n,s.simplify(sum(parts)),flush=True)
  if n==3:S2.append(sum(parts))

x,y=s.symbols('x y');q=x*x+y*y
H=-8*(al*x/(T*r)-y/r)*(T*x+(al+r)*y)/((q+9)*(q+4)**3)
m2=8*(-H/8-i*s.diff(H,x)/2+s.diff(H,y,2)/2).subs({x:-i,y:0})
print('third_m2=',s.factor(m2));print('third_full=',s.factor(sum(S2)+m2))


```


```python
import sympy as s
from math import factorial
P=s.pi;i=s.I
cx,cy,V,v,t=s.symbols('cx cy V v t',real=True)
N=6
r=s.symbols('r',positive=True); T=s.S(1)
al=s.symbols('al',real=True)
a0=2*P/T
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
def int1(g,x,c):
  g=s.Poly(s.expand(g),x)
  if g.is_zero:return s.S(0)
  pw=[0] if c else [s.S(1)]
  for n in range(1,g.degree()+1): pw.append(s.simplify((1-n*pw[-1])/c) if c else s.S(1)/(n+1))
  return s.expand(sum(a*pw[k[0]] for k,a in g.terms()))
def moment(g,A):
  if not A:return s.simplify(s.re(int1(2*s.integrate(s.expand(g),(v,0,1-t)),t,2*P*i)))
  z=s.Poly(s.expand(g),t); rate=-2*P*i
  F=s.expand(sum((-1)**j*s.diff(g,t,j)/rate**(j+1) for j in range(z.degree()+1))) if not z.is_zero else s.S(0)
  return s.simplify(s.re(2*(int1(F.subs(t,1-v),v,-2*P*i)-int1(F.subs(t,0),v,-4*P*i))))
S2=[]
for A in (0,1):
 Icy=al if A else r
 J=add(sc(x,T*A),sc(y,Icy));D=sc(x,-1/T)
 num=sc(mul(D,J),-2); nx=add(sc(J,2/T),sc(D,-2*T*A)); nxx=C(4*A)
 H=mul(num,dinv)
 Hx=mul(add(nx,sc(mul(H,dx),-1)),dinv)
 Hxx=mul(add(nxx,sc(mul(H,dxx),-1),sc(mul(Hx,dx),-2)),dinv)
 K=mul(H,fun(q,-3)); Kp=add(mul(Hx,fun(q,-3)),sc(mul(H,fun(q,-4)),-3))
 Kpp=add(mul(Hxx,fun(q,-3)),sc(mul(Hx,fun(q,-4)),-6),sc(mul(H,fun(q,-5)),12))
 S=mul(sc(mul(u,fun(add(C(2),p),s.Rational(-1,2)),exp),8*s.sqrt(2)), add(sc(K,i),sc(mul(h,Kp),-2),sc(mul(h,h,Kpp),-i)))
 Cx=T*(1-t-2*v if A else t)
 Cy=r*t+al*(1-t-2*v) if A else al*t+r*(1-t-2*v)
 Vars=((T*T+al*al)*(1-t)+r*r*t if A else (T*T+al*al)*t+r*r*(1-t))-Cx**2-Cy**2
 for n in (1,2,3):
  parts=[]
  for j in range(n+1):
   l=n-j
   g=s.expand(S.get((j,2*l),0)).subs({cx:Cx,cy:Cy,V:Vars},simultaneous=True)
   parts.append(s.simplify(moment(g,A)*s.rf(s.Rational(1,2),l)))
  print(A,n,s.simplify(sum(parts)),flush=True)
  if n==3:S2.append(sum(parts))


xx,yy=s.symbols('xx yy');ss=xx*xx+yy*yy
HH=8*xx*(xx+(al+r)*yy)/((ss+9)*(ss+4)**3)
addm2=8*(-HH/8-i*s.diff(HH,xx)/2+s.diff(HH,yy,2)/2).subs({xx:-i,yy:0})
G=s.factor(sum(S2)+addm2);print('m2',s.factor(addm2));print('full',G);print('reduced',s.factor(s.rem(s.fraction(G)[0],19-9*al**2-6*al*r+15*r**2,al)))


```


```python
import sympy as s
from math import factorial
P=s.pi;i=s.I
cx,cy,V,v,t=s.symbols('cx cy V v t',real=True)
N=6
Ay,By=s.symbols('Ay By',real=True);n=1;R=s.S(1);r=s.S(1);a0=2*P;X=s.S(1);dx0=Ay/(By-Ay);dy0=-1/(By-Ay)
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
 for j in range(1,s.degree(g,v)+1):powers.append(s.simplify((-1+j*powers[-1])/(4*i*P*n)))
 return s.simplify(s.re(sum(c*powers[int(k[0])] for k,c in s.Poly(g,v).terms())))
sums=[]
for A in (0,1):
 sgn=-1 if A else 1
 Iy=Ay if A else By
 J=add(sc(x,sgn*X),sc(y,sgn*Iy));D=add(sc(x,dx0),sc(y,dy0))
 num=sc(mul(D,J),-2); nx=sc(add(sc(J,dx0),sc(D,sgn*X)),-2); nxx=C(-4*dx0*sgn*X)
 H=mul(num,dinv)
 Hx=mul(add(nx,sc(mul(H,dx),-1)),dinv)
 Hxx=mul(add(nxx,sc(mul(H,dxx),-1),sc(mul(Hx,dx),-2)),dinv)
 K=mul(H,fun(q,-3)); Kp=add(mul(Hx,fun(q,-3)),sc(mul(H,fun(q,-4)),-3))
 Kpp=add(mul(Hxx,fun(q,-3)),sc(mul(Hx,fun(q,-4)),-6),sc(mul(H,fun(q,-5)),12))
 S=mul(sc(mul(u,fun(add(C(2),p),s.Rational(-1,2)),exp),8*s.sqrt(2)), add(sc(K,i),sc(mul(h,Kp),-2),sc(mul(h,h,Kpp),-i)))
 sy=By if A else Ay; py=Ay if A else By
 Cx=X*(1-2*v);Cy=sy*t+py*(1-t-2*v)
 Vars=X*X+sy*sy*t+py*py*(1-t)-Cx**2-Cy**2
 for order in (1,2,3):
  parts=[]
  for j in range(order+1):
   l=order-j
   g=s.expand(S.get((j,2*l),0)).subs({cx:Cx,cy:Cy,V:Vars},simultaneous=True)
   parts.append(s.simplify(moment(g)*s.rf(s.Rational(1,2),l)))
  print(A,order,s.simplify(sum(parts)),flush=True)
  if order==3:sums.append(sum(parts))


print('combined m1 third',s.factor(sum(sums)))

xx,yy=s.symbols('xx yy');ss=xx*xx+yy*yy
HH=-8*(dx0*xx+dy0*yy)*((By-Ay)*yy)/((ss+9)*(ss+4)**3)
addm2=8*(-HH/8-i*s.diff(HH,xx)/2+s.diff(HH,yy,2)/2).subs({xx:-i,yy:0})
G=s.factor(sum(sums)+addm2);print('m2',s.factor(addm2));print('full',G);print('reduced at S2 zero',s.factor(s.rem(s.fraction(G)[0],5*Ay**2+2*Ay*By-3*By**2-28,Ay)))


```
