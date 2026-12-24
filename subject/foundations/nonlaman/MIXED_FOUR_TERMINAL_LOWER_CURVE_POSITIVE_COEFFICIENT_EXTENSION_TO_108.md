# Exact two lower-curve roots for every 1.08≤b<1.4

The actual finite lower constant curve now has exactly two simple finite real roots, one negative and one positive, for **every 1.08≤b<1.4**. This closes the continuous interval [1.08,1.15] by the same weighted-impulse principle as the [previous lower-curve positive-coefficient bridge](MIXED_FOUR_TERMINAL_LOWER_CURVE_POSITIVE_COEFFICIENT_BRIDGE.md). The unique negative root was already proved in this whole interval by the one-sided curvature comparison.

Use F=mathcalH/(b²√L(0)), F_n=F^(n)(0), q_n=F_(n+1)−F_n. The established inequality for n≥N is q_n≤q_N+I_N, with I_N normalized positive density impulse ∫u^N(1−u)ρ_+(u)du/(π b²√L0). Take N=16 on the three continuous charts
[1.08,1.10]×[.9332,.9515], [1.10,1.125]×[.9062,.9335], [1.125,1.15]×[.8734,.9065].
They enclose the actual curve by the earlier exact constant endpoint signs. The same signed derivative integration as in the N=8 proof, but with w endpoint cutoff u=.98, yields I_16<27/1600000 on each chart (displayed upper bounds 1.33066×10^-5,1.66539×10^-5,1.67050×10^-5). Both the strictly decreasing initial/final bands and the negative cumulative density bound at u=.98 are checked; thus all positive support is included, with no omitted endpoint impulse. The rational mass replay verifies the threshold itself strictly.

For the coefficient inequality, remove the common positive tilted zeroth moment M0. On these charts M0>27/20 by its first ten positive series terms at the exact minimum q≥(43/23)(4367/9367). Along C=0 use exact rational moment reduction and verify F_1,…,F_8>0, F_n−F_(n+1)>0 for 8≤n≤15, and (F_16−F_17)/M0>1/80000. Consequently q_16<−27/1600000 and all q_n<0 for n≥16. Together with the checked intermediate differences this means the coefficient sequence decreases after index 8; the origin sign supplies F_0>0. The same single-sign-change argument proves a unique simple positive root. The interval proof uses one small exact adaptive subdivision of the first chart (five sign-certified leaves and two excluded by the exact C condition), and a single cell each for the other charts. Both exact replays passed.

This leaves the interval 1<b<1.08 outside the qualitative small-h exact-two theorem without a numeric overlap. No off-curve or four-root claim is made.

## Exact symbolic replays

Run each block separately with Python and SymPy.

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
for k in range(40):
 M.append(((k+1)*(1+Qq)*M[k+1]-(s.Rational(k)+s.Rational(1,2))*M[k])/((s.Rational(k)+s.Rational(3,2))*Qq))
J=[(1-Qq*M[1])/(1-Qq)]
for k in range(40):J.append((J[k]-M[k])/Qq)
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
def pf(rr):
 n,d=s.fraction(s.factor(rr.as_expr()))
 return n,s.factor_list(d)
def sgt(rr,bb):
 n,pol=pf(rr);sgn=s.sign(pol[0])
 for fac,k in pol[1]:
  if k%2:
   ccs=bern(fac,*bb).values()
   assert min(ccs)>0 or max(ccs)<0
   if max(ccs)<0:sgn=-sgn
 return min(bern(sgn*n,*bb).values())>0


def mt(q):
 def mm(k):
  def a(n):return F(comb(2*n,n)*comb(2*(n+k),n+k),4**(2*n+k))*q**n
  h=sum(a(n) for n in range(500))
  assert q<F(99,100)
  return h,h+100*a(500)
 p,q=mm(1),mm(0)
 return p[0]/q[1],p[1]/q[0]
alpha=kconv(s.Rational(1,80000))
Tq=f(16)-f(17)-alpha
allq=[f(n) for n in range(1,9)]+[f(n)-f(n+1) for n in range(8,16)]+[Tq]
def cover(bb):
 todo=[(bb,0)];passed=out=0
 while todo:
  r,k=todo.pop()
  if all(sgt(Q,r) for Q in allq):passed+=1;continue
  b0,b1,t0,t1=r
  lo=mt((b1+1)*t0/(b1*(1+t0)))[0];hi=mt((b0+1)*t1/(b0*(1+t1)))[1]
  opts=[bern(AP+q*BP,*r).values() for q in (lo,hi)]
  if min(map(min,opts))>0 or max(map(max,opts))<0:out+=1;continue
  assert k<10
  if k%2==0:
   c=(t0+t1)/2;todo.extend([((b0,b1,t0,c),k+1),((b0,b1,c,t1),k+1)])
  else:
   c=(b0+b1)/2;todo.extend([((b0,c,t0,t1),k+1),((c,b1,t0,t1),k+1)])
 return passed,out
for bb in [('1.08','1.1','.9332','.9515'),('1.1','1.125','.9062','.9335'),('1.125','1.15','.8734','.9065')]:
 bb=tuple(map(F,bb));
 print(bb,cover(bb),flush=True)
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
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(P,x)/(2*P))
A=s.factor(sum((-1)**j*s.factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
print("prek",flush=True)
D=s.factor(d(B)-A)
num,den=s.fraction(D)
print("den",den,flush=True)
Z=s.Poly(num,x,t)
print("degrees",Z.degree(x),Z.degree(t),flush=True)


assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0
from fractions import Fraction as F
from math import comb
from itertools import product
u,v,w=s.symbols("u v w")
def bernbox(blo,bhi,tlo,thi,dforce=None):
 poly=s.Poly(Z.as_expr().subs({x:u,t:s.Rational(tlo)+s.Rational(thi-tlo)*v,bs:s.Rational(blo)+s.Rational(bhi-blo)*w}),u,v,w)
 deg=poly.degree_list()
 a={i:F(z) for i,z in poly.terms()}
 for k,d in enumerate(deg):
  new={}
  for i in product(*[range(g+1) for g in deg]):
   new[i]=sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(d,j)) for j in range(i[k]+1))
  a=new
 return a,deg
def split(a,deg,axis):
 l,r={},{};d=deg[axis]
 for ints in product(*[(range(g+1) if k!=axis else [0]) for k,g in enumerate(deg)]):
  ix=lambda j:ints[:axis]+(j,)+ints[axis+1:]
  L=[a[ix(j)] for j in range(d+1)]
  l[ix(0)]=L[0];r[ix(d)]=L[-1]
  for k in range(1,d+1):
   L=[(uu+vv)/2 for uu,vv in zip(L,L[1:])]
   l[ix(k)]=L[0];r[ix(d-k)]=L[-1]
 return l,r
def cert(blo,bhi,tlo,thi,dep=12):
 a,g=bernbox(blo,bhi,tlo,thi);S=[(a,0)];nd=0;bound=0
 while S:
  a,k=S.pop()
  if min(a.values())>=0:nd+=1;bound=max(k,bound);continue
  if k==dep:return False,k,nd
  ls=split(a,g,k%3);S.extend((x,k+1) for x in ls)
 return True,bound,nd

def polybox(expr,xlo,xhi,blo,bhi,tlo,thi,dforce=None):
 poly=s.Poly(expr.subs({x:s.Rational(xlo)+s.Rational(xhi-xlo)*u,t:s.Rational(tlo)+s.Rational(thi-tlo)*v,bs:s.Rational(blo)+s.Rational(bhi-blo)*w}),u,v,w)
 deg=dforce or tuple(max(k,0) for k in poly.degree_list())
 a={i:F(z) for i,z in poly.terms()}
 for k,d in enumerate(deg):
  a={i:sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(d,j)) for j in range(i[k]+1)) for i in product(*[range(g+1) for g in deg])}
 return a,deg
def xranges(expr,lo,hi,dep):
 a,g=polybox(expr,lo,hi,BL,BH,TL,TH)
 S=[a]
 for _ in range(dep):S=[v for a in S for v in split(a,g,0)]
 return [(lo+(hi-lo)*F(k,len(S)),lo+(hi-lo)*F(k+1,len(S)),min(a.values()),max(a.values())) for k,a in enumerate(S)]
def ratrange(N,D,lo,hi,dep):
 # A common Bernstein degree yields a convex average of coefficient ratios.
 N=s.Poly(N,x,t,bs).as_expr(); D=s.Poly(D,x,t,bs).as_expr()
 da=[max(i,j) for i,j in zip(s.Poly(N,x,t,bs).degree_list(),s.Poly(D,x,t,bs).degree_list())]
 a,g=polybox(N,lo,hi,BL,BH,TL,TH,da); b,_=polybox(D,lo,hi,BL,BH,TL,TH,da)
 S=[(a,b)]
 for _ in range(dep):S=[(m,n) for a,b in S for m,n in zip(split(a,g,0),split(b,g,0))]
 for k,(a,b) in enumerate(S):
  assert min(b.values())>0
  values=[a[i]/b[i] for i in a]
  yield lo+(hi-lo)*F(k,len(S)),lo+(hi-lo)*F(k+1,len(S)),min(values),max(values)
from math import isqrt
DEN=10**15
def sq(x):
 m=isqrt(x.numerator*DEN**2//x.denominator)
 return F(m,DEN),F(m+1,DEN)
def out(x):return (F(x*DEN//1,DEN),F(-(-x*DEN//1),DEN))

def certify(BL0,BH0,TL0,TH0):
 global BL,BH,TL,TH
 BL,BH,TL,TH=BL0,BH0,TL0,TH0
 M=bs+t*(bs-(bs+1)*x); N=-Z.as_expr();D=48*(bs-1)*(1-x)**3*M**2
 U=F(1,10); Vmax=F(49,50)
 for lo,hi in [(0,U),(Vmax,1)]:
  a,g=polybox(Z.as_expr(),lo,hi,BL,BH,TL,TH)
  Ls=[a]
  for _ in range(3):Ls=[u for a in Ls for u in split(a,g,0)]
  assert min(min(a.values()) for a in Ls)>0
 def lx(x):
  return 1+(BH+1)*TL*(1-x)/(BH-TL), 1+(BL+1)*TH*(1-x)/(BL-TH)
 integ=F(0); impulse=F(0); Is=F(0)
 for lo,hi,_,up in ratrange(N,D,F(0),Vmax,8):
  denl=sq((1-hi)*lx(hi)[0])[0];denh=sq((1-lo)*lx(lo)[1])[1]
  vel=up/(denl if up>=0 else denh)
  l,h=sq(lo),sq(hi)
  width=(h[0]-l[1],h[1]-l[0])
  gain=out(vel*width[vel>=0])[1]
  if hi>U:
   part=max(F(0),integ,integ+gain)*(hi-lo)*(1-lo)
   impulse+=part*hi**16
   Is+=part*hi**16
  integ+=gain
 den=F(157,50)*BL**2*sq(BH*(1+TL)/(BH-TL))[0]
 print(BL,BH,TL,TH,'I16 bounds',float(impulse/den),float(Is/den),'far check',float(integ),flush=True)
 assert integ<0 and Is/den<F(27,1600000)

def sign(B,T):
 q=(B+1)*T/(B*(1+T));assert q<F(99,100)
 A0=B*(B-1)*(B*T*T+10*B*T-7*B+5*T*T-2*T-7)
 B0=-B**3*T*T-2*B**3*T-B**3-12*B*B*T*T+10*B*B*T+6*B*B+15*B*T*T-18*B*T+7*B+10*T*T-14*T
 def m(k):
  def p(n):return F(comb(2*n,n)*comb(2*(n+k),n+k),4**(2*n+k))*q**n
  h=sum(p(i) for i in range(500));return h,h+100*p(500)
 lo=m(1)[0]/m(0)[1];hi=m(1)[1]/m(0)[0]
 return [A0+B0*lo,A0+B0*hi]


for lo,hi,tl,th in [('1.08','1.1','.9332','.9515'),('1.1','1.125','.9062','.9335'),('1.125','1.15','.8734','.9065')]:
 lo,hi,tl,th=map(F,(lo,hi,tl,th))
 assert min(sign(hi,tl))>0 and max(sign(lo,th))<0
 certify(lo,hi,tl,th)

Qmin=F(43,23)*F(4367,9367)
assert sum(F(comb(2*n,n)**2,16**n)*Qmin**n for n in range(10))>F(27,20)
print('all I16 bounds below tilted-curvature decrement threshold')
```
