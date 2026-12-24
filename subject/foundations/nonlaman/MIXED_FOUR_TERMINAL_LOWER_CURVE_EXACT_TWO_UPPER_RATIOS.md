# Exactly two finite roots on the lower constant curve for 1.3≤b<1.4

For the actual separated middle four-terminal source, at t=t_l(b) for every **13/10≤b<7/5**, the full real line has exactly two roots, both simple, one negative and one positive. This is a continuous interval of the lower curve, not a sample or a small cusp box.

We prove the pushed density is strictly negative throughout 0<x<1 on these crossings, even though its derivative may reverse sign. At C=0, the actual density satisfies ρ(0)=0. The exact rational derivative formula, written in z=√x to remove the left square root, reads
dρ(z²)/dz = −Z(x,t;b)/[48(b−1)(1−x)^3 (b+t[b−(b+1)x])² √((1−x)L(x))].
On each pin chart below the exact tensor Bernstein signs show Z>0 on x∈[0,1/5] and x∈[4/5,1]. In the middle, integrate an exact upper bound for the **signed** derivative from 0, not its absolute value. For the rational part, a ratio of same-degree Bernstein coefficients bounds the range on cells, since the denominator coefficients are all strictly positive. The remaining square-root factors are bounded by rational integer-square-root brackets, and the z cell lengths are bounded by differences of these brackets. A rational sign-aware per-panel integral bound follows. The cumulative upper bound is strictly negative throughout [1/5,4/5] (the small negative intervals before a positive derivative bump are retained). This means ρ<0 there at C=0. Before and after, strict decrease established by Z>0 gives strict negativity as well. Beyond x=4/5 there is no unbounded positive integral to estimate. This is an exact interval integration of the *density derivative*, not phase sampling or application of decreasing density outside its proved range.

The charts for b∈[1.30,1.35] are:
[1.30,1.31]×[.4638,.5027], [1.31,1.32]×[.4229,.464],
[1.32,1.33]×[.3798,.4232], [1.33,1.34]×[.3342,.380],
[1.34,1.35]×[.2860,.3344].
Each contains the full lower-curve segment by strict endpoint constant signs, positive tilted-arcsine series bounds and the global monotonicity of t_l. For b∈[1.35,1.4] certify the full t interval [0,4/13] in eight contiguous rectangles (two equal b panels, four equal t panels). Exact C>0 at (1.35,4/13) and decreasing t_l give inclusion. The exact interval checks give worst cumulative upper bounds below −.011 on the five narrower rectangles and below −.042 on the eight larger ones. Both replays passed strict rational assertions, including denominator signs and endpoint inclusion.

Now G=e^(−ξ)H has G''<0 globally by the established squared-endpoint transform of strictly negative density. Hence it has at most two real roots with multiplicity. By the [entire lower-curve sign H(0)>0](MIXED_FOUR_TERMINAL_LOWER_CURVE_ORIGIN_SIGN.md) and the negative tails, it has a negative root and a positive root, necessarily simple and unique. This theorem makes no claim about b<1.3 except previously certified small-ratio end results, or about off-curve counts.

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
 U=F(1,5); Vmax=F(4,5)
 for lo,hi in [(0,U),(Vmax,1)]:
  a,g=polybox(Z.as_expr(),lo,hi,BL,BH,TL,TH)
  Ls=[a]
  for _ in range(3):Ls=[u for a in Ls for u in split(a,g,0)]
  assert min(min(a.values()) for a in Ls)>0
 def lx(x):
  return 1+(BH+1)*TL*(1-x)/(BH-TL), 1+(BL+1)*TH*(1-x)/(BL-TH)
 integ=F(0); worst=F(-1)
 for lo,hi,_,up in ratrange(N,D,F(0),Vmax,7):
  denl=sq((1-hi)*lx(hi)[0])[0];denh=sq((1-lo)*lx(lo)[1])[1]
  vel=up/(denl if up>=0 else denh)
  l,h=sq(lo),sq(hi)
  width=(h[0]-l[1],h[1]-l[0])
  gain=out(vel*width[vel>=0])[1]
  if hi>U:worst=max(worst,max(integ,integ+gain))
  integ+=gain
 print(BL,BH,TL,TH,float(worst),flush=True)
 assert worst<0

def sign(B,T):
 q=(B+1)*T/(B*(1+T));assert q<F(3,4)
 A0=B*(B-1)*(B*T*T+10*B*T-7*B+5*T*T-2*T-7)
 B0=-B**3*T*T-2*B**3*T-B**3-12*B*B*T*T+10*B*B*T+6*B*B+15*B*T*T-18*B*T+7*B+10*T*T-14*T
 def m(k):
  def p(n):return F(comb(2*n,n)*comb(2*(n+k),n+k),4**(2*n+k))*q**n
  h=sum(p(i) for i in range(72));return h,h+4*p(72)
 lo=m(1)[0]/m(0)[1];hi=m(1)[1]/m(0)[0]
 return [A0+B0*lo,A0+B0*hi]
for lo,hi,tl,th in [('1.30','1.31','.4638','.5027'),('1.31','1.32','.4229','.464'),('1.32','1.33','.3798','.4232'),('1.33','1.34','.3342','.38'),('1.34','1.35','.2860','.3344')]:
 lo,hi,tl,th=map(F,(lo,hi,tl,th))
 assert min(sign(hi,tl))>0 and max(sign(lo,th))<0
 certify(lo,hi,tl,th)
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
 U=F(1,5); Vmax=F(4,5)
 for lo,hi in [(0,U),(Vmax,1)]:
  a,g=polybox(Z.as_expr(),lo,hi,BL,BH,TL,TH)
  Ls=[a]
  for _ in range(3):Ls=[u for a in Ls for u in split(a,g,0)]
  assert min(min(a.values()) for a in Ls)>0
 def lx(x):
  return 1+(BH+1)*TL*(1-x)/(BH-TL), 1+(BL+1)*TH*(1-x)/(BL-TH)
 integ=F(0); worst=F(-1)
 for lo,hi,_,up in ratrange(N,D,F(0),Vmax,7):
  denl=sq((1-hi)*lx(hi)[0])[0];denh=sq((1-lo)*lx(lo)[1])[1]
  vel=up/(denl if up>=0 else denh)
  l,h=sq(lo),sq(hi)
  width=(h[0]-l[1],h[1]-l[0])
  gain=out(vel*width[vel>=0])[1]
  if hi>U:worst=max(worst,max(integ,integ+gain))
  integ+=gain
 print(BL,BH,TL,TH,float(worst),flush=True)
 assert worst<0
for i in range(2):
 for j in range(4):
  certify(F(27,20)+F(i,40),F(27,20)+F(i+1,40),F(j,13),F(j+1,13))

from math import comb
B=F(27,20);T=F(4,13);q=(B+1)*T/(B*(1+T));assert q<F(1,2)
A0=B*(B-1)*(B*T*T+10*B*T-7*B+5*T*T-2*T-7)
B0=-B**3*T*T-2*B**3*T-B**3-12*B*B*T*T+10*B*B*T+6*B*B+15*B*T*T-18*B*T+7*B+10*T*T-14*T
def m(k):
 def p(n):return F(comb(2*n,n)*comb(2*(n+k),n+k),4**(2*n+k))*q**n
 h=sum(p(i) for i in range(70)); return h,h+2*p(70)
lo=m(1)[0]/m(0)[1];hi=m(1)[1]/m(0)[0]
assert max(A0+B0*lo,A0+B0*hi)<0
print('lower curve lies in strictly negative-density C=0 chart',flush=True)
```
