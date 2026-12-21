# Explicit low-C-negative rectangle gives exactly two simple real roots

For the original corrected separated middle source at every (6/5≤b≤27/20), (0<t≤1/10), there are **exactly two simple real phase roots**. Thus there is no second fold component in this explicit low-ratio negative-constant rectangle. This enlarges the earlier qualitative two-root neighborhood at b=6/5, t close to zero without extrapolating the t=0 source as the actual amplitude.

The exact constant polynomials satisfy B>0 and A+B/2>0 in the full rectangle (Bernstein lower guards 12.93632 and .542876875), while m≥1/2. Hence C<0. At both ends the density is decreasing and its right trace is negative, with the known at-most-two slope zeros. The exact rational Z slope signs at x=.70 and x=.92 are respectively negative and positive (strict guards .58249 and .10237), so its only possible interior maximum must be in this bracket. Adaptive tensor Bernstein prunes x/b/t cells whose Z interval excludes zero, and uses the ordinary A/B right-integral density formula to bound the value over every remaining cell (including bounded contribution of the uncertain lower integral limit). In 17 accepted peak boxes and 44 stationary exclusions, the strict peak upper bound is <−.00112509 (outward decimal). Thus the density is strictly negative over the entire interior, with no need for the density derivative to have a uniform sign. The density replay EXIT 0.

The separately corrected raw kernel phase replay certifies F_s(8)>518.34 in its positive normalization on the whole pin rectangle, using exact arcsine/uniform moments and strict Taylor/binomial remainders (guarded absolute error <1.127×10^−16). It also EXITs 0. Since (ho<0), (G=e^{-ξ}F_s) is strictly concave. With negative separated tails at both ends and the strictly positive sample, exactly two distinct crossings occur; neither can be a stationary root. The proof does not locate or claim their signs relative to zero, and does not assert any full negative-C global classification.

Replays: low_C_negative_explicit_b120_b135_density_replay.py and low_C_negative_explicit_b120_b135_positive_sample_replay.py.

Independent exact replay verified the stated bounds and identities. These results are scoped to the described parameter regions.

### low_C_negative_explicit_b120_b135_density_replay.py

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




# C<0 is exactly A_C+B_C*m>0; here B_C>0 and m>=1/2.
AC=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BC=-bs**3*t*t-2*bs**3*t-bs**3-12*bs*bs*t*t+10*bs*bs*t+6*bs*bs+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
BL,BH,TL,TH=F('1.20'),F('1.35'),F(0),F('.10')
for u0 in [BC,AC+BC/2]:
 c,g=polybox(u0,F(0),F(0),BL,BH,TL,TH)
 print('positive constant sign row',float(min(c.values())),flush=True)
 assert min(c.values())>0
# Locate the potentially positive late maximum by exactly opposite slope signs.
for u0,sg in [(F('.70'),-1),(F('.92'),1)]:
 c,g=polybox(sg*Z.as_expr(),u0,u0,BL,BH,TL,TH)
 print('slope fence',float(u0),float(min(c.values())),flush=True)
 assert min(c.values())>0
def upper_density(U,V):
 def lx(x):
  return 1+(BH+1)*TL*(1-x)/(BH-TL),1+(BL+1)*TH*(1-x)/(BL-TH)
 def piece(lo,hi,n,partial=False):
  I=F(0)
  for a,b,_,Ahi in ratrange(*s.fraction(A),lo,hi,n):
   if partial:Ahi=max(F(0),Ahi)
   al=sq(a*lx(b)[0])[0];ah=sq(b*lx(a)[1])[1]
   i=Ahi/(al if Ahi>=0 else ah)
   zlo,zhi=sq(1-b),sq(1-a); w=(zhi[0]-zlo[1],zhi[1]-zlo[0])
   I+=out(2*i*w[i>=0])[1]
  return I
 I=piece(V,F(1),7)+piece(U,V,4,True)
 _,_,_,Bb=next(ratrange(*s.fraction(B),U,V,0))
 ld=sq(U*(1-V)*lx(V)[0])[0];hd=sq(V*(1-U)*lx(U)[1])[1]
 return I+Bb/(ld if Bb>=0 else hd)
G=[((F(b,1000),F(b+25,1000)),(F(t,100),F(t+5,100)),(F(x,100),F(min(x+5,92),100)),0)
   for b in range(1200,1350,25) for t in [0,5] for x in [70,75,80,85,90]]
bad=0;passn=[]
while G:
 (BL,BH),(TL,TH),(U,V),n=G.pop()
 C,g=polybox(Z.as_expr(),U,V,BL,BH,TL,TH)
 if min(C.values())>0 or max(C.values())<0:
  bad+=1;continue
 ub=upper_density(U,V)
 if ub<0:
  passn.append(ub)
  print('peak sign',float(BL),float(TL),float(U),float(ub),flush=True)
  continue
 if n>=11:print('failed',BL,BH,TL,TH,U,V,float(ub));assert False
 xyz=[(BL,BH),(TL,TH),(U,V)]
 ax=[2,0,2,1][n%4];lo,hi=xyz[ax];mid=(lo+hi)/2
 for ll,hh in [(lo,mid),(mid,hi)]:
  q=xyz.copy();q[ax]=(ll,hh);G.append((*q,n+1))
print('strictly negative signed density everywhere',len(passn),bad,float(max(passn)),flush=True)

```

### low_C_negative_explicit_b120_b135_positive_sample_replay.py

```python
import sympy as s
from sympy.polys.rings import ring
from functools import lru_cache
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
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]


from math import comb,factorial
z,k=s.symbols('z k')
R=s.Rational
U=[]; Nnorm=0
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 a,d=s.fraction(u);p=[2,2,1,0][j]
 assert s.expand(d-(1+t)**p)==0
 Nnorm+=sum(map(abs,s.Poly(a,x,z,t).coeffs()))
 pol=s.Poly(a,t)
 assert pol.degree()<=3+p
 U.append(s.Poly(s.expand(sum(c*k**i*(1-k)**(3+p-i) for (i,),c in pol.terms())),x,z,k))
assert Nnorm<15000
from math import lcm

U=[s.Poly(u.as_expr()*(1-(1+z)*k*x)**(2-[2,2,1,0][j]),x,z,k) for j,u in enumerate(U)]
for j,u in enumerate(U):
 raw=96*(1-z)*z**2*(1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2
 direct=(1-k)**3*raw.subs(bs,1/z).subs(t,k/(1-k))
 assert s.cancel(direct-u.as_expr())==0
@lru_cache(None)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 pa=[a**i for i in range(d+1)];pb=[b**i for i in range(d+1)];pd=[den**i for i in range(d+1)]
 tmp=[[comb(i,j)*pa[i-j]*pb[j]*(H//comb(d,j)) for j in range(i+1)] for i in range(d+1)]
 B=[]
 for r in range(d+1):
  B.append([sum(tmp[i][j]*comb(r,j) for j in range(min(i,r)+1))*pd[d-i] for i in range(d+1)])
 return B,den**d*H





import numpy as np
from itertools import product
RR,ZZ,KK=ring('zz,kk', s.ZZ)
M,N=44,76
SS=10**125
du=lcm(*(int(c.q) for u in U for c in u.coeffs()))
unorm=sum(F(abs(c)) for u in U for c in u.coeffs())
B=F(1,5);Rmax=F(8)
tilt=B**(M+1)*(F(2*M+3)/(1-B)+2*B/(1-B)**2)
assert F(11,6)*F(1,11)<B and (1-B)**3>F(1,25)
# (1-qx)^(-3/2)<5; exp(8)<(11/4)^8<4096.
et=4096*Rmax**N/factorial(N)
Err=16*unorm*(Rmax+1)**4*(4096*tilt+5*et)+32*unorm*Rmax**(N+5)*(M+1)*(N+1)*(N+5)**2/SS
eps=F(1,10**6);assert 50*Err<eps
print('uniform max sign error',float(Err),flush=True)
mom=[F(comb(2*i,i),4**i) for i in range(M+N+20)]
co=[F((2*m+1)*comb(2*m,m),4**m) for m in range(M+1)]
pa=[((1+ZZ)*KK)**m for m in range(M+1)]
def phase(h):
 P=RR.zero;DP=RR.zero
 pairs={};ex=[h**n/factorial(n) for n in range(N+1)]
 for j,u in enumerate(U):
  for (ix,iz,ik),c in u.terms():
   key=(j,ix)
   if key not in pairs:
    e,de=RR.zero,RR.zero
    for m in range(M+1):
     b=sum(ex[n]*mom[ix+m+n]/(n+j+1) for n in range(N+1))
     db=sum(ex[n]*mom[ix+m+n+1]/(n+j+2) for n in range(N))
     a=co[m]*h**j*b
     da=co[m]*h**j*db+(co[m]*j*h**(j-1)*b if j else 0)
     e+=pa[m]*int(SS*a);de+=pa[m]*int(SS*(da-a))
    pairs[key]=(e,de)
   e,de=pairs[key]
   P+=e*int(c*du)*ZZ**iz*KK**ik
   DP+=de*int(c*du)*ZZ**iz*KK**ik
 return P,DP
def axis_matrix(field,box):
 deg=tuple(field.degree(g) for g in RR.gens)
 X=np.zeros(tuple(d+1 for d in deg),dtype=object)
 for idx,c in field.items(): X[idx]=int(c)
 fac=du*SS
 for i,((l,h),d) in enumerate(zip(box,deg)):
  T,k0=transf(d,s.Rational(l),s.Rational(h))
  X=np.moveaxis(np.tensordot(np.array(T,dtype=object),X,axes=(1,i)),0,i)
  fac*=k0
 return X,fac
def split_integer(A,axis):
 a=np.moveaxis(A,axis,0)
 d=len(a)-1;L=[a[0]*2**d];R=[a[-1]*2**d]
 for i in range(1,d+1):
  a=a[:-1]+a[1:];L.append(a[0]*2**(d-i));R.append(a[-1]*2**(d-i))
 return tuple(np.moveaxis(np.asarray(v,dtype=object),0,axis) for v in (L,R[::-1])),2**d
def certify(field,box,tag):
 W,sc=axis_matrix(field,box);S=[(W,sc,0)];bs=[]
 while S:
  X,f,d=S.pop();l=F(min(X.flat),f)
  if l>eps:bs.append(l);continue
  if d>=16:print('failed',tag,d,float(l),flush=True);assert False
  ss,fac=split_integer(X,d%2);S.extend((a,f*fac,d+1) for a in ss)
 print(tag,len(bs),float(min(bs)),flush=True)

box=((F(20,27),F(5,6)),(F(0),F(1,11)))
P,D=phase(F(8));certify(P,box,'positive actual F(8)')

```