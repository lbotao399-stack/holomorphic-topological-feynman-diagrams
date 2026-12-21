# A single finite saddle in the extended pin rectangle I × (0,.44]

Put I=[1.397,1.403] for the finite ratio b and t=b_original/c_original. In the actual separated four-terminal middle source, throughout **b∈I, 0<t≤.40** there are **exactly two simple real zeros for C≤0**, and **exactly three simple real zeros for C>0**. Thus there is no finite saddle anywhere below the known saddle prism in this entire rectangle. Together with the earlier full-prism theorem on I×[.40,.44], this gives a unique analytic finite saddle locus on I×(0,.44], not just its former near-prism classification.

More explicitly below t=.40 there is always one simple positive zero and at least one simple negative zero, and exactly one additional negative zero if C>0. For b<7/5 the already classified lower t_l(b) is the only root-count transition there; it is not finite, since the third root enters at negative infinity with the universal escape law. For b≥7/5 there is no finite C=0 point in this lower rectangle, and it has three simple roots throughout. At t=t_*(b) in [.40,.44] the known pair annihilation still gives the unique negative double root plus the simple positive root. No claim above .44 is made by this certificate.

## Density control over the full lower rectangle

Use the exact rational slope polynomial Z and the real density decomposition
ρ(u)=∫_u^1 A(x)/Y(x) dx + B(u)/Y(u),  Y²=x(1−x)L.
For each of 17 continuous pin tiles in 0≤t≤.40, choose rational u_a,u_b following the possible derivative bump (u_a between .25 and .39, u_b between .70 and .80). The exact tensor Bernstein tests show Z>0 on both x∈[0,u_a] and x∈[u_b,1], and
ρ(u_a)+∫_(u_a)^(u_b)(ρ'(u))_+du<0
uniformly over that whole pin tile. The anchor uses the substitution x=1−z² in the A integral and a common-degree rational Bernstein ratio bound (positive denominator coefficients). The possible rise uses exact interval bounds on Z and the positive magnitude of its slope denominator; the integral of the positive-part upper bounds is summed panelwise. All strict rational assertions pass, including the final two t tiles where the narrower t width 1/80 gives a comfortable margin. Therefore ρ remains negative from the anchor onward despite the possible derivative bump. Before the anchor it decreases strictly and starts at the sign of C. Hence the density is negative everywhere if C≤0, and has exactly one sign change (+ to −) otherwise. This is an interval proof across the complete continuous low-pin region, not an assumption of globally decreasing density.

## Full physical root count and phase signs

In the same b strip the separate exact finite phase replay proves F_t(−5.21)>0 and F(0)>0 over 0≤t≤.40, with F=mathcalH/√L(0). Fixed-phase Taylor with rigorously bounded pin Hessians on eight tiles uses exact rational coefficients and monotone-corner moment bounds. The existing lower-edge saddle theorem gives F(b,.40,−5.21)<0 throughout I. Monotonicity in t at that one phase implies F(b,t,−5.21)<0 for every t≤.40. The exact left tail has the sign of C when C≠0 and is negative at C=0 by the next universal Watson coefficient; the positive right tail is negative for each finite separated pin.

For C≤0 strict negativity of the pushed density makes G=e^(−ξ)H strictly concave globally, so there are at most two real roots with multiplicity. Opposite signs at zero phase and both tails yield the two simple roots. For C>0 one density sign change gives at most one zero of G'' with multiplicity and hence at most three of H. The successive four signs (left tail positive, H(−5.21)<0, H(0)>0, right tail negative) force all three simple, two negative and one positive. The endpoints t=0 of the algebraic charts are used only to bound neighborhoods of physical t>0; the result is for actual finite pins.


## Two independent exact replays

Run each block separately with Python and SymPy.

### Density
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
charts=[]
for k in range(15):
 U,Vmax=(F(1,4),F(4,5)) if k<10 else (F(8,25),F(3,4)) if k<12 else (F(7,20),F(18,25)) if k<14 else (F(77,200),F(7,10))
 charts.append((F(k,40),F(k+1,40),U,Vmax))
for k in range(2):charts.append((F(3,8)+F(k,80),F(3,8)+F(k+1,80),F(39,100),F(7,10)))
for TL,TH,U,Vmax in charts:
 BL,BH=F(1397,1000),F(1403,1000)
 print('tile',TL,TH,U,Vmax,flush=True)
 for lo,hi in [(0,U),(Vmax,1)]:
  a,g=polybox(Z.as_expr(),lo,hi,BL,BH,TL,TH)
  Ls=[a]
  for _ in range(4):Ls=[u for a in Ls for u in split(a,g,0)]
  outside=min(min(a.values()) for a in Ls)
  assert outside>0
  print('outside min',float(outside),flush=True)
 def lx(x):
  # M=b+(b+1)t(1-x)-t, and L=1+(b+1)t(1-x)/(b-t)
  return 1+(BH+1)*TL*(1-x)/(BH-TL), 1+(BL+1)*TH*(1-x)/(BL-TH)
 an=s.fraction(s.factor(A))[0];bn=s.fraction(s.factor(B))[0]
 # All numerator estimates use a single 3D Bernstein calculation with exact subdivisions in x.
 integ=F(0)
 for lo,hi,_,Ahi in ratrange(*s.fraction(A),U,1,6):
  al=sq(lo*lx(hi)[0])[0]; ah=sq(hi*lx(lo)[1])[1]
  ihi=Ahi/(al if Ahi>=0 else ah)
  zlo,zhi=sq(1-hi),sq(1-lo)
  width=(zhi[0]-zlo[1],zhi[1]-zlo[0])
  integ+=out(2*ihi*width[ihi>=0])[1]
 Bhi=next(ratrange(*s.fraction(B),U,U,0))[3]
 assert Bhi<0
 rho=integ+Bhi/sq(U*(1-U)*lx(U)[1])[1]
 print('anchor',float(integ),float(Bhi),float(rho),flush=True)
 rise=F(0)
 for lo,hi,zlo,_ in xranges(Z.as_expr(),U,Vmax,5):
  ylo=sq(lo*(1-hi)*lx(hi)[0])[0]
  Mlo=min(BL+q*(BL-(BL+1)*hi) for q in (TL,TH))
  dl=96*(BL-1)*(1-hi)**3*Mlo**2*ylo
  rise+=out((hi-lo)*max(0,-zlo)/dl)[1]

 assert rise+rho<0
 print('rise',float(rise),'sum',float(rise+rho),flush=True)
```

### Phase signs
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
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
ROUND=10**24
def iv(a):return a if isinstance(a,tuple) else (F(a),F(a))
def rnd(a):return F(a[0]*ROUND//1,ROUND),F(-(-a[1]*ROUND//1),ROUND)
def add(a,b):
 a,b=iv(a),iv(b);return rnd((a[0]+b[0],a[1]+b[1]))
def mul(a,b):
 v=[i*j for i in iv(a) for j in iv(b)];return rnd((min(v),max(v)))
def neg(a): a=iv(a);return -a[1],-a[0]
def div(a,b):
 b=iv(b)
 if b[1]<0:return div(neg(a),neg(b))
 assert b[0]>0
 return mul(a,(1/b[1],1/b[0]))

def sub(a,b):return add(a,neg(b))
def pw(a,n):
 w=iv(1)
 for _ in range(n):w=mul(w,a)
 return w
from functools import lru_cache
from itertools import product
ts=[(i,j,k) for i in range(5) for j in range(5-i) for k in range(5-i-j) if i+j+k<=4]
mu=[F(comb(2*i,i),4**i) for i in range(200)]
@lru_cache(None)
def coeff(j0,ib,it):
 p=ps[j0]
 ans={(0,k):Qs[j0].nth(k) for k in range(Qs[j0].degree()+1)}
 for v in [bs]*ib+[t]*it:
  nxt={}
  for (m,k),e in ans.items():
   nxt[m,k]=nxt.get((m,k),0)+s.diff(e,v)
   nxt[m+1,k+1]=nxt.get((m+1,k+1),0)+(p+m-s.Rational(1,2))*s.diff(q,v)*e
  ans={key:s.factor(e) for key,e in nxt.items()}
 return ans
@lru_cache(None)
def prep(e):
 a,b=s.fraction(s.factor(e))
 def pol(e):
  q=s.Poly(e,t)
  return tuple(tuple(F(u) for u in s.Poly(c,bs).all_coeffs()) for c in q.all_coeffs())
 return pol(a),pol(b)
def evals(bb,tt,zz,wanted):
 @lru_cache(None)
 def pol(cs):
  y=iv(0)
  for cc in cs:
   w=iv(0)
   for c in cc:w=add(mul(w,bb),c)
   y=add(mul(y,tt),w)
  return y
 def rat(e):
  a,b=prep(e)
  return div(pol(a),pol(b))
 Q=(tt[0]/(1+tt[0])*(1+1/bb[1]),tt[1]/(1+tt[1])*(1+1/bb[0]));assert Q[1]<F(54,100)

 @lru_cache(None)
 def ee(z):
  E=[iv(1)]
  for n in range(1,80):E.append(div(mul(E[-1],iv(z)),n))
  return E[:-1],4*max(map(abs,E[-1]))
 @lru_cache(None)
 def W(p,q0):
  ans=[iv(1)]
  for n in range(74):ans.append(mul(ans[-1],iv(q0*(F(p)-F(1,2)+n)/(n+1))))
  rem=4*max(map(abs,ans[-1]))
  return [add((-rem,rem),sumiv([mul(a,mu[k+n]) for n,a in enumerate(ans[:-1])])) for k in range(95)]
 @lru_cache(None)
 def integ(p,j,k):
  vals=[]
  for a in [0,1]:
   E,err=ee(zz[a]);q0=Q[a if p else 1-a]
   vals.append(add((-err,err),sumiv([div(mul(en,W(p,q0)[k+n]),n+j+1) for n,en in enumerate(E)]))[a])
  assert vals[0]<=vals[1]
  return tuple(vals)
 @lru_cache(None)
 def phase(p,j,k,dz):
  return sumiv([mul(comb(dz,l)*F(factorial(j),factorial(j-l)),mul(pw(zz,j-l),integ(p,j+dz-l,k+dz-l))) for l in range(min(j,dz)+1)])
 out={}
 for ib,it,iz in wanted:
  ans=iv(0)
  for j,p in enumerate(ps):
   for (m,k),ck in coeff(j,ib,it).items():
    ans=add(ans,mul(rat(ck),phase(p+m,j,k,iz)))
  out[ib,it,iz]=ans
 return out
def sumiv(seq):
 o=iv(0)
 for v in seq:o=add(o,v)
 return o
b0=F(7,5);t0=F('0.40823574');z0=F('-5.20996899')
P0=((38,0),(-655,3781))
I0=(0,0,0); eb=(1,0,0);et=(0,1,0);ez=(0,0,1)
ind=lambda *a:tuple(sum(z) for z in zip(*a))

def box(x,r):return(x-r,x+r)
def mag(v):return max(map(abs,v))
def lin(i,u):return sumiv(mul(P0[i][k],u[k]) for k in range(2))

rb=F(3,1000)

rb=F(3,1000)
def exbox(T,rt,Z,rz,wanted):return evals(box(b0,rb),box(T,rt),box(Z,rz),wanted)
rt=F(1,40)
def positive(T,Z,idx):
 e=idx;u=[eb,et]
 Ms=evals(iv(b0),iv(T),iv(Z),[e]+[ind(e,v) for v in u])
 Ds=exbox(T,rt,Z,F(0),[ind(e,u[i],u[j]) for i in range(2) for j in range(i,2)])
 er=rb*mag(Ms[ind(e,eb)])+rt*mag(Ms[ind(e,et)])+rb*rb/2*mag(Ds[ind(e,eb,eb)])+rb*rt*mag(Ds[ind(e,eb,et)])+rt*rt/2*mag(Ds[ind(e,et,et)])
 low=Ms[e][0]-er
 print(T,Z,idx,float(low),flush=True)
 assert low>0
for i in range(8):
 T=F(2*i+1,40)
 positive(T,F(-521,100),et)
 positive(T,F(0),I0)
```
