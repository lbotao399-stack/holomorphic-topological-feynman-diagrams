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





AC=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BC=-bs**3*t*t-2*bs**3*t-bs**3-12*bs*bs*t*t+10*bs*bs*t+6*bs*bs+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
from functools import lru_cache
def L_range(x):
 return 1+(BH+1)*TL*(1-x)/(BH-TL),1+(BL+1)*TH*(1-x)/(BL-TH)
def measure_upper(l,h):
 return 2*(sq(1-l)[1]-sq(1-h)[0])
def measure_lower(l,h):
 return max(0,2*(sq(1-l)[0]-sq(1-h)[1]))
@lru_cache(None)
def shared_integral_grid(blo,bhi,tlo,thi,origin):
 L=[];S=F(0)
 for l,h,_,Ahi in ratrange(*s.fraction(A),origin,F(1),8):
  den_lo=sq(l*L_range(h)[0])[0]
  den_hi=sq(h*L_range(l)[1])[1]
  ah=Ahi/(den_lo if Ahi>=0 else den_hi)
  term=ah*(measure_upper(l,h) if ah>=0 else measure_lower(l,h))
  L.append((l,h,ah,term))
 return L
def bound(U,V,sg,ref=0):
 assert sg==1
 # Integral from V to 1, and at most all positive contribution between U,V.
 I=F(0)
 for l,h,ah,whole in shared_integral_grid(BL,BH,TL,TH,origin):
  if l>=V:I+=whole;continue
  if h>V:
   a=max(l,V)
   I+=ah*(measure_upper(a,h) if ah>=0 else measure_lower(a,h))
  a=max(l,U);b=min(h,V)
  if a<b and ah>0:I+=ah*measure_upper(a,b)
 _,_,_,Bb=next(ratrange(*s.fraction(B),U,V,0))
 ld=sq(U*(1-V)*L_range(V)[0])[0];hd=sq(V*(1-U)*L_range(U)[1])[1]
 return I+Bb/(ld if Bb>=0 else hd)
def cells(l,h,n):
 l,h=F(l),F(h)
 for j in range(n):yield l+(h-l)*F(j,n),l+(h-l)*F(j+1,n)


def one_slab(bl,bh,tl,th,geom):
 global BL,BH,TL,TH,origin
 shared_integral_grid.cache_clear()
 BL,BH,TL,TH=bl,bh,tl,th
 lo,hi,la,lb,ra,rb,n,ln,rn=geom
 origin=F(la)
 for u0 in [BC,AC+BC/2]:
  c,_=polybox(u0,F(0),F(0),BL,BH,TL,TH)
  if min(c.values())<=0:return False
 for x0,sg in [(F(lo),-1),(F(hi),1)]:
  c,_=polybox(sg*Z.as_expr(),x0,x0,BL,BH,TL,TH)
  if min(c.values())<=0 or bound(x0,x0,1)>=0:return False
 P=sum((h-l)*(1-l)**2*max(0,bound(l,h,1)) for l,h in cells(lo,hi,n))
 L=sum((h-l)*(1-h)**2*max(0,-bound(l,h,1)) for l,h in cells(la,lb,ln))
 parts=list(cells(ra,rb,rn)) if ra!='.987' else list(cells('.987','.993',6))+list(cells('.993','.997',6))+list(cells('.997','.9995',8))
 R=sum((h-l)*(1-h)**2*max(0,-bound(l,h,1)) for l,h in parts)
 shared_integral_grid.cache_clear()
 if min(L,R)<=P:return False
 print('certified finite slab',bl,bh,tl,th,*map(float,(P,L,R)),flush=True)
 return True
def certify(bl,bh,tl,th,geom,depth=0):
 if one_slab(bl,bh,tl,th,geom):return
 assert depth<2,(bl,bh,tl,th)
 mm=(tl+th)/2
 certify(bl,bh,tl,mm,geom,depth+1);certify(bl,bh,mm,th,geom,depth+1)
settings=[
 ('1.04','1.06',4,('.945','.987','.85','.90','.987','.9995',20,8,20)),
 ('1.06','1.08',4,('.935','.975','.85','.90','.978','.992',16,8,10)),
 ('1.08','1.10',4,('.915','.97','.85','.90','.977','.989',18,8,10)),
 ('1.10','1.20',10,('.77','.98','.65','.75','.985','.997',18,10,10))]
for l,h,m,geom in settings:
 for bl,bh in cells(l,h,m):
  if (bl,bh) in [(F(26,25),F(209,200)),(F(43,40),F(27,25))]:
   print('skipping independently certified .08 stress tile',bl,bh,flush=True)
   continue
  certify(bl,bh,F(1,25),F(2,25),geom)
print('all twenty remaining added .08 finite density tiles pass',flush=True)
