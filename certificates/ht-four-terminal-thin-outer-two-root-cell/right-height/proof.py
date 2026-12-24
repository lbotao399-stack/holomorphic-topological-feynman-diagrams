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

de,Y=s.symbols('dd yy')
sub={bs:1/(1-de),x:1-de*Y}
Az=s.cancel(A.subs(sub,simultaneous=True))
Bz=s.cancel(B.subs(sub,simultaneous=True)/de)
Dz=s.cancel((d(B)-A).subs(sub,simultaneous=True))

from fractions import Fraction as F
from math import comb,isqrt
from itertools import product
from functools import lru_cache
Al=s.cancel(de*Az);Bl=s.cancel(de*Bz);Dl=s.cancel(de*Dz)
Ql=s.cancel((x*L).subs(sub,simultaneous=True))
loD=F(0);hiD=F(1,26);loT=F(3,100);hiT=F(1,25)
u,v,w=s.symbols('u v w')
@lru_cache(None)
def bern(expr,l,h,dl,dh,dforce=None):
 p=s.Poly(expr.subs({Y:s.Rational(l)+s.Rational(h-l)*u,de:s.Rational(dl)+s.Rational(dh-dl)*v,t:s.Rational(loT)+s.Rational(hiT-loT)*w},simultaneous=True),u,v,w)
 deg=dforce or tuple(max(0,k) for k in p.degree_list());a={i:F(c) for i,c in p.terms()}
 for j,d in enumerate(deg):
  a={i:sum(a.get(i[:j]+(k,)+i[j+1:],0)*F(comb(i[j],k),comb(d,k)) for k in range(i[j]+1)) for i in product(*[range(c+1) for c in deg])}
 return a,deg
def split(a,deg):
 d=deg[0];l={};r={}
 for j,k in product(range(deg[1]+1),range(deg[2]+1)):
  V=[a[(i,j,k)] for i in range(d+1)];l[(0,j,k)]=V[0];r[(d,j,k)]=V[-1]
  for h in range(1,d+1):
   V=[(v+w)/2 for v,w in zip(V,V[1:])]
   l[(h,j,k)]=V[0];r[(d-h,j,k)]=V[-1]
 return l,r
def pieces(func,l,h,dl,dh,power):
 N,D=s.fraction(func)
 if D.subs({Y:1,de:0,t:0})<0:N,D=-N,-D
 deg=tuple(max(0,a,b) for a,b in zip(s.Poly(N,Y,de,t).degree_list(),s.Poly(D,Y,de,t).degree_list()))
 num,_=bern(N,l,h,dl,dh,deg);den,_=bern(D,l,h,dl,dh,deg)
 S=[(num,den)]
 for _ in range(power):S=[(j,k) for a,b in S for j,k in zip(split(a,deg),split(b,deg))]
 for i,(a,b) in enumerate(S):
  assert min(b.values())>0
  C=[a[k]/b[k] for k in a]
  yield l+(h-l)*F(i,len(S)),l+(h-l)*F(i+1,len(S)),min(C),max(C)

from functools import lru_cache
@lru_cache(None)
def base(func,dl,dh):
 N,D=s.fraction(func)
 if D.subs({Y:1,de:0,t:0})<0:N,D=-N,-D
 deg=tuple(max(0,a,b) for a,b in zip(s.Poly(N,Y,de,t).degree_list(),s.Poly(D,Y,de,t).degree_list()))
 a,_=bern(N,F(0),F(5,2),dl,dh,deg);b,_=bern(D,F(0),F(5,2),dl,dh,deg)
 seq=[[(a[(i,j,k)],b[(i,j,k)]) for i in range(deg[0]+1)] for j,k in product(range(deg[1]+1),range(deg[2]+1))]
 return seq
def half_pair(C,p,left):
 if p==0 and left:return [C[0]]*len(C)
 if p==1 and not left:return [C[-1]]*len(C)
 if p==1 and left or p==0 and not left:return C
 v=list(C); ans=[v[0] if left else v[-1]]
 while len(v)>1:
  v=[((1-p)*a+p*c,(1-p)*b+p*d) for (a,b),(c,d) in zip(v,v[1:])]
  ans.append(v[0] if left else v[-1])
 return ans if left else ans[::-1]
@lru_cache(None)
def rng(func,l,h,dl,dh):
 R=[]
 for C in base(func,dl,dh):
  D=half_pair(half_pair(C,h/F(5,2),True),l/h if h else 0,False)
  assert min(b for a,b in D)>0
  R.extend(a/b for a,b in D)
 return min(R),max(R)
S=10**14
def rt(v):
 u=isqrt(v.numerator*S*S//v.denominator)
 return F(u,S),F(u+1,S)


@lru_cache(None)
def primitive_cells(dl,dh):
 data=[]
 for a,b in cells(F(0),F(5,2),64):
  _,v=rng(Al,a,b,dl,dh)
  Qlo=rt(1-dh*b)[0]
  data.append((a,b,v/Qlo if v>=0 else v))
 return data

def sqrt_measure_lo(a,b):
 return max(F(0),2*(rt(b)[0]-rt(a)[1]))

def sqrt_measure_hi(a,b):
 return 2*(rt(b)[1]-rt(a)[0])

def dens_upper(l,h,dl,dh):
 total=F(0)
 for a,b,v in primitive_cells(dl,dh):
  u=min(b,l)
  if a<u:total+=v*(sqrt_measure_hi(a,u) if v>=0 else sqrt_measure_lo(a,u))
  a,b=max(a,l),min(b,h)
  if a<b and v>0:total+=v*sqrt_measure_hi(a,b)
 _,v=rng(Bl,l,h,dl,dh)
 return total+v/(rt(l*(1-dh*h))[0] if v>=0 else rt(h)[1])
def cells(l,h,n):
 l,h=F(l),F(h)
 for k in range(n):yield l+(h-l)*F(k,n),l+(h-l)*F(k+1,n)
AC=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BC=-bs**3*t*t-2*bs**3*t-bs**3-12*bs*bs*t*t+10*bs*bs*t+6*bs*bs+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t


def one_slab(dl,dh,tl,th):
 global loT,hiT
 loT,hiT=tl,th
 bern.cache_clear();base.cache_clear();rng.cache_clear();primitive_cells.cache_clear()
 for f in [BC,AC+BC/2]:
  if rng(s.cancel(f.subs(bs,1/(1-de))),F(1),F(1),dl,dh)[0]<=0:return 'pin guards'
 a,b=F('.40'),F('1.1')
 if rng(Dl,a,a,dl,dh)[1]>=0:return 'slope fence lambda=.40'
 if rng(Dl,b,b,dl,dh)[0]<=0:return 'slope fence lambda=1.1'
 if dens_upper(a,a,dl,dh)>=0:return 'height fence lambda=.40'
 if dens_upper(b,b,dl,dh)>=0:return 'height fence lambda=1.1'
 P=sum((h-l)*h*h*max(0,dens_upper(l,h,dl,dh)) for l,h in cells(a,b,22))
 LM=sum((h-l)*l*l*max(0,-dens_upper(l,h,dl,dh)) for l,h in cells('1.5','2.4',12))
 if LM<=P:return f'left mass P={float(P)} L={float(LM)}'
 print('certified nonpositive scaled slab',dl,dh,tl,th,*map(float,(P,LM)),flush=True)
 return None
def fail(dl,dh,tl,th,r):
 print('nonpositive scaled trial unresolved',dl,dh,tl,th,r,flush=True)
def subcell(dl,dh,tl,th):
 r=one_slab(dl,dh,tl,th)
 if r is None:return
 fail(dl,dh,tl,th,r)
 tm=(tl+th)/2
 for a,b in [(tl,tm),(tm,th)]:
  r=one_slab(dl,dh,a,b)
  if r is not None:fail(dl,dh,a,b,r)
  assert r is None,(dl,dh,a,b,r)

loT=hiT=F(1,3)
Al=s.cancel(Al.subs(t,s.Rational(1,3)))
Bl=s.cancel(Bl.subs(t,s.Rational(1,3)))
Yf=F(11,10)
dl,dh=F(7,400),F(1,40)
B=rng(Bl,Yf,Yf,dl,dh)[1]
Qmin=1-dh*Yf
W=B/(rt(Yf*Qmin)[0] if B>=0 else rt(Yf)[1])
P=dens_upper(Yf,Yf,dl,dh)-W
NEG=sum(-v*sqrt_measure_hi(a,min(b,Yf)) for a,b,v in primitive_cells(dl,dh) if a<Yf and v<0)+max(0,-W)
# Room for a fixed upper enclosure of the loss, robust to the rational sqrt enclosures.
assert NEG<100
margin=-(P+W)
print('parent sign margins and exact enclosure',float(P),float(W),float(margin),float(NEG),flush=True)
print("P_upper", P, "\nB_upper", B, "\nB_weighted_upper", W, "\nnegative_abs_upper", NEG, "\nmargin_lower", margin, flush=True)
loss=F(371,200000)+F(33,1039480)*NEG
print('margin remaining',float(margin-loss),'positive?',margin>loss,flush=True)
if margin>loss:
 print('certified robust right fence on selected delta cell',flush=True)
import os
os._exit(0)
