from fractions import Fraction as F
from math import isqrt
B=2**220
def fx(a):
 a=F(a)*B;return a.__floor__(),a.__ceil__()
def fadd(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def fmul(x,y):
 z=[a*b for a in x for b in y];return min(z)//B,-(-max(z)//B)
def sq(x):
 assert x[0]>=0;return fmul(x,x)
def fsqrt(x):
 assert x[0]>=0;a=isqrt(x[0]*B);b=isqrt(x[1]*B);return a,b+(b*b!=x[1]*B)
def fdivide(x,q):
 a,b=F(x[0])/q,F(x[1])/q;return a.__floor__(),b.__ceil__()
def mean(q):
 a,b,T=fx(1),fsqrt(fx(1-q)),fx(q)
 for j in range(1,17):
  c=fdivide(sub(a,b),2)
  if c[1]<8: c=(0,max(c[1],0)); break
  c=(max(0,c[0]),max(0,c[1]))
  T=fadd(T,fmul(fx(2**j),sq(c)))
  a,b=fdivide(fadd(a,b),2),fsqrt(fmul(a,b))
 else:
  j+=1;c=fdivide(sub(a,b),2);c=(max(c[0],0),max(c[1],0))
 return fdivide((T[0],T[1]+fmul(fx(2**(j+1)),sq(c))[1]),2*q)
def residual(d,eta):
 q=(2-d)*(1-eta*d)/2
 A=-4*d*eta**2+6*d*eta-10*eta+1
 L=-6*d**3*eta**2+28*d**2*eta**2+5*d**2*eta-34*d*eta**2-19*d*eta+d+12*eta**2+14*eta-2
 return fadd(fx(A),fmul(fx(L),mean(q)))

from fractions import Fraction as F
from math import comb,isqrt
class I:
 def __init__(s,a,b=None):
  Q=2**260
  s.a,s.b=F((F(a)*Q).__floor__(),Q),F((F(a if b is None else b)*Q).__ceil__(),Q)
 def __add__(s,t):
  if not isinstance(t,I):t=I(t)
  return I(s.a+t.a,s.b+t.b)
 __radd__=__add__
 def __neg__(s):return I(-s.b,-s.a)
 def __sub__(s,t):return s+-t
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if not isinstance(t,I):t=I(t)
  A=[s.a*t.a,s.a*t.b,s.b*t.a,s.b*t.b];return I(min(A),max(A))
 __rmul__=__mul__
 def __truediv__(s,t):
  if not isinstance(t,I):t=I(t)
  assert t.a>0
  return s*I(1/t.b,1/t.a)
 def __rtruediv__(s,t):return I(t)/s
 def __pow__(s,n):
  assert n>=0
  return I(1) if n==0 else s*s**(n-1)
 def sqrt(s):
  assert s.a>0
  S=10**80
  return I(F(isqrt((s.a*S*S).__floor__()),S),F(isqrt((s.b*S*S).__floor__())+1,S))
def artanh(q):
 assert 0<=q<F(1,10)
 N=11
 B=sum(q**(2*j+1)/F(2*j+1) for j in range(N))
 return I(B,B+q**(2*N+1)/(F(2*N+1)*(1-q*q)))
def log(Q):
 assert Q.a>=1 and Q.b<F(11,9)
 return 2*I(artanh((Q.a-1)/(Q.a+1)).a,artanh((Q.b-1)/(Q.b+1)).b)
def atan(q):
 B=sum((-1)**j*q**(2*j+1)/F(2*j+1) for j in range(24))
 return I(B,B+q**49/49)
PI=16*atan(F(1,5))-4*atan(F(1,239));G=PI.sqrt()/2

import json,hashlib,sys
from pathlib import Path
from math import factorial
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)

import sympy as Y
d,e=Y.symbols('d e')
z=1-d;k=(1-e*d)/2;q=(2-d)*k
Z=[Y.Poly(z,d,e)**i for i in range(8)]
K=[Y.Poly(k,d,e)**i for i in range(8)]
Q=[Y.Poly(q,d,e)**i for i in range(45)]
def poch(a,n):
 r=F(1)
 for i in range(n):r*=a+i
 return r
def rational(x):
 x=F(x);return Y.Rational(x.numerator,x.denominator)
PP=[]
for Uj in U:
 store={}
 for ((i,a,b),n,den) in Uj:store[i]=store.get(i,Y.Poly(0,d,e))+Y.Rational(n,den)*Z[a]*K[b]
 PP.append(store)
V=[sum(rational(poch(F(3,2),r)*poch(F(1,2),i-r)/(factorial(r)*factorial(i-r)))*Q[r] for r in range(i+1)) for i in range(44)]
assert all(not c for j,L in enumerate(PP) for i,c in L.items() if i<j)
assert not (PP[1][1]-2*PP[0][0])
assert not PP[2].get(2) and not PP[3].get(3)
src=[]
for h in range(1,41):
 a=F(2*h-1,2)
 R=sum(rational(poch(F(1,2),h-1)*(-1)**(j+1)*factorial(j)*sum(poch(a,r)/factorial(r) for r in range(j+1)))*sum(c*V[j+h-i] for i,c in L.items() if i<=j+h) for j,L in enumerate(PP))
 assert min(i for (i,l),c in R.terms())+h-4>=0
 src.append([(i+h-4,l,F(c)) for (i,l),c in R.terms()])
def ev(L,d,e):
 D=[I(1)];E=[I(1)]
 for i in range(max(r[0] for r in L)):D.append(D[-1]*d)
 for j in range(max(r[1] for r in L)):E.append(E[-1]*e)
 return sum(c*D[i]*E[j] for i,j,c in L if c)
@__import__('functools').lru_cache(None)
def coeff_h(h,e0,e1):
 e=I(e0,e1); Ep=[I(1)]; L=src[h-1]
 for j in range(max(z[1] for z in L)):Ep.append(Ep[-1]*e)
 A=[I(0) for i in range(max(z[0] for z in L)+1)]
 for i,j,c in L:
  if c:A[i]+=c*Ep[j]
 return A
def eval_h(h,d,e):
 a=b=I(0)
 for c in reversed(coeff_h(h,e.a,e.b)):
  b=(b+a)*d
  a=a*d+c
 return a,b
def metric(q):
 a,b=fx(1),fsqrt(fx(1-q))
 for j in range(16):a,b=fdivide(fadd(a,b),2),fsqrt(fmul(a,b))
 return I(F(b[0],B),F(a[1],B))
def mDD(q):
 assert 0<q.a<=q.b<1
 ml,mh=mean(q.a)[0],mean(q.b)[1]
 return I(F(ml,B),F(mh,B)),1/I(metric(q.b).a,metric(q.a).b)
def exp0(x):
 assert 0<=x.a<=x.b<F(1,10)
 return sum(x**j/factorial(j) for j in range(5))+I(0,2*x.b**5/factorial(5))
def expm1_scaled(x,tau):
 r=sum(x**j*tau**(j-1)/factorial(j) for j in range(1,5))
 return r+I(0,2*x.b**5*tau.b**4/factorial(5))
def rs(d,e):
 q=(2-d)*(1-e*d)/2; gm=F(1,2)+e-e*d/2
 m,D=mDD(q)
 A,Bb=-4*d*e**2+6*d*e-10*e+1,-6*d**3*e**2+28*d**2*e**2+5*d**2*e-34*d*e**2-19*d*e+d+12*e**2+14*e-2
 Ad=-4*e**2+6*e
 Bd=-18*d**2*e**2+56*d*e**2+10*d*e-34*e**2-19*e+1
 qd=-(1+2*e)/2+e*d
 mn=(1-m)**2-(1-q)*m**2
 cd=d*(Ad+Bd*m)+Bb*mn*qd/(2*q*gm)
 Ae=-8*d*e+6*d-10
 Be=-12*d**3*e+56*d**2*e+5*d**2-68*d*e-19*d+24*e+14
 ce=Ae+Be*m-Bb*mn*(2-d)/(4*q*gm)
 return q,m,D,gm,cd,ce
def result(th,v,epsilon,Dc,err):
 e=epsilon+F(1,6)
 rat=expm1_scaled(th,(Dc/epsilon)*(Dc/epsilon).sqrt())
 tau=(Dc/epsilon)*(Dc/epsilon).sqrt()
 ratio=exp0(th*tau);D0=Dc*ratio
 z=1-D0;k=(1-e*D0)/2
 q,m,DD,gm,cd,_=rs(D0,e)
 qd=-(1+2*e)/2+e*D0
 ci=rs(I(Dc.a,D0.b),e)[4]
 ci=I(ci.a,ci.b)/I(1,ratio.b) # multiply by dc/ell when c' evaluated at ell in [dc,d].
 N0=96*z**2*gm.sqrt()*(1-k)**3/PI*I(e.a+F(1,2),e.b+F(1,2)).sqrt()/epsilon.sqrt()
 g0=-2*D0/z-e*D0/(4*gm)+3*e*D0/(2*(1-k))
 g=F(7,2)+g0
 pref=(1-k)**2*(1+z)*DD/(N0*epsilon*epsilon.sqrt()*ratio*ratio.sqrt())
 vals=[-pref*ci*rat,I(0),I(0),-pref*(cd+tau*ci*rat*(e*D0/(1-k)-D0/(1+z)+qd*(1-m)/(2*gm)+2-g)),I(0)]
 for h,C in enumerate(src,1):
  p=2*h-1
  fac=1/(epsilon**(h-1)*epsilon.sqrt()*N0*PI.sqrt())
  c,d0=eval_h(h,D0,e)
  vals[0]+=fac*c*v**p
  vals[1]+=fac*c*p*v**(p-1)
  if p>=2:vals[2]+=fac*c*p*(p-1)*v**(p-2)
  vals[3]+=fac*tau*(d0-g0*c)*v**p
  vals[4]+=fac*tau*(d0-g0*c)*p*v**(p-1)
 return [v+I(-err,err) for v in vals]

def assert_gt(X,a):
 assert X.a>F(a), (X.a,F(a))
def assert_lt(X,a):
 assert X.b<F(a),(X.b,F(a))
def report(label,v):
 Q=10**12
 print(label,[((r.a*Q).__floor__(),(r.b*Q).__ceil__()) for r in v],flush=True)

def root_dc(eps):
 eta=F(1,6)+eps;l,h=F(1,10**10),F(1,150)
 assert residual(l,eta)[0]>0 and residual(h,eta)[1]<0
 for j in range(72):
  m=(l+h)/2;lo,hi=residual(m,eta)
  assert lo>0 or hi<0
  if lo>0:l=m
  else:h=m
 return I(l,h)
normU=sum(sum(F(abs(n),d)*2**z for ((i,z,k),n,d) in D) for D in U)
assert 600*normU*F(10,9)**44<10**11
pi4=F(4)
def remainder(E,Dc,T,V):
 eta=E+F(1,6);tau=(Dc/E)*(Dc/E).sqrt()
 assert tau.b<F('1/25')
 # For perturbed complex Theta in radius .01: d=d_c exp(tau Theta).
 dl=Dc.a;du=Dc.b*exp0(I(T.b+F('.01'))*tau).b
 assert (T.a-F('.01'))>0
 # Real part of d is not less than .99 D_c; imaginary part <= .00011 |d|.
 # g=0.6*D_c_lo, and |q|<=1-g by directly squaring 1-(d*gamma).
 g=F('.6')*dl
 pmin=F('.66')*dl
 pimax=F('.00045')*du
 assert (1-pmin)**2+pimax**2<(1-g)**2
 assert du<F('.006')
 # Complex v strip: real v in [V.a-.01,V.b+.01], imag part <=.01.
 vl,vh=V.a-F('.01'),V.b+F('.01')
 SS=F('.99')*E.a*(vl**2-F('.01')**2)/(vh**2+F('.01')**2)**2/du
 SU=E.b/dl/vl**2
 # A tighter SS uses Re(v^-2) minimum at (vh,.01) (differentiate explicitly).
 SS=F('.99')*E.a*(vh**2-F('.01')**2)/(vh**2+F('.01')**2)**2/du
 assert SU/SS<3
 # N=96 d^3.5 z² (1−k)^3 sqrt(gamma) sqrt(a)/(pi sqrt(eps)).
 Nlo=96*dl**3*I(dl).sqrt().a*F('.99')**2*F('.49')**3*F('.8')**2/(pi4*E.sqrt().b)
 # Near: 10^13 coefficient remainder and <1000 total ratios/factorials; gamma(26.5+j) <= 30!.
 # Actual angular source absolute coefficient norm after exact delta shift.
 u0=[sum(abs(F(c))*du**i*eta.b**j for u in L.values() for ((i,j),c) in u.terms()) for L in PP]
 un=sum(u0)
 assert un>0
 near=sum(10000*uj*F(25,24)**(j+41)*factorial(j)*sum(F(101,100)**ell*2*poch(F(1,2),40+ell)/factorial(ell) for ell in range(j+1)) for j,uj in enumerate(u0))/(SS**40*I(SS).sqrt().a)
 # Far: delete exp(Re S/4), integrate e^-x against max(1,x^30).
 # Original angular integrand factor g^-1.5 from endpoint and polynomial bound.
 assert SS>4
 # Peel rate 9*SS/10 on x>=1/2; remaining rate SS/10 integrates polynomial extension.
 cutoff=F(9,10);mid=(1+cutoff)/2
 AA=[F(1)]
 for m in range(1,44):AA.append(1+F(m)/(cutoff*SS)*AA[-1])
 assert sum(F(5,7)**j/factorial(j) for j in range(5))>2
 fast=lambda x:F(1,2**((F(7,5)*x*SS).__floor__()))
 far=2*u0[0]*fast(1)
 # Original compensated integrand gains pointwise denominator on [cutoff,mid].
 for j,uj in enumerate(u0):
  A0=(1-mid);A1=g
  far+=uj*factorial(j)*(1+SU)**j*4*(fast(cutoff)/(A0*I(A0).sqrt().a)+fast(mid)/(A1*I(A1).sqrt().a))
 # Compensating x^{-3/2} terms only use j=0,1.
 far+=16*u0[0]*(1+SU)*fast(cutoff)
 # Actual finite jet extension, no elliptic endpoint penalty.
 for j,uj in enumerate(u0):
  for h in range(1,41):
   u=625*uj*F(25,24)**(j+h)
   for ell in range(j+1):
    m=h-1+ell
    far+=2*factorial(j)*u*SU**ell*cutoff**m*fast(cutoff)*AA[m]/(factorial(ell)*SS)
 err=(near+far)*20000/Nlo
 return err,SS
from functools import lru_cache
root_dc=lru_cache(None)(root_dc)
T=I('.08','.17');V=I('.397','.439'); mid=I('.418')
n0=int(sys.argv[2]);n1=int(sys.argv[3])
for j in range(n0,n1):
 e0=F('.0231')+j*F('.0002');e1=e0+F('.0002')
 el,er=root_dc(e0),root_dc(e1);E=I(e0,e1);Dc=I(el.a,er.b)
 assert rs(Dc,E+F(1,6))[5].a>1
 R,S= remainder(E,Dc,T,V)
 print('panel',j,'epsilon',e0,e1,'S>',float(S),'err',float(R),flush=True)
 assert R<F('.0008')
 l=result(T,I(V.a),E,Dc,R);r=result(T,I(V.b),E,Dc,R);w=result(T,V,E,Dc,R)
 lo=result(I(T.a),mid,E,Dc,R);hi=result(I(T.b),mid,E,Dc,R)
 assert_lt(l[1],'-.005');assert_gt(r[1],'.005')
 assert_gt(w[2],'.75');assert_gt(w[3],'.3');assert_lt(w[3],'.7')
 assert max(abs(w[4].a),abs(w[4].b))<F('.001')
 assert_lt(lo[0],'-.004')
 assert hi[0].a-max(abs(hi[1].a),abs(hi[1].b))*max(mid.a-V.a,V.b-mid.a)>F('.001')
 print('PASS exact tube panel',j,flush=True)
