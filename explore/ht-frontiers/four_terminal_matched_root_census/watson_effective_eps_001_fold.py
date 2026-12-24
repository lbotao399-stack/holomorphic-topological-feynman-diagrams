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
EPS=F(1,100); ETA=F(53,300)
dc=I(F(2014600069381692871521254032033,10**38),F(2014600069381692871521334811391,10**38))
tau=(dc/EPS)*(dc/EPS).sqrt()
def exp0(x):
 assert 0<=x.a<=x.b<F(1,10)
 return sum(x**j/factorial(j) for j in range(5))+I(0,2*x.b**5/factorial(5))
def metric(q):
 a,b=fx(1),fsqrt(fx(1-q))
 for j in range(16):a,b=fdivide(fadd(a,b),2),fsqrt(fmul(a,b))
 return I(F(b[0],B),F(a[1],B))
def mDD(q):
 assert 0<q.a<=q.b<1
 ml,mh=mean(q.a)[0],mean(q.b)[1]
 return I(F(ml,B),F(mh,B)),1/I(metric(q.b).a,metric(q.a).b)
def polys(d):
 e=ETA
 A=-4*d*e**2+6*d*e-10*e+1
 L=-6*d**3*e**2+28*d**2*e**2+5*d**2*e-34*d*e**2-19*d*e+d+12*e**2+14*e-2
 return A,L
def cprime(d):
 A,L=polys(d);e=ETA
 Ad=-4*e**2+6*e
 Ld=-18*d**2*e**2+56*d*e**2+10*d*e-34*e**2-19*e+1
 q=(2-d)*(1-e*d)/2;qd=-(1+2*e)/2+e*d;m,dd=mDD(q)
 # m_q = [(1-m)^2-(1-q)m^2]/[2q(1-q)].
 mq=((1-m)**2-(1-q)*m**2)/(2*q*(1-q))
 return Ad+Ld*m+L*mq*qd
# Exact polynomial algebra in delta.
def p_add(x,y):
 z=[F(0)]*max(len(x),len(y))
 for i,c in enumerate(x):z[i]+=c
 for i,c in enumerate(y):z[i]+=c
 return z
def p_mul(x,y):
 z=[F(0)]*(len(x)+len(y)-1)
 for i,a in enumerate(x):
  for j,b in enumerate(y):z[i+j]+=a*b
 return z
def p_s(a,x):return [a*c for c in x]
def p_p(x,n):
 a=[F(1)]
 for j in range(n):a=p_mul(a,x)
 return a
def ev(x,d):
 a=I(0)
 for c in reversed(x):a=a*d+c
 return a
def poch(a,n):
 r=F(1)
 for i in range(n):r*=a+i
 return r
zpoly=[F(1),F(-1)]
kpoly=[F(1,2),-ETA/2]
qpoly=p_mul([F(2),F(-1)],kpoly)
Qpowers=[p_p(qpoly,j) for j in range(19)]
U_poly=[{} for j in range(4)]
for L,Uj in zip(U_poly,U):
 for ((i,z,k),n,d) in Uj:L[i]=p_add(L.get(i,[0]),p_s(F(n,d),p_mul(p_p(zpoly,z),p_p(kpoly,k))))
assert all(not any(c) for j,L in enumerate(U_poly) for i,c in L.items() if i<j)
assert not any(p_add(U_poly[1][1],p_s(-2,U_poly[0][0])))
assert not any(U_poly[2].get(2,[0])) and not any(U_poly[3].get(3,[0]))
V=[]
for l in range(18):
 T=[0]
 for r in range(l+1):T=p_add(T,p_s(poch(F(3,2),r)*poch(F(1,2),l-r)/(factorial(r)*factorial(l-r)),Qpowers[r]))
 V.append(T)
source=[]
for h in range(1,15):
 a=F(2*h-1,2)
 R=[0]
 for j,L in enumerate(U_poly):
  l=j+h
  for i,c in L.items():
   if i<=l:R=p_add(R,p_s(-(-1)**j*factorial(j)*sum(poch(a,r)/factorial(r) for r in range(j+1)),p_mul(c,V[l-i])))
 source.append(p_s(poch(F(1,2),h-1),R))
normU=sum(sum(F(abs(n),d)*2**z for ((i,z,k),n,d) in D) for D in U) # |z|<2, |k|<1 
assert 48*normU*F(4,3)**18<10**12
# Run the simple rational bounds used by the analytic complex remainder.
dlo,dhi=F('2e-8'),F('2.02e-8')
gaplo=F('1e-8'); Sa=10**6; Sb=5*10**6
assert (1-F('1.3e-8'))**2+F('1e-16')**2<(1-gaplo)**2
assert 96*dlo**3*F('.99')**2*F('.0001')*F('.49')**3*F('.8')/F('.4')>F(1,10**31)
assert EPS/dlo/F('.37')**2<Sb
assert EPS*(F('.37')**2-F('.01')**2)/(F('.42')**2+F('.01')**2)**2/dhi-F('.01')>Sa
near=F(10**16*factorial(18),Sa**14*1000)
far=F(10**45*factorial(18)*factorial(50),250000**50)
assert (near+far)*10**31*2*100**2<F(1,10**14)
def result(th,v):
 d=dc*exp0(th*tau); z=1-d;k=(1-ETA*d)/2;q=(1+z)*k;t=k/(1-k)
 qd=-(1+2*ETA)/2+ETA*d
 m,D=mDD(q)
 N=96*d*z**2*(1-q).sqrt()*(1-k)**3/PI*I(ETA+F(1,2)).sqrt()*d**2/I(EPS).sqrt()
 gg=3-2*d/z-d*qd/(2*(1-q))+3*ETA*d/(2*(1-k))
 pref=(1-k)**2*(1+z)*D*d**2/N
 cf=cprime(d);ci=cprime(I(dc.a,d.b))
 C=ci*dc*(exp0(th*tau)-1)
 vals=[-pref*C,I(0),I(0),-tau*pref*(d*cf+C*(ETA*d/(1-k)-d/(1+z)+d*qd*(1-m)/(2*(1-q))+2-gg)),I(0)]
 for h,c in enumerate(source,1):
  a=F(2*h-1,2);p=2*h-1
  fac=(d/EPS)**(h-1)*(d/EPS).sqrt()/(N*PI.sqrt())
  coef=ev(c,d)
  deriv=ev([i*ci for i,ci in enumerate(c)],d)
  vals[0]+=fac*coef*v**p
  vals[1]+=fac*coef*p*v**(p-1)
  if p>=2: vals[2]+=fac*coef*p*(p-1)*v**(p-2)
  vals[3]+=fac*tau*(deriv+(a-gg)*coef)*v**p
  vals[4]+=fac*tau*(deriv+(a-gg)*coef)*p*v**(p-1)
 return [v+I(-F(1,10**14),F(1,10**14)) for v in vals]
def verify(th,v,idx,lo,hi):
 r=result(th,v)[idx];p=10**12
 print(idx,(r.a*p).__floor__(),(r.b*p).__ceil__(),flush=True)
 assert F(lo)<r.a<=r.b<F(hi),(idx,float(r.a),float(r.b),lo,hi)
T=I('.10','.12');Vbox=I('.38','.41')
verify(T,I('.38'),1,'-.04','-.005')
verify(T,I('.41'),1,'.005','.04')
verify(T,Vbox,2,'.9','1.2')
verify(T,Vbox,3,'.49','.51')
verify(T,Vbox,4,'-.00001','.00001')
verify(I('.10'),I('.396'),0,'-.009','-.002')
for j in range(12):
 v=F('.38')+j*F('.0025')
 verify(I('.12'),I(v,v+F('.0025')),0,'.001','.010')
print('PASS physical fold and strict mixed box')
