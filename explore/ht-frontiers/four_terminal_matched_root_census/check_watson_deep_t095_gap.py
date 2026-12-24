from math import factorial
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


EPS=F(231,10000); ETA=F(1,6)+EPS
DC=I(F(25507141251889018052327013860802582,10**38),F(25507141251889018052327013941581939,10**38))
tau=DC/EPS*(DC/EPS).sqrt()
r=I('.08','.17')*tau
assert 0<r.a<r.b<F(1,10)
ex=sum(r**j/factorial(j) for j in range(5))+I(0,2*r.b**5/factorial(5))
d=DC*ex;t=2/(1+ETA*d)-1;bb=1/(1-d)
v=I('.35','.46');S=EPS/(d*v**2)
D95=I('.0769919327','.0769919328')
E95=F(1,39)/D95
T95=I('.95')
def dec(name,Q,p=10**12):
 print(name,(Q.a*p).__floor__(),(Q.b*p).__ceil__())
for n,Q in [('eta_deep',I(ETA)),('tau_deep',tau),('d_deep',d),('t_deep',t),('b_deep',bb),('negative_xi_at_deep',-S),('eta95',E95),('t_gap',t-T95),('eta_gap',E95-ETA),('d_gap',D95-d),('d95_over_d',D95/d),('temp_gaps_ratio',(1-T95)/(1-t)),('d_over_eps2',d/EPS**2)]:
 dec(n,Q)
