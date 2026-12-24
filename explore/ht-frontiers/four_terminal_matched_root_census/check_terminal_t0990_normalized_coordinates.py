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



from math import factorial
def metric(q):
 a,b=fx(1),fsqrt(fx(1-q))
 for j in range(16):a,b=fdivide(fadd(a,b),2),fsqrt(fmul(a,b))
 return I(F(b[0],B),F(a[1],B))
def mDD(q):
 assert 0<q.a<=q.b<1
 ml,mh=mean(q.a)[0],mean(q.b)[1]
 return I(F(ml,B),F(mh,B)),1/I(metric(q.b).a,metric(q.a).b)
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

d0=I('.02130244164','.02130444164'); eta=F(1,199)/d0; ep=eta-F(1,6)
S=I('17.5553117962','17.5556117962')
def root_dc(e):
 l,h=F('.001'),F('.05')
 assert residual(l,e)[0]>0 and residual(h,e)[1]<0
 for j in range(80):
  m=(l+h)/2;lo,hi=residual(m,e)
  assert lo>0 or hi<0
  if lo>0:l=m
  else:h=m
 return I(l,h)
DC=I(root_dc(eta.a).a,root_dc(eta.b).b)
assert rs(DC,eta)[5].a>1
assert eta.a>F('.235') and eta.b<F('.237')
assert residual(DC.a,eta.a)[0]>0 and residual(DC.b,eta.b)[1]<0
tau=DC/ep*(DC/ep).sqrt()
Theta=log(d0/DC)/tau
v=(ep/(d0*S)).sqrt()
for n,Q in [('dc',DC),('eps',ep),('tau',tau),('Theta',Theta),('v',v),('d/eps2',d0/ep**2)]:
 print(n,(Q.a*10**12).__floor__(),(Q.b*10**12).__ceil__())
