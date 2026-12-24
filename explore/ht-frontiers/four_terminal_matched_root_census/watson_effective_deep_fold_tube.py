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
Q=[Y.Poly(q,d,e)**i for i in range(19)]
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
V=[sum(rational(poch(F(3,2),r)*poch(F(1,2),i-r)/(factorial(r)*factorial(i-r)))*Q[r] for r in range(i+1)) for i in range(18)]
assert all(not c for j,L in enumerate(PP) for i,c in L.items() if i<j)
assert not (PP[1][1]-2*PP[0][0])
assert not PP[2].get(2) and not PP[3].get(3)
src=[]
for h in range(1,15):
 a=F(2*h-1,2)
 R=sum(rational(poch(F(1,2),h-1)*(-1)**(j+1)*factorial(j)*sum(poch(a,r)/factorial(r) for r in range(j+1)))*sum(c*V[j+h-i] for i,c in L.items() if i<=j+h) for j,L in enumerate(PP))
 assert min(i for (i,l),c in R.terms())+h-4>=0
 src.append([(i+h-4,l,F(c)) for (i,l),c in R.terms()])
def ev(L,d,e):
 D=[I(1)];E=[I(1)]
 for i in range(max(r[0] for r in L)):D.append(D[-1]*d)
 for j in range(max(r[1] for r in L)):E.append(E[-1]*e)
 return sum(c*D[i]*E[j] for i,j,c in L if c)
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
E=I('.0099','.0101')
ETA=E+F(1,6)
DC=I(F(1702149810462313581968517725947,10**38),F(2376468171734428207670850662695,10**38))
# For fixed d in this range, show C_eta>0. The d-monotonic uniqueness is global up to .001 in the fixed threshold note.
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
assert rs(DC,ETA)[5].a>1
assert residual(DC.a,ETA.a)[0]>0 and residual(DC.b,ETA.b)[1]<0
def result(th,v,epsilon=E,Dc=DC):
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
  c=ev(C,D0,e)
  d0=ev([(i,j,i*a) for i,j,a in C],D0,e)
  vals[0]+=fac*c*v**p
  vals[1]+=fac*c*p*v**(p-1)
  if p>=2:vals[2]+=fac*c*p*(p-1)*v**(p-2)
  vals[3]+=fac*tau*(d0-g0*c)*v**p
  vals[4]+=fac*tau*(d0-g0*c)*p*v**(p-1)
 return [v+I(-F(1,10**14),F(1,10**14)) for v in vals]

def assert_gt(X,a):
 assert X.a>F(a), (X.a,F(a))
def assert_lt(X,a):
 assert X.b<F(a),(X.b,F(a))
def report(label,v):
 Q=10**12
 print(label,[((r.a*Q).__floor__(),(r.b*Q).__ceil__()) for r in v],flush=True)
T=I('.09','.14');Vb=I('.37','.423')
L=result(T,I('.37'));R=result(T,I('.423'));W=result(T,Vb);lo=result(I('.09'),I('.396'));hi=result(I('.14'),I('.396'))
assert_lt(L[1],'-.0189');assert_gt(R[1],'.0197')
assert_gt(W[2],'.9543');assert_lt(W[2],'1.1593')
assert_gt(W[3],'.4772');assert_lt(W[3],'.5239')
assert_gt(W[4],'-1.5e-14');assert_lt(W[4],'1.5e-14')
assert_lt(lo[0],'-.0062');assert_gt(hi[0],'.009')
assert_gt(hi[1],'-.01');assert_lt(hi[1],'.01')
# At the high Theta face, strict convexity and the tangent at .396 yield a positive value over the entire v interval.
assert hi[0].a-F('.01')*F('.027')>0
for label,Mm in [('left',L),('right',R),('mixed',W),('low',lo),('high tangent',hi)]:report(label,Mm)
dlo,dhi=F('1.70e-8'),F('2.38e-8')
assert DC.a>dlo and DC.b*exp0(I('.15')*I('4e-9')).b<dhi
assert ((DC/E)*(DC/E).sqrt()).b<F('4e-9')
assert dlo*(F(1,2)+ETA.a-ETA.b*dhi/2)>F('1.1e-8')
assert (1-F('1.1e-8'))**2+F('1e-16')**2<(1-F('1e-8'))**2
assert 96*dlo**3*F('.99')**2*F('.0001')*F('.49')**3*F('.8')/F('.41')>F(1,10**31)
assert E.b/dlo/F('.36')**2<5*10**6
assert E.a*(F('.36')**2-F('.01')**2)/(F('.433')**2+F('.01')**2)**2/dhi-F('.01')>10**6
normU=sum(sum(F(abs(n),d)*2**z for ((i,z,k),n,d) in D) for D in U)
assert 48*normU*F(4,3)**18<10**12
near=F(10**16*factorial(18),10**87)
far=F(10**45*factorial(18)*factorial(50),250000**50)
assert (near+far)*10**31*2*100**2<F(1,10**14)
print('PASS uniform actual fold tube and exact derivative signs')

def rhsM(d,e,dp):
 q,m,DD,gm,M,Ce=rs(d,e)
 p=1-q
 B0=-6*d**3*e**2+28*d**2*e**2+5*d**2*e-34*d*e**2-19*d*e+d+12*e**2+14*e-2
 Bd=-18*d**2*e**2+56*d*e**2+10*d*e-34*e**2-19*e+1
 Bep=-12*d**3*e+56*d**2*e+5*d**2-68*d*e-19*d+24*e+14+Bd*dp
 Bdp=(-36*d*e**2+56*e**2+10*e)*dp-36*d**2*e+112*d*e+10*d-68*e-19
 qd=-(1+2*e)/2+e*d
 qdp=-1+d+e*dp
 qp=qd*dp-(2-d)*d/2
 gp=1-d/2-e*dp/2
 nn=(1-m)**2-p*m**2
 mp=nn*qp/(2*q*p)
 np=(-2*(1-m)-2*p*m)*mp+qp*m**2
 Ad=-4*e**2+6*e
 Ap=6-8*e
 X=B0*nn*qd/(2*q*gm)
 Mprime=dp*(Ad+Bd*m)+d*(Ap+Bdp*m+Bd*mp)+(Bep*nn*qd+B0*np*qd+B0*nn*qdp)/(2*q*gm)-X*(qp/q+gp/gm)
 return Mprime
def eta_guard():
 q,m,DD,gm,M,Ce=rs(DC,ETA)
 assert M.b<0
 ldcp=Ce/(-M)
 tau=(DC/E)*(DC/E).sqrt()
 ldtaup=F(3,2)*(ldcp-1/E)
 th=I('.09','.14')
 ratio=exp0(th*tau)
 rprime=th*tau*ldtaup
 d=DC*ratio
 dlogp=ldcp+rprime
 dp=d*dlogp
 box=I(DC.a,d.b)
 Mv=rs(box,ETA)[4]
 Mp=rhsM(box,ETA,box*(ldcp+I(0,1)*rprime))
 q,m,DD,gm,M,Ce=rs(d,ETA)
 qd=-(1+2*ETA)/2+ETA*d
 qp=qd*dp-(2-d)*d/2
 gp=1-d/2-ETA*dp/2
 z=1-d;k=(1-ETA*d)/2
 a=ETA+F(1,2)
 N0=96*z**2*gm.sqrt()*(1-k)**3/PI*a.sqrt()/E.sqrt()
 Nlogp=-2*dp/z+gp/(2*gm)+F(3,2)*(d+ETA*dp)/(1-k)+1/(2*a)-1/(2*E)
 pref=(1-k)**2*(1+z)*DD/(N0*E*E.sqrt()*ratio*ratio.sqrt())
 prefLogp=(d+ETA*dp)/(1-k)-dp/(1+z)+(1-m)*qp/(2*(1-q))-Nlogp-F(3,2)/E-F(3,2)*rprime
 Pe=-pref*th*(Mp+Mv*prefLogp)
 v=I('.37','.423')
 for h,C in enumerate(src,1):
  p=2*h-1
  fac=1/(E**(h-1)*E.sqrt()*N0*PI.sqrt())
  c=ev(C,d,ETA)
  Cp=ev([(i,j,i*b) for i,j,b in C],d,ETA)*dlogp+ev([(i,j-1,j*b) for i,j,b in C if j],d,ETA)
  Pe+=fac*v**p*(Cp+(-F(p,2)/E-Nlogp)*c)
 Pe=Pe+I('-1e-12','1e-12')
 report('eta derivative', [ldcp,ldtaup,dlogp,Mv,Mp,Pe])
 # P_eta here follows a constant Theta; the implicit fold slope obeys Theta_f'=-P_eta/P_Theta.
 assert_gt(ldcp,'1000');assert_lt(ldcp,'3000')
 assert max(abs(Pe.a),abs(Pe.b))<1000
 SLOPE=ldcp+rprime-tau*Pe/I('.4772','.5239')
 assert SLOPE.a>F('1634.02') and SLOPE.b<F('1703.94')
 print('PASS strict larger eta implies increasing d_f and decreasing physical t_f')
eta_guard()
