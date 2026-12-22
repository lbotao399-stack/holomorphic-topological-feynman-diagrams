from fractions import Fraction as F
from math import comb,isqrt,factorial
class I:
 def __init__(s,a,b=None):s.a,s.b=F(a),F(a if b is None else b)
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
  S=10**18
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
T=I(F(19,20));r=F(1,2**56); xc=F('-3436304627526225215357100641310378920218191786404809746713/356811923176489970264571492362373784095686656000000000000'); zc=F('658680567199500306654417748165061271873721791022285197851/713623846352979940529142984724747568191373312000000000000'); DF=1-I(zc-r,zc+r); S=-I(xc-r,xc+r)
Eta=(1-T)/(1+T)/DF;Ep=Eta-F(1,6)
def polys(d,e):
 return -4*d*e**2+6*d*e-10*e+1,-6*d**3*e**2+28*d**2*e**2+5*d**2*e-34*d*e**2-19*d*e+d+12*e**2+14*e-2
# no C-zero preceding the bracket on this slice: strict monotonicity up through d=.08.
d=I('0','.08');A,B=polys(d,Eta)
Ad=-4*Eta**2+6*Eta
Bd=-18*d**2*Eta**2+56*d*Eta**2+10*d*Eta-34*Eta**2-19*Eta+1
qd=-(1+2*Eta)/2+Eta*d
assert B.a>0 and qd.b<0 and (Ad+Bd*I(F(1,2),1)).b<0
assert (12*Eta**2+4*Eta-1).a>0
N=520
mu=[F(comb(2*j,j)**2,16**j) for j in range(N+1)]
def m(q):
 D=B=0
 for j in range(N,-1,-1):
  D=q*D+mu[j];B=q*B+mu[j]*F(2*j+1,2*j+2)
 E=mu[-1]*q**(N+1)/(1-q)
 return I(B/(D+E),(B+E)/D)
def curve(d):
 A,B=polys(d,Eta);q=(2-d)*(1-Eta*d)/2
 return A+B*I(m(q.a).a,m(q.b).b)
L,R=F('.07270978'),F('.07270980')
assert curve(I(L)).a>0>curve(I(R)).b
DC=I(L,R);Tau=(DC/Ep)*(DC/Ep).sqrt()
Theta=log(DF/DC)/Tau
Sig=DF*S/Ep;v=(1/Sig).sqrt()
ThetaModel=F(32,27)*I(2).sqrt()*G*Eta*Eta.sqrt()
SigModel=F(9,8)/Eta
PV=Theta/2-F(4,3)*Eta*G*v+G*v**3/2
PD=-F(4,3)*Eta*G+F(3,2)*G*v**2
def out(name,B,X=10**9):
 print(name,(B.a*X).__floor__(),(B.b*X).__ceil__())
for name,B in [('Eta',Eta),('C/d² lower',curve(I(L))),('C/d² upper',curve(I(R))),('delta_c',DC),('tau',Tau),('Theta',Theta),('Sigma',Sig),('Theta model',ThetaModel),('Sigma model',SigModel),('P leading',PV),('P_v leading',PD),('Theta discrepancy',ThetaModel-Theta),('Sigma discrepancy',Sig-SigModel)]:out(name,B)
assert PV.b<-F('.03') and PD.b<-F('.09')
assert (ThetaModel-Theta).a>F('.08') and (Sig-SigModel).a>1
print('PASS exact actual Watson coordinates and leading-model discrepancy at t=.95')

# α=eta is frozen at the actual .95 fold. Logδ moves in the following interval.
DF0=DF; Sf=S; vf=v
w=F(1,10**12);D=DF0*I(1-w,1+w);V=vf+I(-F(1,5000),F(1,5000))
Z=1-D; K=(1-Eta*D)/2; Q=(1+Z)*K; S=Ep/D/V**2
N=96*D*Z**2*(1-Q).sqrt()*(1-K)**3/PI*(Eta+F(1,2)).sqrt()*D**2/Ep.sqrt()
g=3-2*D/Z+D*(K+(1+Z)*Eta/2)/(2*(1-Q))+3*Eta*D/(2*(1-K))
HH=-(S+xc)
wphase=F('.0092')
assert max(abs(HH.a),abs(HH.b))<wphase and S.b<F('9.65')
assert (1-Q.b)**3>F(1,80**2) and (1-Q.b)**5>F(9,4*2000**2)
# Reported exact angular center arrays, ±outward integers ×10^-18.
rawsets=[[(-2424217300, 2424217300), (-984002148, 984002148), (176379444539, 177456305214), (166552556796, 167233205834), (138391648278, 138869567120), (115758284881, 116122297148), (99457456590, 99752760641), (87671877019, 87923403803), (78889166240, 79111616344)],
[(-9247773333110683, -9247621892225191), (-930069256449765, -930009207795352), (-187076199923913, -187043331851367), (-56186164297014, -56165274670681), (-22300793928064, -22286010733130), (-10902600738051, -10891237702480), (-6253872608394, -6244564067542), (-4054950117856, -4046942589107)],
[(37445909702690172, 37446192641040641), (3800750946925419, 3800858120533378), (741053028374818, 741110107650138), (205192961865692, 205228692519638), (69829393256277, 69854447289908), (26187443606867, 26206584939636), (9446516451486, 9462130376558), (2157105662216, 2170495075633)]]
arrays=[[I(F(a,10**18),F(b,10**18)) for a,b in arr] for arr in rawsets]
def coeff(d,a):return [arrays[d][a+n]/F(factorial(n)) for n in range(7)]
def mulpoly(A,B):
 C=[I(0)]*(len(A)+len(B)-1)
 for i,x in enumerate(A):
  for j,y in enumerate(B):C[i+j]=C[i+j]+x*y
 return C
def total(*arrays):
 L=max(map(len,arrays))
 return [sum(a[i] for a in arrays if i<len(a)) for i in range(L)]
def scl(a,c):return [x*c for x in a]
Sp=[I(-xc),I(-1)]
B=total(scl(coeff(0,0),1+g),scl(mulpoly(Sp,coeff(0,1)),-(3+g)),
 scl(coeff(1,0),D),scl(coeff(2,0),Eta*D/2),mulpoly(mulpoly(Sp,Sp),coeff(0,2)),
 scl(mulpoly(Sp,coeff(1,1)),-D),scl(mulpoly(Sp,coeff(2,1)),-Eta*D/2))
bv=I(0)
for b in reversed(B):bv=b+HH*bv
# Rigorous angular Taylor upper bound for each actual derivative, no inferred cancellation.
import sys,json,hashlib
from pathlib import Path
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw); Smax=F('9.65')
A=[sum(F(abs(n),d)*Z.b**z*K.b**k for ((i,z,k),n,d) in l) for l in U]
AZ=[sum(z*F(abs(n),d)*Z.b**(z-1)*K.b**k for ((i,z,k),n,d) in l if z) for l in U]
AK=[sum(k*F(abs(n),d)*Z.b**z*K.b**(k-1) for ((i,z,k),n,d) in l if k) for l in U]
def sourcebound(d,a):
 r=a+7;O=0
 for j in range(4):
  coeff0=[80*A[j],80*AZ[j]+2000*K.b*A[j],80*AK[j]+2000*(1+Z.b)*A[j]][d]
  O+=coeff0*sum(comb(r,l)*F(factorial(j),factorial(j-l))*Smax**(j-l) for l in range(min(r,j)+1))
 return O*wphase**7/factorial(7)
u=(1+g).b*sourcebound(0,0)+(3+g).b*S.b*sourcebound(0,1)
u+=D.b*sourcebound(1,0)+(Eta*D/2).b*sourcebound(2,0)
u+=S.b**2*sourcebound(0,2)+(S*D).b*sourcebound(1,1)+(S*Eta*D/2).b*sourcebound(2,1)
TRUE=Tau*2*S/(V*N)*(bv+I(-u,u))
out('true mixed P_Theta_v',TRUE)
# Order-10 exact jet mixed derivative; constant D0 term has no v derivative.
def poch(a,n):
 r=F(1)
 for j in range(n):r*=a+j
 return r
Zd=-D; Kd=-Eta*D/2;Qd=Zd*K+(1+Z)*Kd
def ce(j,i,dot):
 a=I(0)
 for ((x,z,k),n,de) in U[j]:
  if x!=i:continue
  c=F(n,de)
  if not dot:a+=c*Z**z*K**k
  else:
   if z:a+=c*z*Z**(z-1)*Zd*K**k
   if k:a+=c*k*Z**z*K**(k-1)*Kd
 return a
def lc(n,dot):
 if not dot:return sum(poch(F(3,2),r)/factorial(r)*poch(F(1,2),n-r)/factorial(n-r)*Q**r for r in range(n+1))
 return sum(poch(F(3,2),r)/factorial(r)*poch(F(1,2),n-r)/factorial(n-r)*r*Q**(r-1)*Qd for r in range(1,n+1))
LC=[lc(i,False) for i in range(14)];LCD=[lc(i,True) for i in range(14)]
def co(j,n,dot):
 if not dot:return sum(ce(j,i,False)*LC[n-i] for i in range(n+1))
 return sum(ce(j,i,True)*LC[n-i]+ce(j,i,False)*LCD[n-i] for i in range(n+1))
PJ=I(0)
for h in range(1,11):
 A=[];t0=F(2*h-1,2)
 for flag in [False,True]:
  A.append(-sum((-1)**j*factorial(j)*sum(poch(t0,l)/factorial(l) for l in range(j+1))*co(j,j+h,flag) for j in range(4)))
 fac=poch(F(1,2),h-1)/PI.sqrt()*(D/Ep)**(h-1)*(D/Ep).sqrt()/N
 PJ+=(2*h-1)*fac*(A[1]+(t0-g)*A[0])*V**(2*h-2)
JET=Tau*PJ
out('order10 mixed P_Theta_v',JET)
out('order10 mixed remainder',TRUE-JET)
assert TRUE.a>F('.01')
print('PASS nonzero exact mixed derivative over physical box; leading cubic mixed derivative zero')
