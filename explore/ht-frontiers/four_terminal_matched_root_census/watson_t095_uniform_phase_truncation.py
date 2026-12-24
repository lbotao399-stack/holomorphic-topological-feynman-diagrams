from fractions import Fraction as F
from math import comb,isqrt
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
# First two nonconstant exact angular Watson jets of W=S H(-S).
import json,hashlib,sys
from pathlib import Path
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
Z=1-DF;K=T/(1+T);Q=(1+Z)*K
def ce(j,i):
 return sum(F(n,d)*Z**z*K**l for ((x,z,l),n,d) in U[j] if x==i)
c=ce(0,0);h1=(1+3*Q)/2;h2=F(3,8)+F(3,4)*Q+F(15,8)*Q**2
A0=ce(0,1)+h1*c;A1=ce(1,2)+h1*ce(1,1)
B0=ce(0,2)+h1*ce(0,1)+h2*c;B1=ce(1,3)+h1*ce(1,2)+h2*ce(1,1)
B2=ce(2,4);B3=ce(3,5)
def DD(q):
 a=0
 for j in range(N,-1,-1):a=q*a+mu[j]
 return I(a,a+mu[-1]*q**(N+1)/(1-q))
D0=-(1-K)**2*(1+Z)*I(DD(Q.a).a,DD(Q.b).b)*DF**2*curve(DF)
d1=(-A0+F(3,2)*A1)/PI.sqrt()
d3=G/PI*(-B0+F(5,2)*B1-F(35,4)*B2+F(315,8)*B3)
NN=96*DF*Z**2*(1-Q).sqrt()/(PI*(1+T)**3)
norm=NN*(Eta+F(1,2)).sqrt()*DF**2/Ep.sqrt()
P0=D0/norm
P1=d1*(DF/Ep).sqrt()/norm
P3=d3*(DF/Ep)*(DF/Ep).sqrt()/norm
PJ=P0+P1*v+P3*v**3
PDJ=P1+3*P3*v**2
for n,B in [('exact P constant',P0),('exact P v jet',P1),('exact P v3 jet',P3),('corrected Watson P',PJ),('corrected Watson dP/dv',PDJ)]:out(n,B)
assert PJ.b<-F('.01') or PJ.a>F('.01') or PDJ.b<-F('.02') or PDJ.a>F('.02')
print('PASS corrected-jet quantitative discrepancy')
# Higher exact Watson coefficients, cumulative at the exact finite seam.
def poch(a,n):
 r=F(1)
 for j in range(n):r*=a+j
 return r
from math import factorial
Lcoef=[sum(poch(F(3,2),r)/factorial(r)*poch(F(1,2),l-r)/factorial(l-r)*Q**r for r in range(l+1)) for l in range(20)]
def Qcoef(j,n):return sum(ce(j,i)*Lcoef[n-i] for i in range(n+1))
CP=P0;CD=I(0); JETS=[]
for h in range(1,15):
 t0=F(2*h-1,2)
 Hjet=I(0)
 for j in range(4):
  Hjet-=(-1)**j*factorial(j)*sum(poch(t0,l)/factorial(l) for l in range(j+1))*Qcoef(j,j+h)
 B=Hjet*poch(F(1,2),h-1)/PI.sqrt()*(DF/Ep)**(h-1)*(DF/Ep).sqrt()/norm
 JETS.append(B); CP+= B*v**(2*h-1); CD+=(2*h-1)*B*v**(2*h-2)
 out('h'+str(h)+' contribution',B*v**(2*h-1));out('h'+str(h)+' cumulative P',CP);out('h'+str(h)+' cumulative derivative',CD)
print('PASS exact higher-jet estimates; not a remainder bound')
# Independent directed angular Hxx certificate on |xi-xi_center|<=.0091:
HH=I(F(1750756,10**13),F(1787602,10**13))
w=F(1,5000);V=I(v.a-w,v.b+w);SV=Ep/DF/V**2
dist=max(abs(SV.a-S.b),abs(SV.b-S.a))
assert dist+F(1,2**56)<F('.0091')
HX=I(-dist*HH.b,dist*HH.b)
HH0=I(0,dist**2*HH.b/2)
PP2=(6*SV/V**2*(HH0-SV*HX)+4*SV**2/V**2*(-2*HX+SV*HH))/norm
out('actual curvature uniform',PP2)
def jmin(X):
 return 0 if X.a<=0<=X.b else min(abs(X.a),abs(X.b))
def jmax(X):return max(abs(X.a),abs(X.b))
A=P0;AD=I(0);DD=I(0);bounds=[]
for h,B in enumerate(JETS,1):
 n=2*h-1
 A+=B*v**n;AD+=n*B*v**(n-1)
 if n>=2:DD+=n*(n-1)*B*V**(n-2)
 R2=PP2-DD
 R1=-AD+I(-w,w)*R2
 R0=-A-I(-w,w)*AD+I(0,w*w/2)*R2
 lower=max(jmin(A),jmin(AD));upper=max(jmax(R0),jmax(R1))
 bounds.append((lower,upper))
 if h>=8:
  out('n'+str(h)+' uniform remainder',R0)
  out('n'+str(h)+' uniform derivative remainder',R1)
  out('n'+str(h)+' C1 norm enclosure',I(lower,upper))
assert bounds[9][1]<min(l for i,(l,u) in enumerate(bounds) if i!=9)
assert bounds[9][0]>F('.0018') and bounds[9][1]<F('.0021')
print('PASS exact unique minimax order 10 among first 14 on centered finite v-window')
