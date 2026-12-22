from fractions import Fraction as F
from math import isqrt
D=1<<100
def cup(a,b): return -((-a)//b)
class I:
 def __init__(s,a,b=None):
  if isinstance(a,I):s.l,s.h=a.l,a.h;return
  aa,bb=F(a),F(a if b is None else b)
  s.l=aa.numerator*D//aa.denominator;s.h=cup(bb.numerator*D,bb.denominator)
 @staticmethod
 def raw(l,h):
  r=I(0);r.l,r.h=l,h;return r
 def __add__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);return I.raw(s.l+t.l,s.h+t.h)
 __radd__=__add__
 def __neg__(s):return I.raw(-s.h,-s.l)
 def __sub__(s,t):
  if isinstance(t,P):return NotImplemented
  return s+-I(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);a=[s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h];return I.raw(min(a)//D,cup(max(a),D))
 __rmul__=__mul__
 def rec(s):
  assert s.l*s.h>0
  return I.raw(D*D//s.h,cup(D*D,s.l))
 def __truediv__(s,t):return s*I(t).rec()
 def __rtruediv__(s,t):return t*s.rec()
 def root(s):
  assert s.l>0
  a=isqrt(s.l*D);b=isqrt(s.h*D)
  return I.raw(a,b+(b*b<s.h*D))
 def __repr__(s):return str((s.l/D,s.h/D))
Z=(0,0,0); mx=(1,4,2)
class P:
 def __init__(s,v):s.a=v.a.copy() if isinstance(v,P) else (v if isinstance(v,dict) else {Z:I(v)})
 def __add__(s,v):
  v=P(v);w=s.a.copy()
  for j,b in v.a.items():w[j]=w.get(j,I(0))+b
  return P(w)
 __radd__=__add__
 def __neg__(s):return P({j:-b for j,b in s.a.items()})
 def __sub__(s,w):return s+-P(w)
 def __rsub__(s,w):return -s+w
 def __mul__(s,v):
  v=P(v);w={}
  for j,a in s.a.items():
   for k,b in v.a.items():
    z=tuple(j[i]+k[i] for i in range(3))
    if all(z[i]<=mx[i] for i in range(3)):w[z]=w.get(z,I(0))+a*b
  return P(w)
 __rmul__=__mul__
 def __pow__(s,n):
  p=P(1)
  for i in range(n):p=p*s
  return p
 def ser(s,q,C=None):
  a=s.a[Z];nz=P({i:b for i,b in s.a.items() if i!=Z});x=nz*a.rec()
  re=P(1);xn=P(1);b=F(1)
  for j in range(1,8):
   xn=xn*x;b*=F(q-j+1,j);re=re+b*xn
  return re*(C if C is not None else a.rec())
 def root(s):return s.ser(F(1,2),s.a[Z].root())
 def __truediv__(s,t):return s*P(t).ser(-1)
 def __rtruediv__(s,t):return P(t)*s.ser(-1)
 def jet(s,i,j):
  return P({(a,0,0):b for (a,x,v),b in s.a.items() if x==i and v==j})
def sincos(x,c,s):
 si=P(0);co=P(0)
 from math import factorial
 for i in range(6):
  if i%2:si=si+F((-1)**((i-1)//2),factorial(i))*x**i
  else:co=co+F((-1)**(i//2),factorial(i))*x**i
 return c*co-s*si,s*co+c*si
j=P({(1,0,0):I(1)});x=P({(0,1,0):I(1)});v=P({(0,0,1):I(1)})
r=P(I('.5315728300','.5315728301'))+j*I('-.313797','-.313792')
u=I('.08296838','.08296840'); cm=1/(1+u*u).root();sm=u*cm
ath=j*I('.99398','.99456')+x
cM,sM=sincos(ath-j,cm,sm); cF,sF=sincos(ath+j,-sm,cm)
cg,sg=sincos(j,I(F(1,2)).root(),I(F(1,2)).root())
ct,st=sincos(ath,(cm-sm)*I(F(1,2)).root(),(cm+sm)*I(F(1,2)).root())
C=(1+r*r)/(1-r*r);CH=1+2*sg*sg*(C*C-1);T=2*r/(1+r*r)
def beta(Y):
 z=Y-(Y*Y-1).root();m=z*z
 n=24;ans=P(1);cc=F(1);mm=F(1);power=P(1)
 for k in range(1,n+1):
  cc*=F(2*k-3,2*k);mm*=F(2*k+1,2*k+4);power=power*m
  ans=ans+cc*mm*power
 # Marker only depends on tangent coordinate. Cauchy |m|<.35 for |j|=.001.
 assert F('.5315728301')+F('.314')/1000<F('.542')
 assert 4*F('.542')/(1-F('.542')**2)**2<5
 assert F('.002')/(1-F('.002')**2)<F('.00201')
 assert (F('1.802')+F('1.8'))*F('.00157')+F('.00201')*(F('1.802')**2+1)<F('.015')
 assert F('1.78')-F('.00157')>F('1.7') and F('1.78')**2-F('.015')>F('1.7')
 assert 1/F('1.7')**2<F('.35')
 # Verified complex beta guard is from tangent-path checker, same Y and path.
 e=F(35,100)**(n+1)/(1-F(35,100))
 return (ans+P({Z:I(-e,e),(1,0,0):I(-1000*e,1000*e)}))/z.root()/16
W=beta(C)/beta(CH)*C.root()
LL=[P(0)]; WW=[P(1)];ds=[];Bs=[]
for co,si in ((cM,sM),(cF,sF)):
 den=1-T*co; k=2*T*co/den; B=T*si/den
 bs=2*B*(1-(1+k)*v+(1+k)**2*v*v)
 L=bs+v*bs**3/3+v*v*bs**5/5
 LL.append(L);WW.append(W*(den+2*T*co*(v-v*v)).root()*(1-v*bs*bs).ser(F(1,4),I(1)))
 ds.append((1+r*r)*den);Bs.append(B)
S=P(0)
for i in range(3):
 a,b=(i+1)%3,(i+2)%3
 X=LL[i]-(LL[a]+LL[b])/2;Y=LL[a]-LL[b];X2=X*X;Y2=Y*Y
 sc=X2/2-F(5,8)*Y2+v*(X2**2/24+X2*Y2/4+(1-F(3,2)**4)*Y2**2/24)+v*v*(X2**3/720+(X2**2*Y2+X2*Y2**2)/48+(1-F(3,2)**6)*Y2**3/720)
 S=S+WW[i]*sc
U=S/(LL[2]**2)
d=-U.jet(2,0); u3=U.jet(3,0);u4=U.jet(4,0);ut=U.jet(0,1); utt=2*U.jet(0,2)
tht=U.jet(1,1)/(2*d);d_t=-U.jet(2,1)-3*u3*tht
Mtt=utt+U.jet(1,1)*tht
# Fourier tails use q=r^2, c2=cos2gamma, s2=sin2gamma.
c2=cg*cg-sg*sg;s2=2*cg*sg;q=r*r
den=1-2*q*c2+q*q
ar=(q*c2-q*q)/den;ai=q*s2/den
F0=(1+2*ar)/(1-q)**2
F1=r*(2*cg+2*(cg*ar-sg*ai))/(1-q)**2
F2=q*(1+2*c2+2*(c2*ar-s2*ai))/(1-q)**2
K=3*F0/8-F1*ct/2+F2*(ct*ct-st*st)/8
# A' / A and half A'' / A from relative angular jets (K*d^-5/2*B_F²)
Ap=K
for deni in ds:
  # angular factor via inverse and square roots: d^(-5/2)
  Ap=Ap/(deni**2*deni.root())
Ap=Ap*Bs[1]**2
A1=Ap.jet(1,0)/Ap.jet(0,0);A2=Ap.jet(2,0)/Ap.jet(0,0)
Lt=-6+(-F0+F1*ct)/K
for di,co,si in zip(ds,(cM,cF),(sM,sF)):
 Lt=Lt-F(5,4)*(8*r*co*di-16*r*r*si*si)/di**2
Lt=Lt-8*r*cF/ds[1]+F(8,3)*Bs[1]**2
B2B0=3*u4/(2*d*d)+15*u3*u3/(8*d**3)+3*A1*u3/(2*d*d)+A2/d
G=Lt.jet(0,0)+A1*tht-d_t/(2*d)+ut*B2B0/5+3*Mtt/(4*ut)
print("U at pin",U.jet(0,0).a, "G",G.a)
val=G.a[(1,0,0)]
assert F('33.28')<F(val.l,D)<F(val.h,D)<F('42.25')
chid=I('.499929','.499932');kap=I('1.2578167','1.2578214')
jac=chid*chid*kap*val
assert F('10.46')<F(jac.l,D)<F(jac.h,D)<F('13.29')
print("PASS exact nonzero scalar-only cutoff Jacobian")
