from fractions import Fraction as Q
q=Q
class I:
 def __init__(self,a,b=None): self.l=q(a);self.h=q(a if b is None else b)
 def __add__(self,b):
  if not isinstance(b,I): b=I(b)
  return I(self.l+b.l,self.h+b.h)
 __radd__=__add__
 def __neg__(self): return I(-self.h,-self.l)
 def __sub__(self,b): return self+-b if isinstance(b,I) else self+(-q(b))
 def __rsub__(self,b): return -self+b
 def __mul__(self,b):
  if not isinstance(b,I): b=I(b)
  a=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h]
  return I(min(a),max(a))
 __rmul__=__mul__
 def __truediv__(self,b):
  if not isinstance(b,I): b=I(b)
  assert b.l>0
  return self*I(1/b.h,1/b.l)
 def __rtruediv__(self,a): return I(a)/self
 def __pow__(self,n):
  v=I(1)
  for _ in range(n): v=v*self
  return v
from math import isqrt
D=1<<100
def sqrt(a):
 assert a.l>0
 rt=lambda x:isqrt(x.numerator*D*D//x.denominator)
 return I(Q(rt(a.l),D),Q(rt(a.h)+1,D))
Q=q; TT=I('.8288','.829'); kk=I('.95155','.953'); KT=I(0,'.5')
def calc(x,T=TT,k=kk):
 S=sqrt(1+x*x); Sx=x/S; Sxx=1/S**3
 D=S-T
 N=x*S+T*x*x
 s=N/D
 Nx=S+x*Sx+2*T*x; Nxx=2*Sx+x*Sxx+2*T
 sx=(Nx-s*Sx)/D
 sxx=(Nxx-2*sx*Sx-s*Sxx)/D
 sT=(x*x+s)/D
 A=1+T*x/S; B=1-T/S
 f=sqrt(A); m=sqrt(B)
 Ax=T/S**3; Bx=T*x/S**3
 Axx=-3*T*x/S**5;Bxx=T*(1-2*x*x)/S**5
 fx=Ax/(2*f); mx=Bx/(2*m)
 fxx=Axx/(2*f)-Ax*Ax/(4*f**3)
 mxx=Bxx/(2*m)-Bx*Bx/(4*m**3)
 fT=x/(2*S*f);mT=-1/(2*S*m)
 qF=(1-s-s*s)/2;qM=(s*s-s-1)/2
 qAp=(3-2*s)/2;qFp=(-1-2*s)/2;qMp=(-1+2*s)/2
 P=qAp+k*(f*qFp+m*qMp)
 dx=sx*P+k*(fx*qF+mx*qM)
 dxx=sx*sx*(-1-k*f+k*m)+sxx*P+2*k*sx*(fx*qFp+mx*qMp)+k*(fxx*qF+mxx*qM)
 dT=sT*P+KT*(f*qF+m*qM)+k*(fT*qF+mT*qM)
 return s,dx,dxx,dT,(-1+3*s-s*s)/2+k*(f*qF+m*qM)

def beta_ratio(r):
 C=(1+r*r)/(1-r*r); H=C*C
 er=(1+r)/(1-r)
 e=I(H)-sqrt(I(H*H-1))
 def j(m):
  S=I(1); u=Q(1); M=Q(1)
  for n in range(1,22):
   u*=Q(2*n-3,2*n); M*=Q(2*n+1,2*n+4)
   S=S+u*M*m**n
  return I(S.l-m.h**22/(1-m.h),S.h)
 return sqrt(e*er)*j(I(1/er**2))/j(e*e)
def k_for(r):
 C=(1+r*r)/(1-r*r)
 return beta_ratio(r)*sqrt(I(C))
u=Q('.041413'); x0=2*u/(1-u*u)

a=Q('.5315728300');b=Q('.5315728301')
t=lambda r:2*r/(1+r*r)
TR=I(t(a),t(b)); KR=I(k_for(a).l,k_for(b).h)
def TT0(r): return 2*r/(1+r*r)
def Tp(r): return 2*(1-r*r)/(1+r*r)**2
rlo=Q('.5315');rhi=Q('.5316')
assert TT.l<TT0(rlo)<TT0(rhi)<TT.h
assert Q('.87')<Tp(rhi)<Tp(rlo)<Q('.873')
u0=Q('.063');s0=Q('1.0019');u1=Q('.106');s1=Q('1.0057')
assert s0*s0<1+u0*u0 and 1+u1*u1<s1*s1
assert u0*(s0+TT.h*u0)/(s0-TT.h)<Q('.39')
assert u1*(s1+TT.l*u1)/(s1-TT.l)>Q('.65')
assert calc(I('.063','.106'))[2].h<-56
assert calc(I('.080'))[1].l>Q('.19')
assert calc(I('.086'))[1].h<-Q('.20')
s,_,_,dt,_=calc(I('.080','.086'))
assert Q('.39')<s.l<s.h<Q('.65')
assert Q('.443')<dt.l<dt.h<Q('.900')
assert Q('.443')*Q('.87')>Q('.38')
for t,direction in [('.08296838',1),('.08296840',-1)]:
 _,dp,_,_,_=calc(I(t),TR,KR)
 assert dp.l>0 if direction==1 else dp.h<0
for r,direction in [(a,-1),(b,1)]:
 _,dx,_,_,U=calc(I(x0),I(TT0(r)),k_for(r))
 if direction==-1:
  assert U.h+max(abs(dx.l),abs(dx.h))**2/112 < -Q('2.97e-11')
 else:
  assert U.l>Q('2.98e-11')

def U_y(T,k,x):
 S=sqrt(1+x**2);s=x*(S+T*x)/(S-T)
 A=1+T*x/S;B=1-T/S; f=sqrt(A);m=sqrt(B)
 alpha=1/(1+x)-2*x/(s+x*x)
 E=1/(s-x)-x/(1+x*x)+2*x/(s+x*x)
 xy=S*S*A*A/(2*T*T*E)
 fy=f*(alpha*xy/2-Q(1,4));my=m*((alpha+1/x)*xy/2-s*s/4)
 sy=s*(s*s-1)/3
 qF=(1-s-s*s)/2;qM=(s*s-s-1)/2
 qAp=(3-2*s)/2;qFp=(-1-2*s)/2;qMp=(-1+2*s)/2
 P=qAp+k*(f*qFp+m*qMp)
 def poly(a):
  p=I(0)
  for z in reversed(a):p=p*s+z
  return p/48
 return sy*P+poly([-5,33,-54,33,-5])+k*(f*poly([2,-4,15,-13,-5])+m*poly([-5,-13,15,-4,2])+fy*qF+my*qM)
xr=I('.08296838','.08296840')
v=U_y(TR,KR,xr)
_,p,_,dt,_=calc(xr,TR,KR)
assert -Q('.5021')<v.l<v.h<-Q('.5020')
assert Q('.6465')<dt.l<dt.h<Q('.7174')
Z=sqrt(1+xr*xr); A=1+TR*xr/Z
BF=TR/(Z*A)
assert Q('.773')<BF.l<BF.h<Q('.774')
assert Q('.6465')*Q('.87')/Q('.5021')>Q('1.11')
assert Q('.7174')*Q('.873')/Q('.5020')<Q('1.25')
assert Q('1.11')/(4*Q('.774')**2)>Q('.46')
assert Q('1.25')/(4*Q('.773')**2)<Q('.53')
print("PASS exact generic angular curvature, first onset bracket, and transverse opening")

rr=I('.5315728300','.5315728301')
cr=(1+rr*rr)/(1-rr*rr)
er=(1+rr)/(1-rr)
he=cr*cr-sqrt(cr**4-1)
mR=1/(er**2);mH=he**2
def jd(m):
 S=I(1); D=I(0);u=Q(1);M=Q(1);nmax=21
 for n in range(1,nmax+1):
  u*=Q(2*n-3,2*n); M*=Q(2*n+1,2*n+4)
  S=S+u*M*m**n; D=D+n*u*M*m**(n-1)
 tail=(m.h**nmax)*(nmax+1-nmax*m.h)/(1-m.h)**2
 return I(S.l-m.h**(nmax+1)/(1-m.h),S.h),I(D.l-tail,D.h)
JR,DR=jd(mR);JH,DH=jd(mH)
Hp=2*cr/sqrt(cr*cr+1)
kt=sqrt(he*er*cr)*JR/JH
logR=(1-Hp+TR)/2-2*mR*DR/JR+2*Hp*mH*DH/JH
ktd=kt*logR/(1-TR*TR)
KT=ktd
_,_,_,aT,_=calc(xr,TR,KR)
aR=aT*2*(1-rr*rr)/(1+rr*rr)**2
betaH=JH/(16*sqrt(he))
Cmark=betaH*sqrt(BF)
for name,arg in [('kT',KT),('aR',aR),('betaH',betaH),('Cmark',Cmark),('uy',v),('Uxx',calc(xr,TR,KR)[2])]:
 print(name,float(arg.l),float(arg.h))

alo,ahi=Q('.60007860'),Q('.60007965')
blo,bhi=Q('.50208179'),Q('.50208250')
clo,chi=Q('.136293267'),Q('.136293271')
zlo,zhi=Q('.773093364'),Q('.773093378')
assert alo<aR.l<aR.h<ahi
assert blo<(-v).l<(-v).h<bhi
assert clo<Cmark.l<Cmark.h<chi
assert zlo<BF.l<BF.h<zhi
CX=-calc(xr,TR,KR)[2]
assert Q('69.110897')<CX.l<CX.h<Q('69.110908')
ypL=3*alo/(7*bhi); ypH=3*ahi/(7*blo)
assert Q('.51221968')<ypL<ypH<Q('.51222133')
assert Q('.21425568')<ypL/(4*zhi*zhi) and ypH/(4*zlo*zlo)<Q('.21425640')
assert Q('.02829675')**4<(clo*4*alo/7)**4*ypL**3
assert (chi*4*ahi/7)**4*ypH**3<Q('.02829689')**4
assert Q('.17930037')<alo*alo/(4*bhi)<ahi*ahi/(4*blo)<Q('.17930127')
assert Q('.1317788')**2<2*alo/Q('69.110908')
assert 2*ahi/Q('69.110897')<Q('.1317791')**2
print('PASS rigorous positive peak coefficients and angular width')

def atan_rat(x):
 z=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(50))
 return I(z,z+x**101/101)
pi=16*atan_rat(Q(1,5))-4*atan_rat(Q(1,239))
S=sqrt(1+xr*xr); u=1/S;p=xr/S
denM=1+rr*rr-2*rr*u;denF=1+rr*rr+2*rr*p
F0=1/(1-rr*rr)+rr*rr/(1+rr**4)
F1=rr/sqrt(I(2))*(1/(1-rr*rr)+(1+rr*rr)/(1+rr**4))
F2=rr*rr/(1+rr**4)
K=3*F0/8-F1*(u-p)/(2*sqrt(I(2)))-F2*p*u/4
P=denM*denF
pref=(1-rr*rr)**7*betaH*BF*BF*K/(16*pi*(1+xr*xr)*P**2*sqrt(P))
bv=4*(-v)*BF*BF
J=32*aR**4*sqrt(aR)/(945*sqrt(CX/2)*bv**3)
chart=pref*J
for key,arg in [('K',K),('P',P),('pref',pref),('J',J),('chart',chart),('total',4*chart)]:
 print(key,float(arg.l),float(arg.h))
assert Q('3.50060e-7')<chart.l<chart.h<Q('3.50065e-7')
assert Q('1.40024e-6')<(4*chart).l<(4*chart).h<Q('1.40026e-6')
print('PASS actual prephase positive Haar lobe coefficient')

d=CX/2
j0=2*pref*aR*sqrt(aR)/(3*sqrt(d))
j1=-pref*bv*sqrt(aR/d)
assert Q('5.5157e-5')<j0.l<j0.h<Q('5.5159e-5')
assert -Q('1.6550e-4')<j1.l<j1.h<-Q('1.6549e-4')
assert 2*Q(2,3)/Q(32,945)==Q(315,8)
assert -2/Q(32,945)==-Q(945,16)
print("PASS exact physical boundary tail coefficients", (float(j0.l),float(j0.h)), (float(j1.l),float(j1.h)))
