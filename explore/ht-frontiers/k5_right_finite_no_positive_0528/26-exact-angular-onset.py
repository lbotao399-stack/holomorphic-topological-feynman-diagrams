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
