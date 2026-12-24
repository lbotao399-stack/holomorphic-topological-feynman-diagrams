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


class P:pass
class V:
 def __init__(s,a,b=0,c=0,e=0,q=0):
  if isinstance(a,V):s.a,s.b,s.c,s.e,s.q=a.a,a.b,a.c,a.e,a.q;return
  s.a,s.b,s.c,s.e,s.q=I(a),I(b),I(c),I(e),I(q)
 def __add__(s,t):t=V(t);return V(s.a+t.a,s.b+t.b,s.c+t.c,s.e+t.e,s.q+t.q)
 __radd__=__add__
 def __neg__(s):return V(-s.a,-s.b,-s.c,-s.e,-s.q)
 def __sub__(s,t):return s+-V(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  t=V(t)
  return V(s.a*t.a,s.a*t.b+s.b*t.a,s.a*t.c+s.c*t.a,s.a*t.e+s.e*t.a,s.a*t.q+s.q*t.a+s.e*t.e)
 __rmul__=__mul__
 def root(s):
  a=s.a.root();iv=1/(2*a);e=s.e*iv
  return V(a,s.b*iv,s.c*iv,e,(s.q-e*e)*iv)
 def __truediv__(s,t):
  t=V(t);iv=t.a.rec();a=s.a*iv;e=(s.e-a*t.e)*iv
  return V(a,(s.b-a*t.b)*iv,(s.c-a*t.c)*iv,e,(s.q-a*t.q-e*t.e)*iv)
 def __rtruediv__(s,t):return V(t)/s
 def __pow__(s,n):
  t=V(1)
  for i in range(n):t=t*s
  return t
 def __repr__(s):return str((s.a,s.b,s.c,s.e,s.q))
r=V(I('.53157283004977716','.53157283004977719'),1,0)
rr=[r+V(0,e=1),r-V(0,e=1)]
TT=[2*x/(1+x*x) for x in rr]
C=[(1+x*x)/(1-x*x) for x in rr]
SS=[2*x/(1-x*x) for x in rr]
R2=I(F(1,2)).root()
cg,sg=V(R2,0,-R2),V(R2,0,R2)
c2=cg*cg-sg*sg;s2=2*cg*sg
H=C[0]*C[1]-SS[0]*SS[1]*c2
assert F('.5315728301')+F('.001')<F('.535')
assert 4*F('.535')/(1-F('.535')**2)**2<5
assert 2*(1+F('.535')**2)/(1-F('.535')**2)**2<6
assert F('.002')/(1-F('.002')**2)<F('.003')
assert F('1.78')<(1+F('.5315728300')**2)/(1-F('.5315728300')**2)
assert (1+F('.5315728301')**2)/(1-F('.5315728301')**2)+F('.005')<F('1.82')
assert 2*F('.5315728301')/(1-F('.5315728301')**2)+F('.006')<F('1.6')
assert F('1.78')-F('.005')>F('1.7')
assert F('1.78')**2-2*F('1.82')*F('.005')-F('1.6')**2*F('.003')>F('1.7')
assert 1/F('1.7')**2<F('.35')
def beta(C):
 z=C-(C*C-1).root(); mm=z*z
 out=V(1);u=F(1);A=F(1);m0=V(1);n=32
 for i in range(1,n+1):
  u*=F(2*i-3,2*i);A*=F(2*i+1,2*i+4);m0=m0*mm
  out=out+m0*(u*A)
 E=F('.35')**(n+1)/(1-F('.35'))
 return (out+V(I(-E,E),I(-1000*E,1000*E),I(-1000*E,1000*E),I(-1000*E,1000*E),I(-10**6*E,10**6*E)))/z.root()/16
k=[beta(C[1-i])/beta(H)*C[i].root() for i in range(2)]
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return a[0],-a[1]
ra,rb=rr
q=ra*rb; den=1-2*q*c2+q*q; b=(q*c2-q*q)/den,q*s2/den
ee=((V(1),V(0)),(cg,sg),(c2,s2))
Fnn=[]
for n in range(3):
 zr,zi=V(0),V(0)
 for j in range(n+1):
  p=n-2*j; a=ee[p] if p>=0 else cj(ee[-p])
  w=ra**j*rb**(n-j)
  zr=zr+w*a[0];zi=zi+w*a[1]
 a=cm(ee[n],b);wr=rb**n;wl=ra**n
 den0=(1-ra*ra)*(1-rb*rb)
 Fnn.append(((zr+(wr+wl)*a[0])/den0,(zi+(wr-wl)*a[1])/den0))
def cc(a):return (a+1/a)/2

pden=(1+ra*ra)**2*(1+rb*rb)**2
def fn(c0,s0,z,d):
 c,s=V(c0),V(s0);z,d=V(z),V(d)
 ep=1
 tri=[(c*cg+s*sg,s*cg-c*sg),(c*cg-s*sg,s*cg+c*sg)]
 DD=[1-T*z*co for T,(co,si) in zip(TT,tri)]
 Bs=[T*si/v for T,(co,si),v in zip(TT,tri,DD)]
 if ep==0:
  ls=[V(0)]+Bs;Ds=[V(1),V(1)]
  Ws=[V(1)]+[kk*v.root() for kk,v in zip(k,DD)]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   X=ls[i]-(ls[j]+ls[l])/2;Y=ls[j]-ls[l]
   terms.append(X*X/2-5*Y*Y/8)
 else:
  bs=[d*v for v in Bs];Ds=[1-u*u for u in bs]
  pp=[V(1)]+[(1+u).root()/v.root().root() for u,v in zip(bs,Ds)]
  Ws=[V(1)]+[kk*v.root()*w.root().root() for kk,v,w in zip(k,DD,Ds)]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   zz=pp[j]/pp[l]
   terms.append(cc(pp[i]**2/(pp[j]*pp[l]))*cc(zz**2)-cc(zz**3))
 P=pden*(DD[0]*DD[1])**2*Ds[0]*Ds[1]
 K=Fnn[0][0]*(1+2*z*z)/8-cm(Fnn[1],(c,s))[0]*z/2+cm(Fnn[2],(c*c-s*s,2*c*s))[0]/8
 return K*sum(w*q for w,q in zip(Ws,terms))/(P*P.root().root())

# Rational Legendre polynomial and exact bracket of every order-24 root.
def padd(a,b):
 return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def pscale(a,w):return [x*w for x in a]
def peval(p,x):
 y=0
 for a in p[::-1]:y=y*x+a
 return y
n=24;pp=[F(1)];pn=[F(0),F(1)]
for j in range(1,n):
 pp,pn=pn,padd(pscale([F(0)]+pn,F(2*j+1,j+1)),pscale(pp,F(-j,j+1)))
dpn=[j*pn[j] for j in range(1,len(pn))]
nodes=[]
for j in range(1024):
 l,r0=F(j-512,512),F(j+1-512,512)
 vl,vr=peval(pn,l),peval(pn,r0)
 if vl*vr>=0:continue
 for i in range(88):
  m=(l+r0)/2;vm=peval(pn,m)
  if vl*vm>0:l,vl=m,vm
  else:r0,vr=m,vm
 x=I(l,r0);p0=peval(dpn,x)
 # normalized Gauss weights (sum=1), not the standard weights of sum=2.
 w=1/((1-x*x)*p0*p0)
 nodes.append((x,w))
assert len(nodes)==24
# Dyadic roots of unity (normalized angular average).
NA=192
co=I(F(1,2))
for i in range(5):co=((1+co)/2).root()
si=(1-co*co).root()
c,s=I(1),I(0);angles=[]
for j in range(NA):
 angles.append((c,s));c,s=c*co-s*si,s*co+c*si
# Analytic error: angular strip 1/3 at real tau, 1024-style exact argument with smaller N;
# the radial disk of radius .025 uses real theta only. Each bound includes shape Cauchy jets.
EA=2*F(10)**23/((F(8,3)**76)-1)
ET=2*F(10)**25*F(1,5)**48/F(4,5)
erA=I(-EA,EA);erT=I(-ET,ET)
ZA=V(erA,erA,erA,erA,erA); ZT=V(erT,erT,erT,erT,erT)

levels=list(map(F,('.005','.075','.19','.42','.70')))
Z=[]
for l,u0 in zip(levels,levels[1:]):
 m=1
 while any((u0-l)/(2*m)>max(F('.05'),min(F('.20'),F('.8')*(l+(u0-l)*F(2*j+1,2*m))))/5 for j in range(m)):m+=1
 Qtotal=V(0)
 for ip in range(m):
  ll=l+(u0-l)*ip/m; hh=l+(u0-l)*(ip+1)/m
  a0=(ll+hh)/2;h=(hh-ll)/2
  R=max(F('.05'),min(F('.20'),F('.8')*a0))
  assert h/R<=F(1,5)
  if R<=a0: assert R*R/(4*a0)<=F(1,20)
  else: assert R==F('.05')
  M=V(0)
  for x,w in nodes:
   tau=a0+h*x;z=(1-tau)/(1+tau);d=2*tau.root()/(1+tau)
   W=V(0)
   for ja,(C0,S0) in enumerate(angles if l<F('.42') else angles[:NA//2+1]):
    Vj=fn(C0,S0,z,d)
    if l>=F('.42'):
     Vj=V(Vj.a,Vj.b,Vj.c,0,Vj.q)*(1 if ja in (0,NA//2) else 2)
    W=W+Vj
   M=M+(W/NA+ZA)*V(tau/((1+tau)*(1+tau)*(1+tau)*(1+tau))*w)
  Qtotal=Qtotal+M+ZT
 Z.append((Qtotal/m)/((u0*u0+u0*l+l*l)/3))
 print("pair",l,u0,"panels",m,Z[-1],flush=True)
Z1=[(z.b/z.a,z.c/z.a,z.q/z.a) for z in Z]
a,b,c=[x-y for x,y in zip(Z1[3],Z1[0])]
d,e,f=[x-y for x,y in zip(Z1[2],Z1[0])]
g,h,i=[x-y for x,y in zip(Z1[1],Z1[0])]
D3=a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
print("rows",a,b,c,d,e,f,g,h,i,"det",D3)

Mat=[[a,b,c],[d,e,f],[g,h,i]]
for j in range(3):
 out=F(0);out_raw=F(0)
 for i in range(3):
  ia,ib=[m for m in range(3) if m!=i];ja,jb=[m for m in range(3) if m!=j]
  x=Mat[ia][ja]*Mat[ib][jb]-Mat[ia][jb]*Mat[ib][ja]
  out+=max(abs(F(x.l,D)),abs(F(x.h,D)))
 print("log inverse row upper",j,float(out/F(D3.l,D)),flush=True)

def raw_row_enclosure(Z,levels):
 aa=[p[0]*(u**3-l**3)/3 for p,l,u in zip(Z,levels,levels[1:])]
 gradients=[[v/z[0] for v in z[1:]] for z in Z]
 order=[3,2,1]
 M=[[gradients[i][j]-gradients[0][j] for j in range(3)] for i in order]
 def c(i,j):
  a,b=[k for k in range(3) if k!=i];x,y=[k for k in range(3) if k!=j]
  return (-1)**(i+j)*(M[a][x]*M[b][y]-M[a][y]*M[b][x])
 det=sum(M[0][j]*c(0,j) for j in range(3))
 inv=[[c(j,i)/det for j in range(3)] for i in range(3)]
 def E(k): return [(int(j==k)-int(j==k+1))/aa[k] for j in range(5)]
 base=E(0); W=[[a-b for a,b in zip(E(i),base)] for i in order]
 result=[]
 for i in range(3):
  co=[sum(inv[i][k]*W[k][j] for k in range(3)) for j in range(5)]
  low,high=F(0),F(0)
  for b in co:
   l,h=F(b.l,D),F(b.h,D)
   low+=0 if l*h<0 else min(abs(l),abs(h))
   high+=max(abs(l),abs(h))
  result.append((low,high))
 return det,result
Zold=[
 [I('-12.72435','-12.72421'),I('-145.72792','-145.72778'),I('49.60019','49.60033'),I('-642.62953','-642.62938')],
 [I('-10.98663','-10.98660'),I('-129.12816','-129.12813'),I('40.72374','40.72377'),I('-439.36801','-439.36797')],
 [I('-8.74097','-8.74096'),I('-109.07805','-109.07804'),I('28.05727','28.05729'),I('-262.40840','-262.40838')],
 [I('-5.51616','-5.51615'),I('-75.38000','-75.37999'),I('10.64428','10.64430'),I('-121.00189','-121.00187')]]
Dold,Rold=raw_row_enclosure(Zold,list(map(F,('.005','.015','.035','.065','.125'))))
print(Dold,[[float(a),float(b)] for a,b in Rold])

Znew=[[z.a,z.b,z.c,z.q] for z in Z]
Dnew,Rnew=raw_row_enclosure(Znew,levels)
assert F('44.353')<F(Dnew.l,D)<F(Dnew.h,D)<F('44.358')
for j,lo,hi,oldlo,ratio in zip(range(3),('1424.90','342.56','485.14'),('1425.53','342.88','485.34'),(751199,527251,26842),(526,1537,55)):
 assert F(lo)<Rnew[j][0]<=Rnew[j][1]<F(hi)
 assert Rold[j][0]>oldlo and Rold[j][0]>ratio*Rnew[j][1]
for z,l,u0 in zip(Z,levels,levels[1:]):
 assert -F(z.a.h,D)*(u0**3-l**3)/3>F('.00119')
print("PASS well-conditioned exact dimension-minimal five signed cap design")
