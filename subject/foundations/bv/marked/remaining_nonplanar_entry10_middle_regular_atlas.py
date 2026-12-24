import sys,time,math,functools,json
from collections import defaultdict
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
S,zu,zv,zp,bu,bv,bp,tu,tv,tp,a,b,P,c,d,Q=ring('zu,zv,zp,bu,bv,bp,tu,tv,tp,a,b,P,c,d,Q',QQ)
def star(z,bz,t,A,B,R):
 l=(t,-2*bz);p=(tp,-2*bp);K=-2*bp*t+2*tp*bz
 LB=(-2*bp,0);Le=(0,-4);Be=4*tp
 E=[LB[i]*A**2*B**2*R-K*((l[i]-p[i])*A**2*(B+R)+l[i]*B**2*(A+R)) for i in range(2)]
 F=[K*(-A*(l[i]-p[i])*(z+A*zp)+B*l[i]*(zp*R-z-A*zp))+A*B*R*(Le[i]*K+Be*(l[i]+A*p[i]-R*l[i])) for i in range(2)]
 return l,E,F
lu,Eu,Fu=star(zu,bu,tu,a,b,P);lv,Ev,Fv=star(zv,bv,tv,c,d,Q)
det=lambda l,r:l[0]*r[1]-l[1]*r[0]
U=det(Fu,Eu)
V=-((zv+c*zp)*det(Ev,lv)+c*d*det(Fv,lv))
# U denominator a^5 b^5 P^5, V denominator c^6 d^3 Q^3.
raw=U*V*zu*zp*(zu+zv)*(tu-tv)
print('raw terms',len(raw),flush=True)
H,aa,cc,p0,G,H0,W0,R,AA,BB,PP,CC,DD,QQ0=ring('aa,cc,p0,g,h,w,R,A,B,P,C,D,Q',QQ)
# Dot variables for vectors u,v,p: p0=u·v, G=u·p, H0=v·p, W0=u·(v×p).
dot=[[aa,p0,G],[p0,cc,H0],[G,H0,H.one]]
cross=[(0,1),(0,2),(1,2)]
def sgn(a,b,c):
 if len({a,b,c})<3:return 0
 return (-1)**((a>b)+(b>c)+(a>c))
gram=[[H.zero for i in range(6)] for j in range(6)]
for i in range(3):
 for j in range(3):gram[i][j]=dot[i][j]
 for j,(k,l) in enumerate(cross):
  gram[i][j+3]=gram[j+3][i]=sgn(i,k,l)*W0
for i,(a1,b1) in enumerate(cross):
 for j,(c1,d1) in enumerate(cross):gram[i+3][j+3]=dot[a1][c1]*dot[b1][d1]-dot[a1][d1]*dot[b1][c1]
@functools.cache
def wick(ex):
 total=sum(ex)
 if total==0:return H.one
 if total%2:return H.zero
 i=next(k for k in range(6) if ex[k]);s=list(ex);s[i]-=1
 r=H.zero
 for j,c1 in enumerate(s):
  if c1 and gram[i][j]:
   s[j]-=1;r+=c1*gram[i][j]*wick(tuple(s));s[j]+=1
 return r/QQ(total+1)
K,k0,k1,k2,l0,l1,l2=ring('k0,k1,k2,l0,l1,l2',QQ)
# Even real orientation average under reflection. Encode imaginary coefficient by two polynomials.
@functools.cache
def av(m):
 left=[i for i in range(3) for j in range(m[i])]
 right=[i for i in range(3) for j in range(m[i+3])]
 assert len(left)==len(right)
 o={(m[6],m[7],m[8],0,0,0):H.one}
 for i,j in zip(left,right):
  nex=defaultdict(lambda:H.zero)
  for e,val in o.items():
   nex[e]+=val*dot[i][j]
   ee=list(e);ee[i]+=1;ee[j]+=1;nex[tuple(ee)]-=val
   if i!=j:
    l=cross.index(tuple(sorted((i,j))))
    ee=list(e);ee[l+3]+=1;nex[tuple(ee)]+=val*(1 if i<j else -1)
  # Must keep the power of imaginary by the total cross exponents. At each multiplication, cross terms contribute one i.
  o=nex
 out=sum((c1*(-1)**(sum(e[3:])//2)*wick(e) for e,c1 in o.items() if sum(e[3:])%2==0),H.zero)
 W2=aa*cc+2*p0*G*H0-aa*H0**2-cc*G**2-p0**2
 return sum((H.term_new(k[:5]+(0,)+k[6:],c1)*W2**(k[5]//2)
             for k,c1 in out.items() if k[5]%2==0),H.zero)
out=H.zero;start=time.time()
for m,v in raw.items():
 out+=v*av(m[:9])*H.term_new((0,)*7+m[9:],QQ(1))
print('contracted',len(out),'shape-degree',max(m[2] for m in out),time.time()-start,flush=True)

import numpy as np
from fractions import Fraction as F
def down(x):return np.nextafter(x,-np.inf)
def upward(x):return np.nextafter(x,np.inf)
class V:
 __slots__=('a','b')
 def __init__(self,a,b=None):
  if isinstance(a,V):self.a,self.b=a.a,a.b;return
  self.a=np.asarray(a,dtype=np.float64);self.b=np.asarray(a if b is None else b,dtype=np.float64)
 def __add__(x,y):
  y=V(y);return V(down(x.a+y.a),upward(x.b+y.b))
 __radd__=__add__
 def __neg__(x):return V(-x.b,-x.a)
 def __sub__(x,y):return x+-V(y)
 def __rsub__(x,y):return V(y)+-x
 def __mul__(x,y):
  y=V(y);aa=x.a*y.a;bb=x.a*y.b;cc=x.b*y.a;dd=x.b*y.b
  return V(down(np.minimum(np.minimum(aa,bb),np.minimum(cc,dd))),upward(np.maximum(np.maximum(aa,bb),np.maximum(cc,dd))))
 __rmul__=__mul__
 def __truediv__(x,y):
  y=V(y);assert np.all(y.a>0)
  return x*V(down(1/y.b),upward(1/y.a))
 def __pow__(x,n):
  if n==0:return V(1)
  if n%2:return x*(x**(n-1))
  lo=np.where((x.a<=0)&(x.b>=0),0,np.minimum(x.a*x.a,x.b*x.b))
  hi=np.maximum(x.a*x.a,x.b*x.b)
  return V(np.maximum(0,down(lo)),upward(hi))**(n//2)
 def sqrt(x):
  assert np.all(x.a>=0)
  return V(np.maximum(0,down(np.sqrt(x.a))),upward(np.sqrt(x.b)))
 def center(x):
  m=(x.a+x.b)/2
  return m,upward(np.maximum(m-x.a,x.b-m))
 def __repr__(x):return repr((x.a,x.b))
def exact(x):
 assert isinstance(x,F)
 f=float(x)
 return V(down(f),upward(f))
D=defaultdict(lambda:defaultdict(lambda:QQ(0)))
for e,c in out.items():
 a2,c2,q,s,t,_,_,a,b,P,c0,d,Q=e
 D[q][((2*a2+a,b,P,s),(2*c2+c0,d,Q,t))]+=c
UU=sorted(set(i for table in D.values() for i,j in table));VV=sorted(set(j for table in D.values() for i,j in table))
uI={e:i for i,e in enumerate(UU)};vI={e:i for i,e in enumerate(VV)}
W=np.zeros((6,len(UU),len(VV)));Wr=W.copy()
for q,table in D.items():
 for (u,v),c in table.items():
  f=float(F(int(c.numerator),int(c.denominator)));i=uI[u];j=vI[v]
  W[q,i,j]=f;Wr[q,i,j]=np.maximum(f-down(f),upward(f)-f)
# Conservative binary64 dot error: each dot uses at most 203 products/adds.
# For finite normal magnitudes here, standard gamma_{2*203} < 2^-40.
# Add 2^-40 relative upper safety for nonnegative dot/radius sums themselves.
g=2.0**-40; tiny=2.0**-900
def bound(z):return upward(z*(1+g)+tiny)
def basis(X,axes):
 pw=[[V(1)] for _ in X]
 for j in range(len(X)):
  for k in range(max(e[j] for e in axes)):pw[j].append(pw[j][-1]*X[j])
 cols=[math.prod(pw[j][k] for j,k in enumerate(e) if k) for e in axes]
 return V(np.stack([V(x).a+np.zeros_like(X[0].a) for x in cols]),np.stack([V(x).b+np.zeros_like(X[0].a) for x in cols]))
def coeff(u,v,k):
 a,ar=u.center();b,br=v.center();w=W[k];wr=Wr[k]
 c=w@b
 cr=bound(np.abs(w)@br+wr@(np.abs(b)+br)+g*(np.abs(w)@np.abs(b)))
 d=np.sum(a*c,axis=0)
 dr=bound(np.sum(np.abs(a)*cr+ar*(np.abs(c)+cr)+g*np.abs(a)*np.abs(c),axis=0))
 return V(down(d-dr),upward(d+dr))
K=40
cb=[V(1)]
for i in range(1,K+6):cb.append(cb[-1]*exact(F(2*i-1,2*i)))
def moments(m):
 mp=[V(1)]
 assert np.all(m.a>=0) and np.all(m.b<1)
 for j in range(K+1):mp.append(mp[-1]*m)
 err=mp[K+1]/(1-V(m.b))
 return [sum((cb[i]*cb[i+j]*mp[i] for i in range(K+1)),V(0))+V(0,err.b) for j in range(6)]
def coordinates(x,y,h):
 xi=(1+x*x)/(1-x*x);eta=h*((1-y*y)/(1+y*y))
 A=(xi+eta)/2;B=(xi-eta)/2;P=1+xi
 r=2*x*y/((1-x*x)*(1+y*y));s=(1+xi*eta)/2
 jac=A*B/2*4*x/(1-x*x)**2*4*y/(1+y*y)**2
 return A,B,P,r,s,jac
def density(x,y,z,w):
 a,b,P,r,s,J=coordinates(x,y,1);c,d,Q,q,t,L=coordinates(z,w,-1)
 u=basis((a,b,P,s),UU);v=basis((c,d,Q,t),VV)
 cs=[coeff(u,v,k) for k in range(6)]
 B=r*q;D=(r-q)**2+(s-t)**2+4*B;m=4*B/D
 q0=s*t-B;qq=2*B
 Num=[sum((cs[k]*math.comb(k,j)*(q0**(k-j))*qq**j for k in range(j,6)),V(0)) for j in range(6)]
 f=sum((a*b for a,b in zip(Num,moments(m))),V(0))/D.sqrt()
 return f*J*L/(128*a**5*b**5*P**5*c**6*d**3*Q**3)
def gauss(N):
 def LP(n):return [F(math.comb(n,j)*math.comb(2*j,n),2**n)*(-1)**(n-j) if 2*j>=n else F(0) for j in range(n+1)]
 # Use standard exact Legendre recurrence instead.
 p=[F(1)];q=[F(0),F(1)]
 for k in range(1,N):
  z=[F(0)]*(k+2)
  for i,c in enumerate(q):z[i+1]+=F(2*k+1,k+1)*c
  for i,c in enumerate(p):z[i]-=F(k,k+1)*c
  p,q=q,z
 deriv=[(j+1)*q[j+1] for j in range(N)]
 def eval(c,x,z):
  for v in reversed(c):z=z*x+(exact(v) if isinstance(x,V) else v)
  return z
 r0,_=np.polynomial.legendre.leggauss(N)
 ret=[]
 for r in r0:
  a=F(float(r))-F(1,2**45);b=F(float(r))+F(1,2**45)
  assert eval(q,a,F(0))*eval(q,b,F(0))<0
  iv=V(down(float(a)),upward(float(b)))
  w=1/((1-iv**2)*(eval(deriv,iv,V(0))**2)) if False else V(1)/((1-iv**2)*(eval(deriv,iv,V(0))**2))
  ret.append((iv,w))
 assert all(ret[i][0].b<ret[i+1][0].a for i in range(N-1))
 return ret
def run(N,hd):
 t0=time.time();GW=gauss(N)
 CC=list(map(F,['23/64','21/32','19/64','47/64']));h=F(1,hd)
 aa,bb,wwa,wwb=[],[],[],[]
 Gs=[(exact(c)+exact(h)*x,w) for c in CC for x,w in GW]
 coords=[[Gs[i*N+j][0] for j in range(N)] for i in range(4)]
 ids=np.indices((N,)*4).reshape(4,-1)
 A=B=0.
 for i in range(0,ids.shape[1],256):
  ix=ids[:,i:i+256]
  X=[V(np.asarray([coords[j][k].a for k in q]),np.asarray([coords[j][k].b for k in q])) for j,q in enumerate(ix)]
  Z=[V(np.asarray([GW[k][1].a for k in q]),np.asarray([GW[k][1].b for k in q])) for q in ix]
  result=density(*X)*math.prod(Z)
  for a,b in zip(result.a,result.b):A=down(A+a);B=upward(B+b)
 print('tensor quadrature point enclosure weighted mean',A,B,time.time()-t0,flush=True)
 return A,B
import math
from fractions import Fraction as F
class Disk:
 def __init__(self,c,r=0):
  if isinstance(c,Disk):self.c,self.r=c.c,c.r;return
  self.c,self.r=F(c),F(r)
 def __add__(a,b):
  b=Disk(b);return Disk(a.c+b.c,a.r+b.r)
 __radd__=__add__
 def __neg__(a):return Disk(-a.c,a.r)
 def __sub__(a,b):return a+-Disk(b)
 def __rsub__(a,b):return Disk(b)+-a
 def __mul__(a,b):
  b=Disk(b);return Disk(a.c*b.c,abs(a.c)*b.r+abs(b.c)*a.r+a.r*b.r)
 __rmul__=__mul__
 def __truediv__(a,b):
  b=Disk(b);assert b.lo()>0
  return a*Disk(1/b.c,b.r/(abs(b.c)*b.lo()))
 def __pow__(a,k):
  r=Disk(1)
  for i in range(k):r=r*a
  return r
 def lo(a):return abs(a.c)-a.r
 def hi(a):return abs(a.c)+a.r
 def __repr__(a):return str((float(a.c),float(a.r)))
CC=list(map(F,['23/64','21/32','19/64','47/64']))
def polar(x,y,h):
 xi=(1+x*x)/(1-x*x);eta=h*((1-y*y)/(1+y*y))
 a=(xi+eta)/2;b=(xi-eta)/2;P=1+xi
 rho=2*x*y/((1-x*x)*(1+y*y));s=(1+xi*eta)/2
 dx=4*x/(1-x*x)**2;dy=4*y/(1+y*y)**2
 J=a*b*dx*dy/2
 return a,b,P,rho,s,J
def star_bounds(Z):
 a,b,P,r,s,J=Z
 W=r.hi()+s.hi()
 Wp=r.hi()+(s-1).hi()
 Lw=3*W;Lwp=3*Wp
 B=5*W
 Pa=a.lo();Pb=b.lo();Pr=P.lo()
 W1=1/(Pa*Pr)+1/Pa**2;W2=1/(Pb*Pr)+1/Pb**2
 A=(2+B*(Lwp*W2+Lw*W1))/(Pa*Pb*Pr)
 h=(W+a.hi())/Pr
 Nn=B*(Lwp*h/(Pb*Pr)+Lw*(1+h)/(Pa*Pr))+4*B/Pr+4*((Lw+2*a.hi())/Pr+Lw)
 A1=h*A+Nn/(Pa*Pb*Pr)
 return A,A1,W
def major(rad,h):
 q=[]
 for i in range(4):
  rr=[rad if j==i else h for j in range(4)]
  X=[Disk(c,r) for c,r in zip(CC,rr)]
  u=polar(*X[:2],1);v=polar(*X[2:],-1)
  U0,U1,Lu=star_bounds(u);V0,V1,Lv=star_bounds(v)
  delta=sum((x.r for x in [u[3],u[4],v[3],v[4]]),F(0))
  aa,cc=u[0].c,v[0].c
  dd=(u[3].c-v[3].c)**2+(u[4].c-v[4].c)**2
  den=2**20
  upper=F(math.isqrt(dd.numerator*den**2//dd.denominator)+1,den)
  if dd<=delta**2:return None
  diff=dd-2*upper*delta-delta**2
  if diff<=0:print('invalid complex patch radius',rad,i,float(diff));return None
  # For tested patch check denominator >1/2; lower bound 1/2 yields integral majorant.
  inv=1
  while F(1,inv*inv)>diff: inv+=1
  M=2*U0*U1*2*V1*(3*Lv/v[0].lo()**3)*Lu*(Lu+Lv)*(Lu+Lv)*inv*u[5].hi()*v[5].hi()/128
  q.append(M)
 return q



N=int(sys.argv[1]);hd=int(sys.argv[2]);h=F(1,hd);rad=F(3,64)
a,b=run(N,hd)
maj=major(rad,h)
err=2*sum(maj)*(h/rad)**(2*N)/(1-h/rad)
bounds=(V(a,b)+V(-upward(float(err)),upward(float(err))))*exact((2*h)**4)
print('Cauchy mean bound',float(err),'actual regular box',bounds,flush=True)
assert bounds.b<0
