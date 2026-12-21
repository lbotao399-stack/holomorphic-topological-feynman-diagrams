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

N=int(sys.argv[1]);mode=sys.argv[3]
G0,x0=ring('x',QQ);L=[G0.one,x0]
for k in range(1,N):L.append(((2*k+1)*x0*L[-1]-k*L[-2])/QQ(k+1))
raw0=defaultdict(lambda:QQ(0))
for e,c in out.items():
 a2,c2,q,s,t,_,_,a,b,P,c0,d,Q=e
 raw0[(q,(2*a2+a-4,b-4,P-5,s,0),(2*c2+c0-5,d-2,Q-3,t,0))]+=c/128
def upd(x,i,z,h,k,m):return (x[0]+i,x[1],x[2],x[3]+z,h,k,m)
tab=defaultdict(lambda:QQ(0))
for l in range(N+1):
 for (q,u,v),c in raw0.items():
  for k in range(q+1):
   for m in range(min(k,l)+1):
    if (k-m)%2:continue
    f=QQ(math.comb(q,k)*math.comb(k,(k-m)//2)*(2 if m else 1)*math.factorial(l-m),2**k*math.factorial(l+m))
    h=(k+m)//2;z=q-k
    tab[(upd(u,-l-m-1 if mode=='u' else l-m,z,h,l,m),upd(v,l-m if mode=='u' else -l-m-1,z,h,l,m))]+=c*f
 print('separated coupling',l,len(tab),flush=True)
us=sorted(set(i for i,j in tab));vs=sorted(set(j for i,j in tab))
print('moments count',len(us),len(vs),flush=True)

import numpy as np
assert np.finfo(np.longdouble).nmant>=63
from fractions import Fraction as F
def down(x):return np.nextafter(x,-np.inf)
def upward(x):return np.nextafter(x,np.inf)
class V:
 __slots__=('a','b')
 def __init__(self,a,b=None):
  if isinstance(a,V):self.a,self.b=a.a,a.b;return
  self.a=np.asarray(a,dtype=np.longdouble);self.b=np.asarray(a if b is None else b,dtype=np.longdouble)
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
@functools.cache
def exact(x):
 assert isinstance(x,F)
 fn=np.longdouble(str(x.numerator));fd=np.longdouble(str(x.denominator));f=fn/fd
 lo=down(down(down(down(f))));hi=upward(upward(upward(upward(f))))
 assert F(*lo.as_integer_ratio())<=x<=F(*hi.as_integer_ratio())
 return V(lo,hi)

import math
from fractions import Fraction as F
def ff(z):return F(int(z.numerator),int(z.denominator))
def bracket(n):
 p=[F(1)];q=[F(0),F(1)]
 for k in range(1,n):
  z=[F(0)]*(k+2)
  for i,c in enumerate(q):z[i+1]+=F(2*k+1,k+1)*c
  for i,c in enumerate(p):z[i]-=F(k,k+1)*c
  p,q=q,z
 deriv=[(j+1)*q[j+1] for j in range(n)]
 def ev(c,x):
  z=F(0)
  for v in reversed(c):z=z*x+v
  return z
 ans=[]
 for z in np.polynomial.legendre.leggauss(n)[0]:
  a=F(float(z))-F(1,2**43);b=F(float(z))+F(1,2**43)
  s=ev(q,a);assert s*ev(q,b)<0
  for j in range(62):
   m=(a+b)/2;e=ev(q,m)
   if not e:a=b=m;break
   if e*s>0:a=m;s=e
   else:b=m
  # Sup bound on P_n'' using sum of absolute exact coefficients on |x|≤1.
  m=(a+b)/2;r=(b-a)/2
  eps=r*sum(abs(deriv[i])*i for i in range(1,len(deriv)))
  dm=abs(ev(deriv,m));da,db=dm-eps,dm+eps
  assert da>0
  xa=min(abs(a),abs(b)) if a*b>0 else F(0);xb=max(abs(a),abs(b))
  wlo=1/((1-xa*xa)*db*db);whi=1/((1-xb*xb)*da*da)
  ans.append((V(exact(a).a,exact(b).b),V(exact(wlo).a,exact(whi).b)))
 return ans

G=int(sys.argv[2]); H=int(sys.argv[4])
from scipy.special import roots_chebyt
def chebys():
 p=[F(1)];q=[F(0),F(1)]
 for k in range(1,G):
  z=[F(0)]*(k+2)
  for j,c in enumerate(q):z[j+1]+=2*c
  for j,c in enumerate(p):z[j]-=c
  p,q=q,z
 def ev(p,t):
  a=F()
  for v in reversed(p):a=a*t+v
  return a
 cs=[]
 for z in roots_chebyt(G)[0]:
  a=F(float(z))-F(1,2**43);b=F(float(z))+F(1,2**43);g=ev(q,a)
  assert g*ev(q,b)<0
  for j in range(140):
   x=(a+b)/2;v=ev(q,x)
   if not v:a=b=x;break
   if v*g>0:a=x;g=v
   else:b=x
  cs.append((a+b)/2)
 eps=QQ(1,2**181)
 err=QQ(2)**(1-G)+G*eps*(2+eps)**(G-1)
 return cs,err
C,CE=chebys()

D0=math.lcm(*(x.denominator for x in C))
pn=[int(x*D0) for x in C]
PS=[];PD=[]
for i,q in enumerate(pn):
 row=[1];nn=1
 for j,p in enumerate(pn):
  if i==j:continue
  rr=[0]*(len(row)+1)
  for k,c in enumerate(row):rr[k]-=c*p;rr[k+1]+=c*D0
  row=rr;nn*=q-p
 PS.append(row);PD.append(nn)
KK=math.lcm(*range(1,2*G+2))**2
JC=[[2*(int((k+l+1)%2==0)*(KK//((l+1)*(k+l+2)))-(-1)**(l+1)*int(k%2==0)*(KK//((l+1)*(k+1)))) for l in range(G)] for k in range(G)]
IR=[2*int(k%2==0)*(KK//(k+1)) for k in range(G)]
IW=[F(sum(u*v for u,v in zip(a,IR)),KK*d) for a,d in zip(PS,PD)]
JP=[[sum(u*v for u,v in zip(c,row)) for row in JC] for c in PS]
TW=[[F(sum(u*v for u,v in zip(a,b)),KK*da*db) for b,db in zip(JP,PD)] for a,da in zip(PS,PD)]
assert sum(IW)==2 and sum(sum(x) for x in TW)==2
print('exact rational interpolatory triangle weights ready',G,flush=True)
def ivx(v):
 zz=[exact(x) for x in v]
 return V(np.array([u.a for u in zz],dtype=np.longdouble),np.array([u.b for u in zz],dtype=np.longdouble))
iw=ivx(IW);tt=ivx(sum(TW,[]));TT=V(tt.a.reshape(G,G),tt.b.reshape(G,G))
cn=ivx(C); nodes=bracket(H)
def makeI(v):
 return V(np.array([x.a for x in v],dtype=np.longdouble),np.array([x.b for x in v],dtype=np.longdouble))
XG=makeI([a for a,b in nodes]);WG=makeI([b for a,b in nodes])*2
assert np.sum(WG.a)<=2<=np.sum(WG.b)
# Widen binary64 Gauss bracket to account for its constructor converting exact fractions to double.
g2=2.0**-49
def sumI(v,axis=None):
 a=np.sum(v.a,axis=axis);b=np.sum(v.b,axis=axis)
 e=upward(g2*upward(np.sum(np.maximum(abs(v.a),abs(v.b)),axis=axis))+2.0**-900)
 return V(down(a-e),upward(b+e))
def mv(T,v):
 return sumI(T*v,axis=1)
@functools.cache
def dt(e):
 A,B,P,J,H0,l,m=e
 return -2-A-B-P-J-2*H0
@functools.cache
def lp(l,m):
 p=L[l]
 for _ in range(m):p=p.diff(x0)
 return tuple(p.items())
def opow(x,n):
 if n<0:return V(1)/(x**(-n))
 return x**n
@functools.cache
def pBound(l,m,x):return sum(abs(v)*x**n for (n,),v in lp(l,m))
@functools.cache
def dom(I):
 c,h=(I[0]+I[1])/2,(I[1]-I[0])/2
 U=exact(ff(c))+exact(ff(h))*cn
 return c,h,U
def calc_geometry(tag,t,y):
 # Return normalized angular coords, exact denominator factors and the
 # angular-chart Jacobian not already extracted as a radius power.
 if tag in ('H','L0'):
  B=1+t*y;P=2+t*(1+y)
  X=-y+t*(1-y*y)*QQ(1,2);Y=(1-y*y)*(1+t*y-t*t*(1-y*y)*QQ(1,4))
  return B,P,X,Y,1
 if tag=='L2':
  B=t+y;P=1+t+B
  X=-y+(1-y*y)/(2*t);Y=1-X*X
  return B,P,X,Y,1
 lo=QQ(1,2);j=(1+t-lo)*QQ(1,2);B=lo+j*(1+y);P=1+t+B
 X=(t*t+1-B*B)/(2*t);Y=1-X*X
 return B,P,X,Y,j
def centre_bound(tag,r,d,x,y):
 # Exact complex disc enclosures. x,y are radii around real centers r,d.
 B,P,X,Y,j=calc_geometry(tag,r,d)
 if r<=x:return None
 if tag in ('H','L0'):
  eb=r*y+abs(d)*x+x*y
  ep=r*y+(1+d)*x+x*y
  ex=y+(r+x)*(2*abs(d)*y+y*y)/2+x*abs(1-d*d)/2
  ej=QQ(0)
 elif tag=='L2':
  eb=x+y;ep=2*x+y
  ex=y+(2*abs(d)*y+y*y)/(2*(r-x))+x*abs(1-d*d)/(2*r*(r-x))
  ej=QQ(0)
 else:
  ej=x/2
  eb=ej*(1+d)+(j+ej)*y;ep=x+eb
  ne=2*r*x+x*x+2*B*eb+eb*eb
  ex=ne/(2*(r-x))+abs(X)*x/(r-x)
 ey=2*abs(X)*ex+ex*ex
 b0=B-eb;p0=P-ep
 if min(b0,p0)<=0:return None
 return (r-x,r+x,b0,B+eb,p0,P+ep,abs(X)+ex,abs(Y)+ey,j+ej)
def geometry(tag,t,y):
 # make geometry from positive-real interval arrays
 if tag in ('H','L0'):
  B=1+t*y;P=2+t*(1+y)
  X=-y+t*(1-y*y)*V(.5);Y=(1-y*y)*(1+t*y-t*t*(1-y*y)*V(.25))
  return B,P,X,Y,V(1)
 if tag=='L2':
  B=t+y;P=1+t+B
  X=-y+(1-y*y)/(2*t);Y=1-X*X
  return B,P,X,Y,V(1)
 lo=V(.5);j=(1+t-lo)*V(.5);B=lo+j*(1+y);P=1+t+B
 X=(t*t+1-B*B)/(2*t);Y=1-X*X
 return B,P,X,Y,j

def newmkfun(I):
 c,h,U=dom(I);tag='L1' if I[1]<=QQ(3,2) else 'L2'
 amps=tuple((min(e[i] for e in us+vs),max(e[i] for e in us+vs)) for i in range(1,5))
 tpow={n:opow(U,n) for n in {e[0]+e[3]+2*e[4] for e in us+vs}}
 packs=[]
 for j in range(8):
  dc=QQ(2*j-7,8);dh=QQ(1,8)
  D=exact(ff(dc))+exact(ff(dh))*XG
  D=V(D.a[None,:],D.b[None,:]);T=V(U.a[:,None],U.b[:,None])
  B,P,X,Y,J0=geometry(tag,T,D)
  SS={(0,0):V(1),(1,0):X,(1,1):V(1)}
  for l in range(1,N):
   for m in range(min(5,l+1)+1):
    if l+1==m:SS[l+1,m]=(2*l+1)*SS[l,m-1]
    else:SS[l+1,m]=((2*l+1)*(X*SS[l,m]+m*SS.get((l,m-1),V(0)))-l*SS.get((l-1,m),V(0)))/V(l+1)
  vv=tuple({n:opow(ZZ,n) for n in range(l,u+1)} for ZZ,(l,u) in zip((B,P,X,Y),amps))
  packs.append((dc,dh,vv,SS,J0))
 @functools.cache
 def bounds_for(l,m,X):return sum(abs(v)*X**n for (n,),v in lp(l,m))
 def pu(a,b,k):return (a if k<0 else b)**k
 def norm(e,cb,regular=False):
  A,B,P,J,H0,l,m=e
  r,R,b0,b1,p0,p1,z,Y,j=cb
  D=QQ(math.factorial(l+m),2**m*math.factorial(m)*math.factorial(l-m)) if regular else bounds_for(l,m,z)
  return pu(r,R,A+J+2*H0)*pu(b0,b1,B)*pu(p0,p1,P)*z**J*Y**H0*j*D
 # Radial interpolation uses Cauchy at any real x with disk radius 2h.
 # Their union fits in the disk centered at c of radius 3h.
 rad=[];ang=[]
 for dc,dh,_,_,_ in packs:
  C1=centre_bound(tag,c,dc,3*h,dh)
  assert C1 is not None, (I,dc,tag)
  # Tighten angular Gauss analytic radius to four panel halfwidths when possible.
  for rr in [4,3,2]:
   C2=centre_bound(tag,c,dc,h,rr*dh)
   if C2 is not None:break
  else:raise ValueError((I,dc,tag))
  rad.append((2*dh,C1))
  ang.append((8*dh*QQ(1,rr)**(2*H),C2))
 r,R=I
 B0=max(QQ(1,2),r-1)
 # Real bound from full b width <=2 at each r, even when capped.
 regular=(r,R,B0,R+1,1+r+B0,2*R+2,QQ(1),QQ(1),QQ(1))
 @functools.cache
 def bd(e):
  real=2*norm(e,regular,True)
  re=CE*QQ(1,2)**G*sum(w*norm(e,cb) for w,cb in rad)
  ae=sum(w*norm(e,cb) for w,cb in ang)
  return real,re,ae
 def stack0(VV,shape):
  return V(np.array([np.broadcast_to(q.a,shape) for q in VV],dtype=np.longdouble),np.array([np.broadcast_to(q.b,shape) for q in VV],dtype=np.longdouble))
 def batch(keys):
  gs=sorted({e[1:] for e in keys});idx={e:i for i,e in enumerate(gs)}
  aa=[];bb=[]
  for o in range(0,len(gs),48):
   es=gs[o:o+48];ac=V(np.zeros((len(es),G),dtype=np.longdouble))
   for _,dh,f,SS,jac in packs:
    FF=stack0([SS[e[-2:]] for e in es],(G,H))*WG*jac
    for k,ff0 in enumerate(f):
     FF=FF*stack0([ff0[e[k]] for e in es],(G,H))
    ac=ac+sumI(FF,axis=2)*exact(ff(dh))
   aa.append(ac.a);bb.append(ac.b)
  ia=[idx[e[1:]] for e in keys]
  z=V(np.vstack(aa)[ia],np.vstack(bb)[ia])*stack0([tpow[e[0]+e[3]+2*e[4]] for e in keys],(G,))
  E=np.array([upward(float(ff(bd(e)[2]))) for e in keys],dtype=np.longdouble)[:,None]
  return V(down(z.a-E),upward(z.b+E))
 print('NxN bounded local panel ready',I,tag,flush=True)
 return None,bd,batch
region="NxN"
XX={'NxN':[QQ(k,8) for k in range(4,17)]}
start=int(sys.argv[6]) if len(sys.argv)>6 else 0
CUT=XX[region]
GEOM={}
def mkfun(I):
 if I not in GEOM:GEOM[I]=newmkfun(I)
 return GEOM[I]
DMS=list(zip(CUT,CUT[1:]))
# Convert fractions only after finite signed contractions.

totL=totH=0.
terms=[(u,v,c) for (u,v),c in tab.items() if c]
terms=[(u,v,c) if mode=='u' else (v,u,c) for u,v,c in terms]
lowkeys=sorted({u for u,v,c in terms});highkeys=sorted({v for u,v,c in terms})
llook={e:i for i,e in enumerate(lowkeys)};hlook={e:i for i,e in enumerate(highkeys)}
PL=np.array([llook[u] for u,v,c in terms]);PH=np.array([hlook[v] for u,v,c in terms])
WALL=makeI([exact(ff(c)) for u,v,c in terms]);WAbs=np.maximum(abs(WALL.a),abs(WALL.b));print("all interval signed weights ready",len(WAbs),flush=True)
def packA(f,keys,act):
 return V(np.array([q.a for q in act(f(e) for e in keys)],dtype=np.longdouble),np.array([q.b for q in act(f(e) for e in keys)],dtype=np.longdouble))
RAW_MOM={}
@functools.cache
def momvec(I,sml,act):
 ev,bd,batch=mkfun(I)
 keys=lowkeys if sml else highkeys
 if (I,sml) not in RAW_MOM: RAW_MOM[I,sml]=batch(tuple(keys))
 vals=RAW_MOM[I,sml]
 if act==0:res=sumI(vals*iw,axis=1)
 elif act==1:res=vals
 else:
  vv=[mv(TT,V(a,b)) for a,b in zip(vals.a,vals.b)]
  res=makeI(vv)
 print("local moments finished",I,sml,act,len(keys),flush=True)
 return res
@functools.cache
def errvec(I,sml):
 ev,bd,batch=mkfun(I)
 keys=lowkeys if sml else highkeys
 ar=np.array([[np.nextafter(float(ff(z)),np.inf) for z in bd(k)[:2]] for k in keys],dtype=np.longdouble)
 return ar[:,0],ar[:,1]
for i,I in enumerate(DMS):
 if i<start:continue
 for j,J in enumerate(DMS[:i+1]):
  if region=="cross" and not (I[0]>=QQ(1,4) and J[1]<=QQ(1,4)):continue
  rect=i!=j
  xh=dom(I)[1];yh=dom(J)[1]
  a0=4*xh*yh if rect else 2*xh*yh
  hh=exact(ff(xh*yh))
  ulu=momvec(I,True,0 if rect else 1)
  vhv=momvec(J,False,0 if rect else 2)
  ma,ea=errvec(I,True);mb,eb=errvec(J,False)
  LL=[];HH=[];ee=0.
  for k in range(0,len(PL),4096):
   sl=slice(k,k+4096);il=PL[sl];ih=PH[sl]
   u=V(ulu.a[il],ulu.b[il]);vh=V(vhv.a[ih],vhv.b[ih])
   val=u*vh if rect else sumI(u*vh,axis=1)
   val=sumI(val*hh*V(WALL.a[sl],WALL.b[sl]))
   LL.append(math.nextafter(float(val.a),-math.inf));HH.append(math.nextafter(float(val.b),math.inf))
   err=WAbs[sl]*(ma[il]*eb[ih]+mb[ih]*ea[il]+ea[il]*eb[ih])
   bs=np.sum(err)
   E=upward(bs*(1+2.0**-45)*upward(float(ff(a0))))
   ee=math.nextafter(ee+math.nextafter(float(E),math.inf),math.inf)
  lo=math.nextafter(math.fsum(LL)-ee,-math.inf);hi=math.nextafter(math.fsum(HH)+ee,math.inf)
  print('axis pair',I,J,lo,hi,'radial interpolation error',ee,flush=True)
  totL=math.nextafter(totL+lo,-math.inf);totH=math.nextafter(totH+hi,math.inf)
  if J!=I:GEOM.pop(J,None);RAW_MOM.pop((J,False),None)
 momvec(I,False,0)
 RAW_MOM.pop((I,True),None); RAW_MOM.pop((I,False),None)
 GEOM.clear()
 print('accumulated radial prefix through',I,totL,totH,flush=True)
print('all-square angular prefix',totL,totH,'mode',mode,flush=True)
