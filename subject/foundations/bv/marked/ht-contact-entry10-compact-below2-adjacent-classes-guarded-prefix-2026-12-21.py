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
raw0=defaultdict(lambda:QQ(0));cls=sys.argv[5];focus='p' if cls=='pN' else '0'
T,z,w,x=ring('z,w,x',QQ)
@functools.cache
def shift(q,j,k):
 return (x-z-w+1)**q*(1-z)**j*(1-w)**k
for e,v in out.items():
 a2,c2,q,s,t,_,_,a,b,P,c,d,Q=e
 if focus=='0':
  raw0[(q,(2*a2+a-4,b-4,P-5,s,0),(2*c2+c-5,d-2,Q-3,t,0))]+=v/128
 elif focus=='p':
  for (j,k,qq),c0 in shift(q,s,t).items():
   raw0[(qq,(b-4,2*a2+a-4,P-5,j,0),(d-2,2*c2+c-5,Q-3,k,0))]+=v*c0/128
 else:raise ValueError(focus)
raw0={a:c for a,c in raw0.items() if c}
def upd(x,i,z,h,k,m):return (x[0]+i,x[1],x[2],x[3]+z,h,k,m)
tab=defaultdict(lambda:QQ(0))
for l in range(N+1):
 for (q,u,v),c in raw0.items():
  for k in range(q+1):
   for m in range(min(k,l)+1):
    if (k-m)%2:continue
    f=QQ(math.comb(q,k)*math.comb(k,(k-m)//2)*(2 if m else 1)*math.factorial(l-m),2**k*math.factorial(l+m))
    h=(k+m)//2;z=q-k
    tab[(upd(u,l-m if mode=='u' else -l-m-1,z,h,l,m),upd(v,-l-m-1 if mode=='u' else l-m,z,h,l,m))]+=c*f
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


G=int(sys.argv[2]);H=int(sys.argv[4]);mode=sys.argv[3]
def makeI(v):
 return V(np.array([x.a for x in v],dtype=np.longdouble),np.array([x.b for x in v],dtype=np.longdouble))
def intervals(n):
 # bracket() stores weights of sum one; physical Jacobian needs sum two.
 nodes=bracket(n)
 X=makeI([v for v,w in nodes]); W=makeI([w for v,w in nodes])*2
 assert np.sum(W.a)<=2<=np.sum(W.b)
 return X,W
xr,wr=intervals(G);xy,wy=intervals(H)
@functools.cache
def J(z):return exact(ff(z))
def sumI(v,axis=None):
 a=np.sum(v.a,axis=axis);b=np.sum(v.b,axis=axis)
 e=upward(2.0**-49*upward(np.sum(np.maximum(abs(v.a),abs(v.b)),axis=axis))+2.0**-900)
 return V(down(a-e),upward(b+e))
def pw(x,n):return x**n if n>=0 else V(1)/(x**(-n))
@functools.cache
def lp(l,m):
 p=L[l]
 for _ in range(m):p=p.diff(x0)
 return tuple(p.items())
@functools.cache
def polymajor(l,m,x):return sum(abs(k)*x**i for (i,),k in lp(l,m))
@functools.cache
def ffval(x):return math.nextafter(float(ff(x)),math.inf)
@functools.cache
def pu(l,u,n):return (l if n<0 else u)**n
def exponent(e,tag):
 A,B,P,X,Y,l,m=e
 if tag=='H':return -2-A-B-P-X-2*Y
 if tag=='L0':return 1+A+X+2*Y
 return A+X+2*Y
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
 l0,l1,u0,u1=tag;lo=l0+l1*t;hi=u0+u1*t;j=(hi-lo)*QQ(1,2);B=lo+j*(1+y);P=1+t+B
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
  l0,l1,u0,u1=tag;ej=abs(u1-l1)*x/2
  eb=abs(l1)*x+ej*(1+d)+(j+ej)*y;ep=x+eb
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
 l0,l1,u0,u1=tag;lo=J(l0)+J(l1)*t;hi=J(u0)+J(u1)*t;j=(hi-lo)*V(.5);B=lo+j*(1+y);P=1+t+B
 X=(t*t+1-B*B)/(2*t);Y=1-X*X
 return B,P,X,Y,j
# Each physical high radial cut is refined in reciprocal radius while
# every lower radial signed-band cut belongs to this ordinary cut list.

QC=[QQ(j,16) for j in range(2,9)]
YC=[QQ(j,64) for j in [-64,-63,-62,-60,-56,-48,-32,0,32,64]]
LP=list(zip(QC,QC[1:]))
def charttag(a,A):
 if cls=='0p':
  lo=(QQ(1),QQ(-1)) if A<=QQ(7,8) else (QQ(-1),QQ(1)) if a>=QQ(9,8) else (QQ(1,8),QQ(0))
  return lo+(QQ(1,2),QQ(0))
 lo=(QQ(-1),QQ(1)) if a>=QQ(3,2) else (QQ(1,2),QQ(0))
 if cls=='0N':return lo+(QQ(1),QQ(1))
 return lo+((QQ(1),QQ(1)) if A<=1 else (QQ(2),QQ(0)))
cuts={'0p':[8,9,10,11,12,13,14,15,16,17,18,19,20,22,24],
      '0N':[8,10,12,14,16,18,20,22,24,28,32],
      'pN':[8,10,12,14,16,18,20,22,24,28,32,36,40,44,48]}[cls]
HC=[QQ(j,16) for j in cuts]
HP=[(a,A,charttag(a,A)) for a,A in zip(HC,HC[1:])]
TERMS=[(u,v,c) if mode=='u' else (v,u,c) for (u,v),c in tab.items() if c]
LKeys=sorted({u for u,v,c in TERMS});HKeys=sorted({v for u,v,c in TERMS})
ixL={u:i for i,u in enumerate(LKeys)};ixH={u:i for i,u in enumerate(HKeys)}
LI=np.array([ixL[u] for u,v,c in TERMS]);HI=np.array([ixH[v] for u,v,c in TERMS])
WS=makeI([J(c) for u,v,c in TERMS])
print('signed rectangle rows assembled',len(TERMS),flush=True)

def stack(vs,shape):
 return V(np.array([np.broadcast_to(q.a,shape) for q in vs],dtype=np.longdouble),np.array([np.broadcast_to(q.b,shape) for q in vs],dtype=np.longdouble))
def opts(tag,r,d,h,k):
 # Prefer radius four, fall back to radius two. If either is
 # unavailable the caller bisects the physical panel instead.
 ans=[]
 for which in [0,1]:
  for rho in [4,3,2]:
   x=(rho if which==0 else 1)*h;y=(rho if which==1 else 1)*k
   b=centre_bound(tag,r,d,x,y)
   if b is not None:
    ans.append((rho,b));break
  else:return None
 return ans
@functools.cache
def normParts(ag,cb):
 B,P,j,s,l,m=ag;x0,x1,b0,b1,p0,p1,V0,V1,jac=cb
 return pu(b0,b1,B)*pu(p0,p1,P)*V0**j*V1**s*jac*polymajor(l,m,V0)
def normFloat(e,tag,cb):
 return ffval(pu(cb[0],cb[1],exponent(e,tag))*normParts(e[1:],cb))
def make_panel(a,A,b,B,tag,keys):
 r,h=(a+A)/2,(A-a)/2;d,k=(b+B)/2,(B-b)/2
 cb=opts(tag,r,d,h,k)
 if cb is None:return None
 xa=J(r)+J(h)*xr; dy=J(d)+J(k)*xy
 xa2=V(xa.a[:,None],xa.b[:,None]);dy2=V(dy.a[None,:],dy.b[None,:])
 BB,PP,XX,YY,J0=geometry(tag,xa2,dy2)
 F={(0,0):V(1),(1,0):XX,(1,1):V(1)}
 for l in range(1,N):
  for m in range(min(5,l+1)+1):
   if l+1==m:F[l+1,m]=(2*l+1)*F[l,m-1]
   else:F[l+1,m]=((2*l+1)*(XX*F[l,m]+m*F.get((l,m-1),V(0)))-l*F.get((l-1,m),V(0)))/V(l+1)
 BBP,PPP,XXP,YYP=({i:pw(Z,i) for i in sorted({e[d] for e in keys})} for Z,d in zip((BB,PP,XX,YY),range(1,5)))
 AA={i:pw(xa,i) for i in sorted({exponent(e,tag) for e in keys})}
 GY=wy*J0
 ap=J(h*k);WF=[ffval(QQ(8)*h*k*QQ(1,rho)**(2*(G if i==0 else H))/(1-QQ(1,rho))) for i,(rho,co) in enumerate(cb)]

 groups=sorted({e[1:] for e in keys})
 look={ag:i for i,ag in enumerate(groups)}
 aa=[];ba=[]
 for j0 in range(0,len(groups),48):
  gs=groups[j0:j0+48]
  U=stack([F[e[-2:]] for e in gs],(G,H))*GY
  for arr,ii in zip((BBP,PPP,XXP,YYP),range(4)):
   U=U*stack([arr[e[ii]] for e in gs],(G,H))
  V0=sumI(U,axis=2);aa.append(V0.a);ba.append(V0.b)
 ix=[look[e[1:]] for e in keys]
 vals=V(np.concatenate(aa)[ix],np.concatenate(ba)[ix])
 I=sumI(vals*stack([AA[exponent(e,tag)] for e in keys],(G,))*wr,axis=1)*ap
 err=np.array([upward((WF[0]*normFloat(e,tag,cb[0][1])+WF[1]*normFloat(e,tag,cb[1][1]))*(1+2.0**-45)) for e in keys],dtype=np.longdouble)
 out=V(down(I.a-err),upward(I.b+err))
 normParts.cache_clear();polymajor.cache_clear();ffval.cache_clear();pu.cache_clear()
 return out

def rec(a,A,b,B,tag,keys,d=0):
 res=make_panel(a,A,b,B,tag,keys)
 if res is not None:return res
 assert d<18,(a,A,b,B,tag)
 # Prioritize reducing the two source disc radii on alternate levels.
 if d%2==0:
  c=(a+A)/2
  return rec(a,c,b,B,tag,keys,d+1)+rec(c,A,b,B,tag,keys,d+1)
 c=(b+B)/2
 return rec(a,A,b,c,tag,keys,d+1)+rec(a,A,c,B,tag,keys,d+1)
def do_mom(a,A,tag,keys):
 z=V(np.zeros(len(keys),dtype=np.longdouble))
 for b,B in zip(YC,YC[1:]):z=z+rec(a,A,b,B,tag,keys)
 return z
def combine(P,Q):
 lo=[];hi=[]
 for i in range(0,len(LI),4096):
  sl=slice(i,i+4096);il=LI[sl];ih=HI[sl]
  Z=V(P.a[il],P.b[il])*V(Q.a[ih],Q.b[ih])*V(WS.a[sl],WS.b[sl])
  x=sumI(Z)
  lo.append(math.nextafter(float(x.a),-math.inf));hi.append(math.nextafter(float(x.b),math.inf))
 return math.nextafter(math.fsum(lo),-math.inf),math.nextafter(math.fsum(hi),math.inf)

Hs=V(np.zeros(len(HKeys),dtype=np.longdouble))
for I in HP:
 Hs=Hs+do_mom(*I,HKeys)
 print('inactive radial moment complete',I,flush=True)
l0=h0=0.
start=int(sys.argv[6]) if len(sys.argv)>6 else 0
end=int(sys.argv[7]) if len(sys.argv)>7 else len(LP)
for idx,I in enumerate(LP):
 if not start<=idx<end:continue
 x=do_mom(*I,'L0',LKeys)
 a,b=combine(x,Hs)
 l0=math.nextafter(l0+a,-math.inf);h0=math.nextafter(h0+b,math.inf)
 print('adjacent focal active row',idx,I,a,b,'running prefix',l0,h0,flush=True)
print('adjacent signed finite prefix',l0,h0,'mode',mode,'class',cls,'rows',start,end,flush=True)
