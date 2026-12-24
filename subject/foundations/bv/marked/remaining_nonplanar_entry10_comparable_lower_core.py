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
def upd(x,i,z,h):return (x[0]+i,x[1],x[2],x[3]+z,h)
tab=defaultdict(lambda:QQ(0))
for k,l in enumerate(L[:N+1]):
 T=time.time()
 for (p,),coeff in l.items():
  for h in range((p+5)//2+1):
   row=[QQ(math.comb(q+p,2*h)*math.comb(2*h,h),4**h)*coeff if q+p>=2*h else QQ(0) for q in range(6)]
   for (q,u,v),c in raw0.items():
    f=row[q]
    if f:
     z=q+p-2*h
     tab[(upd(u,-k-p-1 if mode=='u' else k-p,z,h),upd(v,k-p if mode=='u' else -k-p-1,z,h))]+=c*f
 print('coupling',k,len(tab),time.time()-T,flush=True)
us=sorted(set(i for i,j in tab));vs=sorted(set(j for i,j in tab))
print('moments count',len(us),len(vs),flush=True)

HIGH=(QQ(2),QQ(5,2));LOW=(QQ(3,2),QQ(2));UNIT=(QQ(0),QQ(1))
A,C0=(HIGH,LOW) if mode=='u' else (LOW,HIGH)
B=D0=UNIT
def coarse(X,e,high):
 a,b,P,j,h=e
 amin,amax=X;bmin=amin-1 if high else 1-amax;bmax=amax+1
 # db/dy Jacobian included, and heights/rho are bounded by radius.
 return 2*(1 if high else amax)*(amax if a>=0 else amin)**a*(bmax if b>=0 else bmin)**b*(1+amin+bmin)**P*amax**(j+2*h)

def tail_bound():
 ans=QQ(0)
 M=8
 es=[QQ(j,16) for j in range(17,38)]
 for i in range(M):
  a=HIGH[0]+(HIGH[1]-HIGH[0])*i/M;A=HIGH[0]+(HIGH[1]-HIGH[0])*(i+1)/M
  for j in range(M):
   c=LOW[0]+(LOW[1]-LOW[0])*j/M;C=LOW[0]+(LOW[1]-LOW[0])*(j+1)/M
   e1={};e2={};val=QQ(0)
   for (q,u,v),w in raw0.items():
    h,l=(u,v) if mode=='u' else (v,u)
    if (h,q) not in e1:
     hA,hb,hP,hj,_=h
     assert N>=hj+q
     e=hA+1+hj+q
     hi=(A if e>=0 else a)**e
     cs=[]
     for ell in es:
      z=ell+1/ell
      r=a*a+1-z*a
      if r<=0:continue
      blo=QQ(math.isqrt(int(r*2**30)),2**15)
      if not blo:continue
      # |b^2| <= A^2+1+A(ell+ell^-1) <= (A+2)^2
      assert z<=4
      cs.append((A+2 if hb>=0 else blo)**hb*(2*A+3 if hP>=0 else a+1+blo)**hP*2*ell**(hj+q-N)/(ell-1))
     e1[h,q]=hi*min(cs)
    if (l,q) not in e2:
     lA,lb,lP,lj,_=l
     lo=(C if lA+1+lj+q>=0 else c)**(lA+1+lj+q)
     lo*= (C+1 if lb>=0 else c-1)**lb*(2*C+2 if lP>=0 else 2*c)**lP
     e2[l,q]=lo*3**q
    val+=4*abs(w)*e1[h,q]*e2[l,q]
   ans+=val*(C/a)**(N+1)/((2*N+3)*a)*(A-a)*(C-c)
 return ans
err=tail_bound()
print('L2 angular tail',float(err),flush=True)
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
  ans.append((V(down(float(a)),upward(float(b))),V(down(float(wlo)),upward(float(whi)))))
 return ans
M=int(sys.argv[2]);nodes=bracket(M)
g2=2.0**-38
def powers(X,lo,hi):
 vals={0:V(1)}
 for i in range(1,hi+1):vals[i]=vals[i-1]*X
 if lo<0:
  inv=V(1)/X
  for i in range(-1,lo-1,-1):vals[i]=vals[i+1]*inv
 return vals
def subbox(X,Y,rangeE,high):
 x,h=(X[0]+X[1])/2,(X[1]-X[0])/2;y,k=(Y[0]+Y[1])/2,(Y[1]-Y[0])/2
 def J(t):return exact(ff(t))
 N=np.indices((M,M)).reshape(2,-1)
 def IV(ix,j):return V(np.array([nodes[s][j].a for s in ix]),np.array([nodes[s][j].b for s in ix]))
 xx=J(x)+J(h)*IV(N[0],0);yy=J(y)+J(k)*IV(N[1],0)
 w0=IV(N[0],1)*J(4*h*k);w1=IV(N[1],1)
 aa=xx;bb=xx-1+2*yy;pp=1+aa+bb;ss=(aa**2+1-bb**2)/2;rr=aa**2-ss**2
 w0=w0*2
 vals=[powers(Z,L,H) for Z,(L,H) in zip((aa,bb,pp,ss,rr),rangeE)]
 cauchys=[]
 for dx,dy in ((2*h,k),(h,2*k)):
  
  bc=x-1+2*y
  ev=dx+2*dy
  sc=(x*x+1-bc*bc)/2
  es=(2*x*dx+dx*dx+2*abs(bc)*ev+ev**2)/2
  rc=x*x-sc*sc
  er=2*x*dx+dx*dx+2*abs(sc)*es+es**2
  lows=(x-dx,bc-ev,1+x+bc-dx-ev,QQ(0),QQ(0))
  ups=(x+dx,bc+ev,1+x+bc+dx+ev,abs(sc)+es,abs(rc)+er)
  assert min(lows[:3])>0
  bounds=[{i:upward(float(ff((l if i<0 else u)**i))) for i in range(L,H+1)} for l,u,(L,H) in zip(lows,ups,rangeE)]
  cauchys.append((bounds,upward(float(ff(QQ(2))))))
 errbase=upward(float(ff(16*h*k*QQ(1,2)**(2*M))))

 def sumI(f,axis=None):
  lo=np.sum(f.a,axis=axis);hi=np.sum(f.b,axis=axis)
  E=upward(2.0**-57*np.sum(np.maximum(np.abs(f.a),np.abs(f.b)),axis=axis)*(1+g2)+2.0**-900)
  return V(down(lo-E),upward(hi+E))
 rw=V(w0.a[::M],w0.b[::M]);av={k:V(np.broadcast_to(v.a,(M*M,))[::M],np.broadcast_to(v.b,(M*M,))[::M]) for k,v in vals[0].items()}
 @functools.cache
 def inner(e):
  f=w1
  for z,i in zip(vals[1:],e):f=f*z[i]
  return sumI(V(f.a.reshape(M,M),f.b.reshape(M,M)),axis=1)
 def moment(e):
  fq=sumI(rw*av[e[0]]*inner(e[1:]))
  E=upward(errbase*(sum(wj*math.prod(z[i] for z,i in zip(bd,e)) for bd,wj in cauchys))*(1+g2))
  return down(fq.a-E),upward(fq.b+E)

 return moment
def split(A,n):return [(A[0]+(A[1]-A[0])*i/n,A[0]+(A[1]-A[0])*(i+1)/n) for i in range(n)]
def allmom(A,B,nx,ny,Tu,high):
 ranges=[(min(e[i] for e in Tu),max(e[i] for e in Tu)) for i in range(5)]
 pp=[subbox(X,Y,ranges,high) for X in split(A,nx) for Y in split(B,ny)]
 vals={}
 for e in Tu:
  vv=[p(e) for p in pp]
  aa=np.array([z[0] for z in vv],dtype=np.longdouble);bb=np.array([z[1] for z in vv],dtype=np.longdouble)
  l=np.sum(aa);h=np.sum(bb)
  E=upward(2.0**-57*upward(np.sum(np.maximum(np.abs(aa),np.abs(bb))))+np.longdouble(2.0**-900))
  vals[e]=V(down(l-E),upward(h+E))
 return vals
uval=allmom(A,B,2,6,us,True);print('u moments',time.time()-start,flush=True)
vval=allmom(C0,D0,2,6,vs,True);print('v moments',time.time()-start,flush=True)
LL=[];HH=[]
for (u,v),c in tab.items():
 if c:
  val=uval[u]*vval[v]*exact(ff(c))
  LL.append(math.nextafter(float(val.a),-math.inf));HH.append(math.nextafter(float(val.b),math.inf))
lo=down(math.fsum(LL));hi=upward(math.fsum(HH))
e=upward(float(ff(err)))
print('prefix outward',lo,hi,'tail',e,'whole box',down(lo-e),upward(hi+e),'elapsed',time.time()-start,flush=True)
