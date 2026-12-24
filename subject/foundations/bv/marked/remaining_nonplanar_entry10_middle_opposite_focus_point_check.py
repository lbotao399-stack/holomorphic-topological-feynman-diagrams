import numpy as np
from math import pi,sqrt,comb
from scipy.special import ellipk,ellipe
from numpy.polynomial.legendre import leggauss
LL=np.array([[0,0,1],[-2,2j,0]],complex)
EE=np.array([[0,1],[-1,0]])
def S_fast(X,ends):
    P=np.stack([X[:,i] if i>=0 else np.zeros_like(X[:,0]) for i in ends],axis=1)
    rows=[P[:,0]-P[:,1],P[:,0]-P[:,2],P[:,1]-P[:,2]]
    r=np.stack([np.linalg.norm(v,axis=1) for v in rows],axis=1)
    peri=r.sum(axis=1)
    M=np.broadcast_to(np.eye(3),(len(X),3,3)).copy()
    for j,v in enumerate(rows):
        W=(1/(r[:,j]*peri)+1/r[:,j]**2)
        M-=W[:,None,None]*v[:,:,None]*v[:,None,:]
    K=LL@M@LL.T@EE
    out=np.zeros((len(X),6),complex)
    for i,a in enumerate(ends):
        if a<0:continue
        j,k=[v for v in range(3) if v!=i]
        v=(P[:,j]-P[:,k])@LL.T
        out[:,2*a:2*a+2]=(-1)**(i+1)*np.einsum("bij,bj->bi",K,v)/(peri*np.prod(r,axis=1))[:,None]
    return out
def S_weighted(X,ends):
    P=np.stack([X[:,i] if i>=0 else np.zeros_like(X[:,0]) for i in ends],axis=1)
    sides=((0,1),(0,2),(1,2)); ds=np.stack([P[:,i]-P[:,j] for i,j in sides],axis=1)
    r=np.linalg.norm(ds,axis=-1);peri=r.sum(axis=-1)
    ic=np.einsum('bi,bij->bj',r[:,[2,1,0]],P)/peri[:,None]
    hv=(ic[:,0]+1j*ic[:,1])
    ec=np.array([1,1j,0])
    numer=P@LL.T
    denom=peri*np.prod(r,axis=1)
    opposite=P[:,[2,1,0]]
    dl=(opposite-ic[:,None,:])@ec
    out=np.zeros((len(X),6),complex)
    for i,jx in enumerate(ends):
        if jx<0:continue
        j,k=[v for v in range(3) if v!=i]
        Q=numer[:,j]-numer[:,k]
        B=Q[:,1,None]*LL[0]-Q[:,0,None]*LL[1]
        b0=numer[:,j,0]*numer[:,k,1]-numer[:,j,1]*numer[:,k,0]
        BD=np.einsum('bi,bji->bj',B,ds)
        BI=np.sum(B*ic,axis=1)+b0
        for f in (0,1):
            A=LL[f];A0=-numer[:,i,f]
            sg=(-1)**(i+1)
            h=2*sg*(ds@A)*BD
            tr=2*sg*(B@A)
            g=sg*((A@ec)*BI+(B@ec)*(ic@A+A0))
            I0=(tr-np.sum(h*(1/(r*peri[:,None])+1/r**2),axis=1))/(2*denom)
            I1=hv*I0+np.sum(h*dl/(r*peri[:,None]),axis=1)/(2*denom)+g/denom
            out[:,2*jx+f]=I1
    return out

def density(u,v,p):
 z=lambda x:x[:,0]+1j*x[:,1]
 H=np.stack((u,p,v),axis=1)
 a=S_weighted(H,(0,1,-1))[:,:2];b=S_fast(H,(0,1,-1))[:,:2]
 c=S_weighted(H,(2,1,-1))[:,4:];d=(v@LL.T)/np.linalg.norm(v,axis=1)[:,None]**3
 det=lambda x,y:x[:,0]*y[:,1]-x[:,1]*y[:,0]
 return z(u)*z(p)*(z(u)+z(v))*(u[:,2]-v[:,2])*det(a,b)*det(c,d)
import sympy as S,math,functools,sys,time
from fractions import Fraction
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from collections import defaultdict
W, X,Y,bX,bY,U,V,A,Z,C,D,ne,nb,nt=ring('x,y,bx,by,u,v,A,s,C,D,ne,nb,nt',QQ)
N=int(sys.argv[1]);start=time.time()
# c,d are n·p,n·u; the next three variables are n·e,n·ebar,n·top.
G=[[1,Z,Y,bY,V],[Z,A,X,bX,U],[Y,X,0,2,0],[bY,bX,2,0,0],[V,U,0,0,1]]
@functools.cache
def wick(a):
 total=sum(a)
 if not total:return W.one
 if total%2:return W.zero
 a=list(a);i=next(j for j in range(5) if a[j]);a[i]-=1
 q=W.zero
 for j,n in enumerate(a):
  if n and G[i][j]:
   a[j]-=1;q+=n*G[i][j]*wick(tuple(a));a[j]+=1
 return q/QQ(total+1)
def ave(f):
 q=W.zero
 for a,c in f.items():q+=W.term_new(a[:8]+(0,)*5,c)*wick(a[8:])
 return q
def tsprod(A,B):
 return [sum((A[j]*B[i-j] for j in range(i+1)),W.zero) for i in range(N+1)]
def seriesbin(c,d,q):
 # (1-2ct+dt²)^q
 vals=[W.one]
 for j in range(1,N+1):
  vals.append((-2*(q-j+1)*c*vals[-1]+(2*q-j+2)*d*(vals[-2] if j>1 else W.zero))/QQ(j))
 return vals
def inv(A):
 ret=[W.one/QQ(A[0].const())]
 for i in range(1,N+1):
  ret.append(-sum((A[j]*ret[i-j] for j in range(1,i+1)),W.zero)/QQ(A[0].const()))
 return ret
bb=seriesbin(C,1,QQ(1,2));ib=seriesbin(C,1,QQ(-1,2));ib2=tsprod(ib,ib);ib3=tsprod(ib,ib2)
bb[0]+=1
if N:bb[1]+=1
ip=inv(bb);ip2=tsprod(ip,ip);ip3=tsprod(ip,ip2)
d1=[-x for x in tsprod(ib,ip2)]
d2a=tsprod(ib2,ip3);d2b=tsprod(ib3,ip2)
d2=[-2*x-y for x,y in zip(d2a,d2b)]


bn=-2*bY*nt+2*V*nb
l=(nt,-2*nb);q=(V,-2*bY);LB=(-2*bY,0);Le=(0,-4);Be=4*V
def sc(x):return [x]+[W.zero]*N
def scale(c,k):return [c*z for z in k]
def plus(*a):return [sum((v[i] for v in a),W.zero) for i in range(N+1)]
def shift(a):return [W.zero]+a[:N]
def det(a,b):return plus(tsprod(a[0],b[1]),scale(-1,tsprod(a[1],b[0])))
ibip=tsprod(ib,ip)
wb=plus(ibip,ib2);j=scale(ne+Y,ip)
Sp=[plus(sc(-LB[i]),scale(bn*l[i],plus(sc(W.one),shift(ip))),shift(scale(-bn*q[i],wb)),shift(shift(scale(bn*l[i],wb)))) for i in range(2)]
S=[tsprod(z,ibip) for z in Sp]
GP=[plus(shift(shift(scale(bn*l[i],tsprod(j,ibip)))),
         shift(scale(-bn*q[i],tsprod(j,ibip))),
         scale(-bn*l[i],tsprod(plus(sc(Y),shift(scale(-1,j))),ip)),
         scale(-Le[i]*bn,ip),
         scale(-Be,plus(scale(l[i]+q[i],ip),sc(-l[i]))))
    for i in range(2)]
W1=[plus(tsprod(j,z),tsprod(g,ibip)) for z,g in zip(S,GP)]
ut=tsprod(det(GP,Sp),tsprod(ib2,ip2))

V0=det(W1,[sc(x) for x in l])
X=[plus(scale(Y,z),shift(scale(-1,w))) for z,w in zip(S,W1)]
zz=[plus(sc(q[i]),shift(sc(-l[i]))) for i in range(2)]
VP=tsprod(det(X,zz),ib3)

def ueval(poly,uv):
 return sum(float(c)*math.prod(x**j for x,j in zip(uv,e)) for e,c in poly.items())
z=lambda x:x[0]+1j*x[1]
p=np.array([.6,0,.8]);n=np.array([0.,1.,0.]);m=np.array([.6,.8,0.])
for vec in [n,m]:
 for r in [.01,.001]:
  val=(0.,z(p),0.,np.conj(z(p)),0.,p[2],0.,0.,vec@p,0.,z(vec),np.conj(z(vec)),vec[2])
  g=lambda v:sum(ueval(c,val)*r**k for k,c in enumerate(v))
  U0=g(ut);Vlo=g(V0);Vup=g(VP)
  w=r*vec;y=p-w
  for x,kind in [(w,0),(y,1)]:
   xx=np.stack([x,p])[None]
   S0=S_fast(xx,(0,1,-1))[0,:2];S1=S_weighted(xx,(0,1,-1))[0,:2]
   delta=lambda a,b:a[0]*b[1]-a[1]*b[0]
   fu= (1 if kind==0 else -1)*r*delta(S1,S0)
   fv= r**(2 if kind==0 else 1)*delta(S1,(LL@x)/np.linalg.norm(x)**3)
   print(r,kind,'U error',fu-U0,'V error',fv-(Vlo if kind==0 else Vup))
