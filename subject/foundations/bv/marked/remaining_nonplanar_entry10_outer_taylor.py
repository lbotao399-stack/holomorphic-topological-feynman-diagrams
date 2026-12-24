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


from numpy.polynomial.legendre import leggauss
nodes,w=leggauss(8);phi=2*pi*np.arange(17)/17
n=np.stack(((np.sqrt(1-nodes**2)[:,None]*np.cos(phi)).flatten(),(np.sqrt(1-nodes**2)[:,None]*np.sin(phi)).flatten(),np.repeat(nodes,len(phi))),axis=1)
weights=np.repeat(w,len(phi))/(2*len(phi))
e=np.array([1,1j,0]); det=lambda A,B:A[...,0]*B[...,1]-A[...,1]*B[...,0]
for p in np.array([[0,0,1.],[1,0,0.],[.3,.4,np.sqrt(.75)]]):
 lp=LL@p;B=lp[1]*LL[0]-lp[0]*LL[1]
 b_n=n@B;a=n@LL.T;ap=LL@p;beta=p@e;alpha=n@e;c=n@p
 def reg(t):
  b=np.sqrt(1-2*c*t+t*t);P=1+t+b;J=(n+p)/P[:,None];j=J@e
  f=lambda x:x[:,None]
  v=a-t*ap
  S=-(LL@B-v*f(b_n*(1/(b*P)+1/b**2))-a*f(b_n*(1/P+1)))/f(b*P)
  T=f(j)*S+(v*f(b_n*j/(b*P))-a*f(b_n*(beta-j)/P)-(LL@e)*f(J@B)-(B@e)*(J@LL.T))/f(b*P)
  I1=a*f((B@e)/(b*P))+t*T
  return S,I1,T
 for t in [.23,.01,1e-6]:
  X=np.stack((n,np.broadcast_to(t*p,n.shape)),axis=1)
  S,I1,T=reg(t)
  assert np.max(abs(S_fast(X,(0,1,-1))[:,:2]-S))<1e-11
  assert np.max(abs(S_weighted(X,(0,1,-1))[:,:2]-I1))<1e-11
  assert np.max(abs(det(I1,a)/t-det(T,a)))<1e-9
 S,I1,T=reg(0);U=det(I1,S)
 assert np.max(abs(U+((B@e)/4)*det(a,LL@B)))<1e-13
 assert abs(weights@(U*alpha**2*n[:,2]))<1e-13
 print('outer star and cancellations verified',p)
from fractions import Fraction as F
eu=F(106250)*F(210000000)*F(1,2**64*65*384)
ev=F(3750)*F(25000000000)*F(1,2**64*64*66*384)
ec=F(2*51000*1800*2*512,32*64**2*2**64*67)
assert eu+ev+ec<F(1,10**9)
print('outer tail prefix remainder',float(eu+ev+ec))
