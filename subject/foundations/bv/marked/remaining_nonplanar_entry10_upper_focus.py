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
nodes,w=leggauss(12);phi=2*pi*np.arange(31)/31
n=np.stack(((np.sqrt(1-nodes**2)[:,None]*np.cos(phi)).flatten(),(np.sqrt(1-nodes**2)[:,None]*np.sin(phi)).flatten(),np.repeat(nodes,len(phi))),axis=1)
weights=np.repeat(w,len(phi))/(2*len(phi))
e=np.array([1,1j,0])
for p in np.array([[0,0,1.],[1,0,0.],[.3,.4,np.sqrt(.75)]]):
 lp=LL@p;B=lp[1]*LL[0]-lp[0]*LL[1]
 b_n=n@B;a=n@LL.T;ap=LL@p;beta=p@e;alpha=n@e;c=n@p
 def reg(r):
  b=np.sqrt(1-2*c*r+r*r);P=1+r+b;J=(n+p)/P[:,None];j=J@e
  f=lambda x:x[:,None]
  v=r*a-ap
  I=LL@B-v*f(r*b_n*(1/(b*P)+1/b**2))-a*f(b_n*(1+r/P))
  corr=v*f(r*b_n*j/(b*P))-a*f(b_n*(beta-r*j)/P)
  g=(LL@e)*f(J@B)+(B@e)*(J@LL.T-a)
  return (-f(j)*I+corr-g)/f(b*P)
 for r in [1e-7,.001,.2]:
  X=np.stack((r*n,np.broadcast_to(p,n.shape)),axis=1)
  actual=S_weighted(X,(0,1,-1))[:,:2]
  assert np.max(abs(actual-reg(r)))<2e-11
 lim=reg(0)
 val=lim[:,0]*a[:,1]-lim[:,1]*a[:,0]
 assert abs(weights@val)<1e-14
 print('focal analytic regularization matches original star and spherical leading cancellation',p,abs(weights@val))

 for r in [1e-7,.001,.2]:
  X=np.stack((r*n,np.broadcast_to(p,n.shape)),axis=1);Y=X.copy();Y[:,0]=p-r*n
  A=S_fast(X,(0,1,-1))[:,:2]
  assert np.max(abs(r*(S_fast(Y,(0,1,-1))[:,:2]-A)))<3e-9
  value=S_weighted(Y,(0,1,-1))[:,:2]
  rhs=(p@e)*A-reg(r)
  assert np.max(abs(r*(value-rhs)))<3e-9
 mean=-(p@e)*(LL@B)/3
 X=np.stack((p-1e-6*n,np.broadcast_to(p,n.shape)),axis=1)
 val=(1e-6*S_weighted(X,(0,1,-1))[:,:2]).T@weights
 assert max(abs(val-mean))<5e-6,(val,mean)
 print('upper focus exact affine reflection and spherical leading check',p,max(abs(val-mean)))
