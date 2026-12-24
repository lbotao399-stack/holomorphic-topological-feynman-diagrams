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
def grid(k,l):
 x,w=leggauss(k);p=2*np.pi*np.arange(l)/l;c=np.sqrt(1-x*x)
 return np.stack(((c[:,None]*np.cos(p)).flatten(),(c[:,None]*np.sin(p)).flatten(),np.repeat(x,l)),axis=1),np.repeat(w,l)/(2*l)
n,ww=grid(8,17); pp,pw=grid(8,17)
ll,lw=leggauss(8);ll=(1+ll)/2;lw=lw/2
WG=ww[:,None]*ww[None,:]
Z=lambda x:x[...,0]+1j*x[...,1]
DET=lambda a,b:a[...,0]*b[...,1]-a[...,1]*b[...,0]
def positions(p,r,h):
 return r*n if h==0 else p-r*n
def UV(p,r,h):
 x=positions(p,r,h)
 inp=np.stack([x,np.broadcast_to(p,x.shape)],axis=1)
 W=S_weighted(inp,(0,1,-1))[:,:2];S=S_fast(inp,(0,1,-1))[:,:2]
 U=r*DET(W,S)
 if h==0:return U,DET(W,n@LL.T)
 return -U,r*DET(W,(x@LL.T)/np.linalg.norm(x,axis=1)[:,None]**3)
def calc(r,mode):
 acc=0j
 for p,wp in zip(pp,pw):
  pa=int(mode=='p0');pb=1-pa
  U0,V0=UV(p,r,pa);U1,V1=UV(p,r,pb)
  for l,w in zip(ll,lw):
   for order in range(2):
    ru,rv=(r,l*r) if order==0 else (l*r,r)
    uu=positions(p,ru,pa);vv=positions(p,rv,pb)
    u=U0 if order==0 else UV(p,ru,pa)[0]
    v=UV(p,rv,pb)[1] if order==0 else V1
    # U obtained with the lower-focus reflection sign; undo in actual physical orientation.
    if pa:u=-u
    zu,zv=Z(uu)[:,None],Z(vv)[None,:]
    src=zu*Z(p)*(zu+zv)/(r if mode=='0p' else 1)
    delta=uu[:,None,:]-vv[None,:,:]
    normal=delta[:,:,2]/np.linalg.norm(delta,axis=2)
    lam=l if mode=='0p' else (1 if order==0 else l)
    acc+=wp*w*lam*np.sum(src*normal*u[:,None]*v[None,:]*WG)
 return acc
for mode,co in [('0p',[256/8505,-640/6237,420512/2338875,-2924032/16372125]),('p0',[0.,128/4455,-3856/31185,60608/155925])]:
 for r in [1/256,1/1024]:
  a=calc(r,mode); b=sum(c*r**k for k,c in enumerate(co))
  print(mode,r,a,b,abs(a-b),flush=True)
  assert abs(a-b)<5e-10
