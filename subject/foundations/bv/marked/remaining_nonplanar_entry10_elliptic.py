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
rr=[];w0=[]
for q,w in zip(*leggauss(10)):
 s=np.sqrt(1-q*q)
 for phi in np.arange(40)*2*pi/40:
   u,v=np.cos(phi),np.sin(phi)
   rr.append([[q*u,-v,s*u],[q*v,u,s*v],[-s,0,q]])
   w0.append(w/80)
rot=np.array(rr);w0=np.array(w0)
def angular_num(phi,ru,su,rv,sv):
    u=np.array([ru,0,su])[None,:]+np.zeros((len(phi),1))
    v=np.stack([rv*np.cos(phi),rv*np.sin(phi),sv+np.zeros_like(phi)],axis=1)
    p=np.array([0,0,1])[None,:]+np.zeros((len(phi),1))
    spin=lambda x:np.einsum('bi,rij->brj',x,rot).reshape((-1,3))
    val=density(spin(u),spin(v),spin(p)).reshape((-1,len(w0)))@w0
    assert np.max(abs(val.imag))<2e-10
    return val.real
def finale(ru,su,rv,sv):
    t=(np.arange(40)+.5)*pi/40
    f=(angular_num(t,ru,su,rv,sv)+angular_num(-t,ru,su,rv,sv))/2
    w=np.polynomial.chebyshev.chebfit(np.cos(t),f,16)
    assert np.max(np.abs(np.polynomial.chebyshev.chebval(np.cos(t),w)-f))<2e-9
    P=np.polynomial.chebyshev.cheb2poly(w)
    Ts=np.zeros(len(P))
    for i,c in enumerate(P):
       for j in range(i+1):Ts[j]+=c*comb(i,j)*2**j*(-1)**(i-j)
    A=ru*ru+rv*rv+(su-sv)**2;B=2*ru*rv
    m=2*B/(A+B)
    J=[ellipk(m),(ellipk(m)-ellipe(m))/m]
    for j in range(1,len(Ts)-1):
        J.append((2*j*(1+m)*J[j]-(2*j-1)*J[j-1])/((2*j+1)*m))
    ell=4*np.dot(Ts,J)/sqrt(A+B)
    c,v=leggauss(96);phi=pi*(1+c)
    f=angular_num(phi,ru,su,rv,sv)
    direct=pi*np.dot(v,f/np.sqrt(A-B*np.cos(phi)))
    print('NONPLANAR_ENTRY10_ELLIPTIC_FIXED_SHAPE',ru,su,rv,sv,'m',m,
          'formula',ell,'direct',direct,'error',abs(ell-direct),flush=True)
    assert abs(ell-direct)<2e-8*(1+abs(direct))
for row in ((.71,.39,.94,-.13),(.5,.35,.7,.85),(.8,-.25,.72,.41)):finale(*row)
