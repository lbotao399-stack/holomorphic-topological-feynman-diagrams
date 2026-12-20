import numpy as np
from math import pi,gamma
from scipy.stats import qmc
from scipy.special import ndtri,gammaincinv,logsumexp,gamma
from itertools import combinations
def star_mod(X,i,j,k):
    N=len(X)
    O=np.zeros((N,3))
    a=(X[:,i] if i>=0 else O)-(X[:,k] if k>=0 else O)
    b=(X[:,j] if j>=0 else O)-(X[:,k] if k>=0 else O)
    ar=np.linalg.norm(a,axis=1);br=np.linalg.norm(b,axis=1);d=np.linalg.norm(a-b,axis=1)
    L=ar+br+d
    za=a[:,0]+1j*a[:,1];zb=b[:,0]+1j*b[:,1]
    J=a[:,2]*np.conj(zb)-b[:,2]*np.conj(za)
    fac=2*J/(ar*br*d*L**2)
    Q=np.zeros((N,6),dtype=complex)
    qa=fac[:,None]*((L+ar)/ar**2)[:,None]*np.stack((a[:,2],-2*np.conj(za)),axis=1)
    qb=fac[:,None]*((L+br)/br**2)[:,None]*np.stack((b[:,2],-2*np.conj(zb)),axis=1)
    qv=2/(ar*br*d*L)
    qa[:,0]-=qv*np.conj(zb)
    qb[:,0]+=qv*np.conj(za)
    if i>=0: Q[:,2*i:2*i+2]+=qa
    if j>=0: Q[:,2*j:2*j+2]+=qb
    if k>=0: Q[:,2*k:2*k+2]-=qa+qb
    return Q

def star(X,ends):
    # X: batch x 3 kept vertices x 3 real coordinates. Root is -1.
    N=len(X); root=np.zeros((N,3))
    P=np.stack([X[:,i,:] if i>=0 else root for i in ends],axis=1)
    R=np.zeros(N)
    G=np.zeros((N,3,2),dtype=complex)
    H=np.zeros((N,3,3,2,2),dtype=complex)
    for i,j in ((0,1),(0,2),(1,2)):
        d=P[:,i]-P[:,j]; r=np.linalg.norm(d,axis=1)
        z=d[:,0]+1j*d[:,1]; u=d[:,2]
        g=np.stack((u/r,-2*np.conj(z)/r),axis=-1)
        G[:,i]+=g;G[:,j]-=g
        R+=r
        h=np.stack((abs(z)**2,2*u*np.conj(z),2*u*np.conj(z),-4*np.conj(z)**2),axis=1).reshape((-1,2,2))/r[:,None,None]**3
        H[:,i,j]=-h;H[:,j,i]=-h
    def d3(i,a,j,b,k,c):
        return 2*G[:,i,a]*G[:,j,b]*G[:,k,c]/R**3-(H[:,i,j,a,b]*G[:,k,c]+H[:,i,k,a,c]*G[:,j,b]+H[:,j,k,b,c]*G[:,i,a])/R**2
    out=np.zeros((N,6),dtype=complex)
    for i,u in enumerate(ends):
        if u<0:continue
        j,k=[v for v in range(3) if v!=i]
        for t in range(2):
            out[:,2*u+t]=(-1)**(i+1)*(d3(i,t,j,0,k,1)-d3(i,t,j,1,k,0))
    return out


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
RNG=np.random.default_rng(399)
X=RNG.normal(size=(80,3,3))
for e in ((0,1,2),(0,2,-1)):
 a=S_fast(X,e);b=star(X,e)
 print("STARCHK",np.max(abs(a+b)),np.max(abs(a-b)),flush=True)
 assert np.max(abs(a+b))<2e-13
def density(X):
 x,z,w=X[:,0],X[:,1],X[:,2]
 def ff(A):return (A@LL.T)/np.linalg.norm(A,axis=1)[:,None]**3
 O=np.zeros((len(X),6),complex)
 a,b,c,d,e,f=[O.copy() for _ in range(6)]
 a=S_fast(X,(0,1,2)); b=S_fast(X,(0,2,-1))
 c[:,:2]=ff(x-z);c[:,2:4]=-c[:,:2]
 d[:,4:]=ff(w)
 e[:,2]=1;f[:,3]=1
 T=(x[:,0]-z[:,0]+1j*(x[:,1]-z[:,1]))**2*(w[:,0]+1j*w[:,1])**2
 return T*np.linalg.det(np.stack((a,b,c,d,e,f),axis=1))/np.linalg.norm(z,axis=1)**3

def Sym(a,b):
 return (a[:,:,None]*b[:,None,:]+b[:,:,None]*a[:,None,:])/2
def stat(X,ends,at,R):
 P=np.stack([X[:,i] if i>=0 else np.zeros_like(X[:,0]) for i in ends],axis=1)
 ds=[P[:,0]-P[:,1],P[:,0]-P[:,2],P[:,1]-P[:,2]]
 rr=np.stack([np.linalg.norm(v,axis=1) for v in ds],axis=1); sm=rr.sum(axis=1)
 i=ends.index(at);j,k=[x for x in range(3) if x!=i];Q=P[:,j]-P[:,k]
 T=Sym(R,Q)
 for j,d in enumerate(ds):
    W=(1/(rr[:,j]*sm)+1/rr[:,j]**2)
    T+=W[:,None,None]*Sym(np.cross(d,R),np.cross(d,Q))
 return ((-1)**i*4/(sm*np.prod(rr,axis=1)))[:,None,None]*T
def dot(a,b):return np.sum(a*b,axis=1)
def tr(A):return np.trace(A,axis1=1,axis2=2)
def con(A,B):return np.sum(A*B,axis=(1,2))
def proj(U,V,A,B):
 uu=dot(U,U); vv=dot(V,V); uv=dot(U,V)
 def ab(x,A,y):return np.einsum("bi,bij,bj->b",x,A,y)
 su=(ab(U,A,U)*ab(V,B,V)+ab(V,A,V)*ab(U,B,U)+4*ab(U,A,V)*ab(U,B,V))/6
 ts=(uu[:,None,None]*Sym(V,V)+vv[:,None,None]*Sym(U,U)+4*uv[:,None,None]*Sym(U,V))/6
 tt=(tr(A)[:,None,None]*B+tr(B)[:,None,None]*A+2*(A@B+B@A))/6
 ds=(uu*vv+2*uv**2)/3
 dt=(tr(A)*tr(B)+2*con(A,B))/3
 return su-6/7*con(ts,tt)+3/35*ds*dt
def density_proj(X):
    R=X[:,0]-X[:,1]; B=X[:,2];D=X[:,1]
    a=stat(X,(0,1,2),0,R);b=stat(X,(0,1,2),2,B)
    c=stat(X,(0,2,-1),0,R);d=stat(X,(0,2,-1),2,B)
    return (-16/9)*(proj(R,B,a,d)-proj(R,B,b,c))/(np.linalg.norm(R,axis=1)*np.linalg.norm(B,axis=1)*np.linalg.norm(D,axis=1))**3
cs,ws=np.polynomial.legendre.leggauss(8)
rows=[];wt=[]
for q,w in zip(cs,ws):
    s=np.sqrt(1-q*q)
    for ph in np.arange(15)*2*pi/15:
        u,v=np.cos(ph),np.sin(ph)
        rows.append([[q*u,-v,s*u],[q*v,u,s*v],[-s,0,q]]);wt.append(w/30)
rot=np.array(rows);wt=np.array(wt)
X=RNG.normal(size=(60,3,3))
Xp=np.einsum("bmi,rij->brmj",X,rot).reshape((-1,3,3))
aa=density(Xp).reshape((-1,len(wt)))@wt
bb=density_proj(X)
print("PROJCHK",np.max(abs(aa-bb)),np.max(abs(aa-bb)/(1+abs(bb))),flush=True)
assert np.max(abs(aa-bb)/(1+abs(bb)))<2e-13

C=np.conj(rot[:,:,0]+1j*rot[:,:,1])
PAIR=(C[:,:,None]*C[:,None,:]).reshape((-1,9)).T
axes=rot[:,:,2].T
def density_weight(X,a0):
    R=X[:,0]-X[:,1]; B=X[:,2];D=X[:,1]
    a=stat(X,(0,1,2),0,R);b=stat(X,(0,1,2),2,B)
    c=stat(X,(0,2,-1),0,R);d=stat(X,(0,2,-1),2,B)
    Z=(R@C.conj().T)**2*(B@C.conj().T)**2
    F=lambda A:A.reshape((-1,9))@PAIR
    d0=np.linalg.norm(D,axis=1)
    t=(D@axes)/d0[:,None]
    return -np.sum((F(a)*F(d)-F(b)*F(c))*Z*t**(2*a0)*wt[None,:],axis=1)/(np.linalg.norm(R,axis=1)*np.linalg.norm(B,axis=1)*d0)**3
assert np.max(abs(density_weight(X,0)-density_proj(X)))<3e-12

phis=np.arange(12)*2*pi/12
def cond(X,t):
    R=X[:,0]-X[:,1]; B=X[:,2];D=X[:,1]
    a=stat(X,(0,1,2),0,R);b=stat(X,(0,1,2),2,B)
    c=stat(X,(0,2,-1),0,R);d=stat(X,(0,2,-1),2,B)
    n=D/np.linalg.norm(D,axis=1)[:,None]
    aux=np.eye(3)[np.argmin(np.abs(n),axis=1)]
    q=np.cross(n,aux);q=q/np.linalg.norm(q,axis=1)[:,None];r=np.cross(n,q)
    cs=np.cos(phis)[None,:,None];ss=np.sin(phis)[None,:,None]
    radial=cs*q[:,None,:]+ss*r[:,None,:]
    tang=-ss*q[:,None,:]+cs*r[:,None,:]
    e=np.sqrt(1-t*t)*n[:,None,:]-t*radial+1j*tang
    p=np.conjugate(e)
    FF=lambda A:np.einsum('bri,bij,brj->br',p,A,p)
    z0=np.einsum('bri,bi->br',e,R)**2*np.einsum('bri,bi->br',e,B)**2
    return -np.sum((FF(a)*FF(d)-FF(b)*FF(c))*z0,axis=1)/len(phis)/(np.linalg.norm(R,axis=1)*np.linalg.norm(B,axis=1)*np.linalg.norm(D,axis=1))**3
ts,tw=np.polynomial.legendre.leggauss(7)
assert np.max(abs(sum(q*cond(X,t) for t,q in zip(ts,tw))/2-density_proj(X)))<2e-12
match=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
inc=np.zeros((len(match),3))
for j,(a,b) in enumerate(match):
    inc[j,a]=1
    if b!=3:inc[j,b]=-1
trees=np.array([T for T in combinations(range(6),3) if abs(np.linalg.det(inc[list(T),:]))>.5])
inv=np.linalg.inv(inc[trees,:])
shape=np.where(trees==4,.50,.7)
scale=gamma(shape.sum(axis=1))/gamma(4.5)*np.prod(gamma(1.5)/gamma(shape),axis=1)
lp=shape-1.5
def check(n,seed,batch=1024):
    totals=np.zeros(3,float);tot2=np.zeros(3,float);ma=np.zeros(3,float)
    Q=qmc.Sobol(13,scramble=True,seed=seed).random_base2(n)
    Q=np.clip(Q,1e-14,1-1e-14)
    for low in range(0,len(Q),batch):
        p=Q[low:low+batch]
        t=np.minimum((p[:,12]*len(trees)).astype(int),len(trees)-1)
        W=ndtri(p[:,:9]).reshape((-1,3,3)); G=gammaincinv(shape[t],p[:,9:12]); R=G/G.sum(axis=1)[:,None]
        V=W/np.linalg.norm(W,axis=2)[:,:,None]*np.sqrt(R)[:,:,None]
        X=np.einsum("bkm,bmj->bkj",inv[t],V)
        edge=np.einsum("em,bmi->bei",inc,X)
        Sq=np.sum(edge**2,axis=2)[:,trees]
        ls=np.log(Sq.sum(axis=2))
        logw=np.log(scale)-4.5*ls+np.sum(lp[None,:,:]*(np.log(Sq)-ls[:,:,None]),axis=2)
        w=np.exp(logsumexp(logw,axis=1))/len(trees)
        pre=(2*pi**4.5/gamma(4.5))/(1024*pi**3)
        val=np.stack([pre*cond(X,t).real/w for t in (0.,.5,1.)],axis=1)
        totals+=val.sum(axis=0);tot2+=(val*val).sum(axis=0);ma=np.maximum(ma,np.max(np.abs(val),axis=0))
    m=totals/len(Q)
    print("QSTAR",n,seed,m,np.sqrt(np.maximum(0,tot2/len(Q)-m.real**2)/len(Q)),ma,flush=True)
for n in (15,17,19):
 for k in (0,1,2):check(n,k)

