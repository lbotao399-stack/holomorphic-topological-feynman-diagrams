from itertools import product
import numpy as np
from numpy.polynomial.legendre import leggauss

def face_sum(A,L,eps,n=56,lower=False,p=0,bulk=False,central=-1,long1=1,long2=1):
    w=2*A/np.sqrt(L)
    d=eps/L
    k=p*np.sqrt(L)
    half=k/2
    odd=central*long1*long2==-1
    def pr(z): return z.imag if odd else z.real
    gl,wl=leggauss(n)
    def quad(parts,power=1):
        X=[]; W=[]
        for lo,hi in zip(parts,parts[1:]):
            u=(1+gl)/2
            X.extend(lo+(hi-lo)*u**power)
            W.extend(wl/2*(hi-lo)*power*u**(power-1))
        return np.asarray(X),np.asarray(W)
    t,wt=quad([2*d,1+d,2],3)
    b0,wb=quad([d,1],3)
    a,wa=quad([2*d,1+d] if lower else [1+d,2])
    fixed=d if lower else 1
    def width(x):
        return np.maximum(0,np.minimum(1-d/x,1/x)-np.maximum(d/x,1-1/x))
    def base(X,Y,b):
        D=X*Y+b*(X+Y)
        ss=np.sqrt(D)
        out=[]
        for sg,ta in product((-1,1),repeat=2):
            a1=w*(sg==-1)
            a2=w*(ta==-1)
            l1=((Y+b)*a1+sg*b*a2-1j*half*sg*b*Y)/D
            l2=(sg*b*a1+(X+b)*a2+1j*half*b*X)/D
            E=a1*l1.real+a2*l2.real
            Q=D/(X*b*Y)
            ubar=(w/2)*(sg/X+ta/Y+1/b)/Q
            ex=-E-half*half/Q+1j*k*ubar
            f=np.exp(ex)
            wt=ta*(long1 if sg==-1 else 1)*(long2 if ta==-1 else 1)
            z=l1-sg*l2+1j*half*sg
            out.append((
               wt*(f*l1*l2/ss-f*sg*b/(2*D*ss)),
               wt*(-sg*f*l1*z/ss+f*sg*Y/(2*D*ss)),
               wt*(-f*l2*z/ss-f*sg*X/(2*D*ss))))
        return D,tuple(pr(np.sum(np.stack([a[i] for a in out]),axis=0)) for i in range(3))
    if bulk:
        X,Y,bt=np.ix_(t,t,b0)
        D=X*Y+bt*(X+Y)
        Q=D/(X*bt*Y)
        W=np.zeros_like(D)
        a=w/2
        for sg,ta in product((-1,1),repeat=2):
            a1=w*(sg==-1)
            a2=w*(ta==-1)
            E=((Y+bt)*a1*a1+2*sg*bt*a1*a2+(X+bt)*a2*a2)/D
            ubar=a*(sg/X+ta/Y+1/bt)/Q
            mu=ubar+1j*k/(2*Q)
            z1,z2,z3=a-sg*mu,a-mu,a-ta*mu
            moment=z1*z2*z3+(sg*z3+sg*ta*z2+ta*z1)/(2*Q)
            W+=pr((long1 if sg==-1 else 1)*(long2 if ta==-1 else 1)*1j*k*np.exp(-E-k*k/(4*Q)+1j*k*ubar)*moment/(2*X*bt*Y*np.sqrt(D)))
        return np.einsum('i,j,k,ijk->',wt*width(t),wt*width(t),wb,6*X*Y/D*W)
    def integrate(A,*weights):
        return np.einsum({2:"i,j,ij->",3:"i,j,k,ijk->"}[len(weights)],*weights,A)
    D,(RXY,RXb,RYb)=base(t[:,None],t[None,:],fixed)
    central=integrate(6*t[:,None]*t[None,:]/D*RXY,wt*width(t),wt*width(t))
    X,Y,bq=np.ix_(a,t,b0)
    D,(RXY,RXb,RYb)=base(X,Y,bq)
    xpair=0
    for j in (0,1):
        h1=2*(fixed if j==0 else X-fixed)+bq
        h2=-bq-1.5*Y
        l1=((Y+bq)*h1+bq*h2)/D
        l2=(bq*h1+(X+bq)*h2)/D
        HX=-3*Y/D*(j*2-l1)
        Hb=-3*Y/D*(l2-l1+1)
        xpair+=(-1)**j*integrate(HX*RYb+Hb*RXY,wa,wt*width(t),wb)
    X,Y,bq=np.ix_(t,a,b0)
    D,(RXY,RXb,RYb)=base(X,Y,bq)
    ypair=0
    for j in (0,1):
        h1=X+bq
        h2=-bq-3*(fixed if j==0 else Y-fixed)
        l1=((Y+bq)*h1+bq*h2)/D
        l2=(bq*h1+(X+bq)*h2)/D
        HY=-2*X/D*(-j*3-l2)
        Hb=-2*X/D*(-1+l1-l2)
        ypair-=(-1)**j*integrate(-HY*RXb+Hb*RXY,wt*width(t),wa,wb)
    return np.array([central,xpair,ypair])



from scipy.integrate import quad
for m in (2,3,4):
    for theta in (-1,1):
        for u0 in (.2,.7,1.3,2.):
            a,c=1-u0,1+u0
            def radial(s):
                f=a/np.sqrt(a*a+s)
                g=c/np.sqrt(c*c+s)
                C=(a/(a*a+s)**1.5+theta*c/(c*c+s)**1.5)/2
                return (f+theta*g)**m*C
            direct=quad(radial,0,np.inf,epsabs=1e-11)[0]
            scalar=(np.sign(a)+theta)**(m+1)/(m+1)
            assert abs(direct-scalar)<1e-9
print("24 independent radial checks of the compact step and exterior step.")

for bc in ((-1,1,1),(1,-1,-1)):
    for eps in (.02,.005):
        kw=dict(zip(('central','long1','long2'),bc))
        lo=face_sum(.3,1,eps,76,True,.8,**kw).sum()
        up=face_sum(.3,1,eps,76,False,.8,**kw).sum()
        wd=face_sum(.3,1,eps,76,p=.8,bulk=True,**kw)
        assert abs(lo-up+wd)<3e-6,(bc,eps,lo,up,wd)
        print("Mixed Ward case",bc,"eps",eps,"lower/upper/bulk",lo,up,wd,"residual",abs(lo-up+wd))
for L in (1,4,16):
    for bc in ((-1,1,1),(1,-1,-1)):
        kw=dict(zip(('central','long1','long2'),bc))
        up=face_sum(.3,L,0,68,p=.8,**kw).sum()
        wd=face_sum(.3,L,0,68,p=.8,bulk=True,**kw)
        ref=-8*np.pi*(np.sin(.24) if bc[0]==-1 else np.cos(.24))
        print("Mixed UV L",L,"case",bc,"estimate",up-wd,"IR target",ref)
kw=dict(central=1,long1=-1,long2=-1)
A0=face_sum(0,1,0,100,p=.8,**kw).sum()-face_sum(0,1,0,100,p=.8,bulk=True,**kw)
print("Homogeneous mixed UV baseline numerical/exact:",A0,-8*np.pi)
assert abs(A0+8*np.pi)<.01
