from itertools import product
edges=((0,1),(2,0),(0,3),(1,2),(3,2))
for sig,tau in product((-1,1),repeat=2):
    rep=(1,1,1,sig,tau)
    for a,b,c in product((-1,1),repeat=3):
        q=(1,a,b,c)
        changed=tuple(s*q[i]*q[j] for s,(i,j) in zip(rep,edges))
        prod=lambda x: __import__('math').prod(x)
        assert prod(changed)*prod(q[i] for i,j in edges)*prod(q[1:])*q[2] == prod(rep)
print("All 32 exact Dirichlet switch factors, including the odd junction source.")

from itertools import product
import numpy as np
from numpy.polynomial.legendre import leggauss

def face_sum(A,L,eps,n=56,lower=False,p=0,bulk=False):
    w=2*A/np.sqrt(L)
    d=eps/L
    k=p*np.sqrt(L)
    half=k/2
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
            fminus=np.expm1(ex)
            z=l1-sg*l2+1j*half*sg
            out.append((
               sg*(f*l1*l2/ss-fminus*sg*b/(2*D*ss)),
               sg*(-sg*f*l1*z/ss+fminus*sg*Y/(2*D*ss)),
               sg*(-f*l2*z/ss-fminus*sg*X/(2*D*ss))))
        return D,tuple(np.sum(np.stack([a[i] for a in out]),axis=0).imag for i in range(3))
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
            W+=(sg*ta*1j*k*np.exp(-E-k*k/(4*Q)+1j*k*ubar)*moment/(2*X*bt*Y*np.sqrt(D))).imag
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


for p in (.8,2.):
    for eps in (.02,.005):
        lo=face_sum(.3,1,eps,76,True,p).sum()
        up=face_sum(.3,1,eps,76,False,p).sum()
        wd=face_sum(.3,1,eps,76,p=p,bulk=True)
        assert abs(lo-up+wd)<3e-6,(p,eps,lo,up,wd)
        print("Dirichlet Ward p=%g eps=%g: lower=%+.8f upper=%+.8f bulk=%+.8f residual=%.2g"%(p,eps,lo,up,wd,abs(lo-up+wd)))
for L in (1,4,16):
    up=face_sum(.3,L,0,72,p=.8).sum()
    wd=face_sum(.3,L,0,72,p=.8,bulk=True)
    print("Dirichlet UV followed at L=%g: total=%+.8f upper=%+.8f bulk=%+.8f"%(L,up-wd,up,wd))

"""Independent radial and Fourier checks for the projected Dirichlet kernel."""
import numpy as np
from scipy.integrate import quad
from scipy.special import sici

def ker(x):
    if x == 0: return 0.
    if x == 1: return 1/3
    R=abs(1-x)
    S=1+x
    dd=4*x
    q=dd**.5
    an=np.sign(1-x)
    return -(2/3)*(1+an)+2/dd*(an*S*S*(1-R*np.arctan(q/R)/q)+R*R*(S*np.arctanh(q/S)/q-1))
def nested(u):
    a,c=1-u,1+u
    def f(s):
        m=a/np.sqrt(a*a+s)-c/np.sqrt(c*c+s)
        co=(a/(a*a+s)**1.5+c/(c*c+s)**1.5)/2
        return m*m*co
    return quad(f,0,np.inf,epsabs=1e-11,epsrel=1e-11)[0]
for x in (.01,.1,.5,.99,1.01,1.5,2.,8.,20.):
    assert abs(ker(x)-nested(x))<5e-10,(x,ker(x),nested(x))
print("9 independent radial checks against the elementary Dirichlet scalar.")
for x in (10.,20.,40.,80.,160.):
    print("u=%g: u k_D(u)=%+.10f"%(x,ker(x)*x))

def imag_amplitude(p):
    U=80
    c=-32/15
    integ=sum(quad(ker,a,b,weight='cos',wvar=p,epsabs=1e-11,epsrel=1e-11)[0] for a,b in ((0,1),(1,2),(2,10),(10,U)))
    tail=-c*sici(p*U)[1]
    return -np.pi*p*(integ+tail)/2
for p in (.24,.1,.01,.001,.0001):
    v=imag_amplitude(p)
    print("pA=%g: imaginary coefficient=%+.12g; /vlog(1/v)=%+.8f"%(p,v,v/(p*np.log(1/p))))
print("Predicted small coefficient =",16*np.pi/15)
for p in (10,20,40,80,160):
    got=imag_amplitude(p)
    lead=-(4*np.pi/3)*np.sin(p)
    print("large pA=%g: imag=%+.8f leading=%+.8f difference=%+.6g"%(p,got,lead,got-lead))
