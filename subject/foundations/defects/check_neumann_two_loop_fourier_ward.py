"""Exact complex Gaussian check of the signed three-branch Ward derivative."""
import sympy as S
from itertools import combinations,product

X,Y,b=S.symbols('X Y b', positive=True)
coords=(X,Y,b)
D=X*Y+b*(X+Y)
A=S.Rational(2,3)
p=S.Rational(3,5)
Q=1/X+1/Y+1/b
for sig,tau in product((-1,1),repeat=2):
    M=S.Matrix([[X+b,-sig*b],[-sig*b,Y+b]])
    z=S.Matrix([A*(1-sig),A*(1-tau)])
    ell=M.inv()*(z+S.I*p*b*S.Matrix([-sig,1])/2)
    E=(z.T*M.inv()*z)[0]
    ubar=A*(sig/X+tau/Y+1/b)/Q
    phase=-E-p*p/(4*Q)+S.I*p*ubar
    uv=-sig*b/(X+b)
    vv=(Y+b)/(X+b)
    W={}
    for i,j in combinations(range(3),2):
        mean=S.sqrt(D)*(S.diff(ell[0],coords[i])*S.diff(ell[1],coords[j])-S.diff(ell[0],coords[j])*S.diff(ell[1],coords[i]))
        cov=-(S.diff(uv,coords[i])*S.diff(vv,coords[j])-S.diff(uv,coords[j])*S.diff(vv,coords[i]))/(2*(D/(X+b)**2)**S.Rational(3,2))
        W[i,j]=S.factor(S.simplify(mean+cov))
    m=ubar+S.I*p/(2*Q)
    z1=A-sig*m
    z2=A-m
    z3=A-tau*m
    gauss=z1*z2*z3+(sig*z3+sig*tau*z2+tau*z1)/(2*Q)
    ward=tau*S.I*p*gauss/(2*X*b*Y*S.sqrt(D))
    for vals in ((2,3,5),(S.Rational(2,3),S.Rational(3,4),S.Rational(4,5))):
        sub=dict(zip(coords,vals))
        lhs=(S.diff(W[1,2],X)-S.diff(W[0,2],Y)+S.diff(W[0,1],b)).subs(sub)
        lhs+=(S.diff(phase,X)*W[1,2]-S.diff(phase,Y)*W[0,2]+S.diff(phase,b)*W[0,1]).subs(sub)
        assert S.simplify(lhs-ward.subs(sub))==0,(sig,tau,vals,S.simplify(lhs-ward.subs(sub)))
print("8 exact complex Gaussian compensator checks, including ordered Ward sign.")

"""Closedness and upper split Jacobians for the compensated Neumann chain."""
import sympy as S
from itertools import product,combinations
X,Y,b,w=S.symbols("X Y b w",positive=True)
d=(X,Y,b)
D=X*Y+b*(X+Y)
ij=list(combinations(range(3),2))
for sig,tau in product((-1,1),repeat=2):
    M=S.Matrix([[X+b,-sig*b],[-sig*b,Y+b]])
    V=S.Matrix([w if sig==-1 else 0,w if tau==-1 else 0])
    el=M.inv()*V
    E=(V.T*el)[0]
    du=-sig*b/(X+b)
    vv=(Y+b)/(X+b)
    R={}
    for i,j in ij:
        mean=S.sqrt(D)*(S.diff(el[0],d[i])*S.diff(el[1],d[j])-S.diff(el[0],d[j])*S.diff(el[1],d[i]))
        cov=-(S.diff(du,d[i])*S.diff(vv,d[j])-S.diff(du,d[j])*S.diff(vv,d[i]))/(2*(D/(X+b)**2)**S.Rational(3,2))
        R[i,j]=S.factor(S.simplify(mean+cov))
    c=S.diff(R[1,2],X)-S.diff(R[0,2],Y)+S.diff(R[0,1],b)
    ph=S.diff(E,X)*R[1,2]-S.diff(E,Y)*R[0,2]+S.diff(E,b)*R[0,1]
    assert S.simplify(c-ph)==0, (sig,tau,S.factor(c-ph))
print("Closedness verified symbolically for every signed representative.")

s=S.symbols("s")
lam=S.Matrix([2,-1,3])
H=S.Matrix([[X+b,-b],[-b,Y+b]])
for j in (0,1):
    Xr = S.S.One if j==0 else X-1
    el=H.inv()*S.Matrix([lam[0]*Xr-lam[1]*b,lam[1]*b-lam[2]*Y*s])
    for a,coef in [(X,j*lam[0]-el[0]),(b,el[1]-el[0]-lam[1]),(Y,0)]:
        got=S.det(S.Matrix.hstack(el.diff(a),el.diff(s)))
        assert S.simplify(got+lam[2]*Y*coef/D)==0
    assert S.simplify((H*el)[0]-(lam[0]*Xr-lam[1]*b))==0
print("Six exact upper split-coordinate derivative comparisons passed.")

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
               ta*(f*l1*l2/ss-fminus*sg*b/(2*D*ss)),
               ta*(-sg*f*l1*z/ss+fminus*sg*Y/(2*D*ss)),
               ta*(-f*l2*z/ss-fminus*sg*X/(2*D*ss))))
        return D,tuple(np.sum(np.stack([a[i] for a in out]),axis=0).real for i in range(3))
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
            W+=(1j*k*np.exp(-E-k*k/(4*Q)+1j*k*ubar)*moment/(2*X*bt*Y*np.sqrt(D))).real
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
        print("Fourier Ward p=%g eps=%g: lower=%+.8f upper=%+.8f bulk=%+.8f residual=%.2g"%(p,eps,lo,up,wd,abs(lo-up+wd)))
for L in (1,4,16):
    up=face_sum(.3,L,0,72,p=.8).sum()
    wd=face_sum(.3,L,0,72,p=.8,bulk=True)
    print("UV followed at L=%g: total=%+.8f upper=%+.8f bulk=%+.8f"%(L,up-wd,up,wd))
