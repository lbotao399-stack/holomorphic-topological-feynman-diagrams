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

def face_sum(A,L,eps,n=72,lower=False):
    w=2*A/np.sqrt(L)
    d=eps/L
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
            l1=((Y+b)*a1+sg*b*a2)/D
            l2=(sg*b*a1+(X+b)*a2)/D
            E=a1*l1+a2*l2
            f=np.exp(-E)
            fminus=np.expm1(-E)
            z=l1-sg*l2
            out.append((
               ta*(f*l1*l2/ss-fminus*sg*b/(2*D*ss)),
               ta*(-sg*f*l1*z/ss+fminus*sg*Y/(2*D*ss)),
               ta*(-f*l2*z/ss-fminus*sg*X/(2*D*ss))))
        return D,tuple(np.sum(np.stack([a[i] for a in out]),axis=0) for i in range(3))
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

checks=[]
for A,L in [(0,1),(.2,1),(.5,1),(1,1),(2,1),(.5,4),(.5,16),(.1,1),(.02,1),(.005,1)]:
    V=face_sum(A,L,0,72)
    higher=face_sum(A,L,0,96)
    assert np.linalg.norm(V-higher)<.004,(A,L,V,higher)
    checks.append((A,L,float(higher.sum())))
print("Upper-face numerical fluxes, lambda=(2,-1,3), approached UV:")
for item in checks:
    print("A=%g L=%g: %+.9f"%item)
assert abs(checks[1][2])>.1
assert abs(checks[-1][2]) < abs(checks[-2][2])
for ratio in (.02,.005,.001):
    U=face_sum(.2,1,ratio,96)
    Q=face_sum(.2,1,ratio,96,lower=True)
    assert abs(U.sum()-Q.sum())<2e-6,(ratio,U,Q)
    print("Finite epsilon/L=%g at A=.2,L=1: %+.9f; upper/lower mismatch %.3g"%(ratio,U.sum(),abs(U.sum()-Q.sum())))
