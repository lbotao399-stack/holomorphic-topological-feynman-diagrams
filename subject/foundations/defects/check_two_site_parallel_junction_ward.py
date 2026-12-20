"""Exact local and direct finite-box two-site Ward verification for rank two."""
from itertools import combinations, product
import sympy as S
import numpy as np
from numpy.polynomial.legendre import leggauss

A=S.Rational(2,3)
p=S.Rational(3,5)
q=S.Rational(4,7)
for sig,tau in product((-1,1),repeat=2):
    G=S.Matrix([[-1,0],[0,-1],[-sig,1],[-tau,0]])
    h=A*S.Matrix([1,1,0,1])
    src=S.Matrix([p,q])
    for time in ((2,3,5,7),(S.Rational(1,3),S.Rational(3,5),S.Rational(4,7),S.Rational(5,8)),(1,1,1,1)):
        W=S.diag(*[1/S.sympify(t) for t in time])
        Ai=(G.T*W*G).inv()
        u=Ai*(-G.T*W*h+S.I*src/2)
        J=W*(h+G*u)
        V=W*G*Ai*G.T*W/2
        def der(i,j,k):
            det=G.row_join(S.eye(4)[:,[i,j]]).det()
            Di=2*V[i,k]*J[k]-(J[k]/time[k] if i==k else 0)
            Dj=2*V[j,k]*J[k]-(J[k]/time[k] if j==k else 0)
            Dv=2*V[i,k]*V[k,j]-(V[k,j]/time[k] if i==k else 0)-(V[i,k]/time[k] if j==k else 0)
            Dlog=J[k]**2-S.S.One/(2*time[k])+V[k,k]
            return det*(Di*J[j]+J[i]*Dj+Dv+Dlog*(J[i]*J[j]+V[i,j]))
        for k in range(4):
            i,j,l=[e for e in range(4) if e!=k]
            lhs=der(j,l,i)-der(i,l,j)+der(i,j,l)
            moment=J[i]*J[j]*J[l]+V[i,j]*J[l]+V[i,l]*J[j]+V[j,l]*J[i]
            rhs=(-1)**(k+3)*S.I*(-q*G[k,0]+p*G[k,1])*moment/2
            assert S.simplify(lhs-rhs)==0,(sig,tau,time,k)
print("48 exact independent dense-Gaussian derivatives verify the two-site Ward identity.")

pairs=list(combinations(range(4),2))
detmarks={}
for sg,ta in product((-1,1),repeat=2):
    G=S.Matrix([[-1,0],[0,-1],[-sg,1],[-ta,0]])
    detmarks[sg,ta]={ij:float(G.row_join(S.eye(4)[:,list(ij)]).det()) for ij in pairs}

def finite(A,p,q,eps,L,n=16,bulk=False,lower=False):
    g,w=leggauss(n)
    l0,l1,l2= -1,2,3
    def grid(parts):
        t=[]; wt=[]
        for lo,hi in zip(parts,parts[1:]):
            t.extend((hi+lo)/2+(hi-lo)*g/2)
            wt.extend(w*(hi-lo)/2)
        return np.asarray(t),np.asarray(wt)
    T,WT=grid((eps,L))
    Y,WY=grid((2*eps,L+eps,2*L))
    def width(Y):
        return np.maximum(0,np.minimum(1-eps/Y,L/Y)-np.maximum(eps/Y,1-L/Y))
    def hol(b,a,d,Y,s):
        X=a+d
        D=X*Y+b*(X+Y)
        h1=l1*a-l0*b
        h2=l2*Y*s-l0*b
        l_1=((Y+b)*h1-b*h2)/D
        l_2=(-b*h1+(X+b)*h2)/D
        return D,(-l0-l_1-l_2,l1-l_1,-l_1,0),(-l0-l_1-l_2,0,0,-l_2)
    def real(b,a,d,Y,der=False):
        shape=np.broadcast(b,a,d,Y).shape
        keys=list(range(4)) if der else pairs
        out={i:np.zeros(shape) for i in keys}
        inv=[1/b,1/a,1/d,1/Y]
        for sigma,tau in product((-1,1),repeat=2):
            GS=[(-1,0),(0,-1),(-sigma,1),(-tau,0)]
            P=1/b+1/d+1/Y
            Q=1/a+1/d
            R=-sigma/d
            det=P*Q-R*R
            U=b*a*d*Y*det
            V={}
            for i,j in pairs:
                gu,gx=GS[i]; hu,hx=GS[j]
                V[i,j]=(gu*(Q*hu-R*hx)+gx*(P*hx-R*hu))*inv[i]*inv[j]/(2*det)
            for qq in (q,-q):
                f0=A/b+tau*A/Y+1j*p/2
                f1=A/a+1j*qq/2
                u=(Q*f0-R*f1)/det
                x=(P*f1-R*f0)/det
                phi=np.exp(-A*A*(1/b+1/a+1/Y)+f0*u+f1*x)/np.sqrt(U)
                J=[(A-u)/b,(A-x)/a,(x-sigma*u)/d,(A-tau*u)/Y]
                if der:
                    for k in keys:
                        i,j,l=[e for e in range(4) if e!=k]
                        mom=J[i]*J[j]*J[l]+V[i,j]*J[l]+V[i,l]*J[j]+V[j,l]*J[i]
                        out[k]+=(((-1)**(k+3)*1j*(-qq*GS[k][0]+p*GS[k][1])/2)*mom*phi).real/2
                else:
                    for i,j in pairs:
                        out[i,j]+=(detmarks[sigma,tau][i,j]*(J[i]*J[j]+V[i,j])*phi).real/2
        return out
    def integ(v,*ws):
        return np.einsum({3:"i,j,k,ijk->",4:"i,j,k,l,ijkl->"}[len(ws)],*ws,v)
    if bulk:
        b,a,d,Yq=np.ix_(T,T,T,Y)
        D,h,_=hol(b,a,d,Yq,.5)
        dR=real(b,a,d,Yq,True)
        # Original time orientation is negative with Y,s as last pair.
        form=l2*Yq/D*sum(((-1)**k)*h[k]*dR[k] for k in range(3))
        return integ(form,WT,WT,WT,WY*width(Y))
    fixed=eps if lower else L
    out=[]
    # First three faces: H contributes its ds slot, the real form is basic.
    u=np.ix_(T,T,Y)
    for k in range(3):
        args=list(u[:2]); args.insert(k,fixed); args.append(u[2])
        b,a,d,Yq=args
        D,h,_=hol(b,a,d,Yq,.5)
        R=real(*args)
        ints=[i for i in range(4) if i!=k]
        form=0
        for j,i in enumerate(ints):
            pair=tuple(t for t in ints if t!=i)
            form+=(-1)**j*(l2*Yq/D*h[i])*R[pair]
        out.append((-1)**(k+1)*integ(form,WT,WT,WY*width(Y)))
    # Final two faces: either c or e is fixed, so s=c/Y is prescribed.
    Y, WY=grid((2*eps,L+eps) if lower else (L+eps,2*L))
    b,a,d,Yq=np.ix_(T,T,T,Y)
    for k in (0,1):
        s=fixed/Yq if k==0 else 1-fixed/Yq
        D,h,j0=hol(b,a,d,Yq,s)
        j=list(j0); j[3]+=l2*k
        R=real(b,a,d,Yq)
        form=0
        for i,l in pairs:
            pair=tuple(t for t in range(4) if t not in (i,l))
            form+=(-1)**(i+l-1)*(h[i]*j[l]-j[i]*h[l])/D*R[pair]
        out.append((-1)**(k+1)*integ(form,WT,WT,WT,WY))
    return np.asarray(out).sum()

for eps,p0,q0 in ((.16,.8,.6),(.12,1.2,.5),(.08,.6,1.1),(.19,.9,0)):
    args=(.42,p0,q0,eps,1.)
    lo=finite(*args,n=18,lower=True)
    up=finite(*args,n=18)
    wd=finite(*args,n=18,bulk=True)
    residual=abs(lo-up+wd)
    assert residual<2e-7,(args,lo,up,wd)
    print("p=%g q=%g eps=%g: lower=%+.10g upper=%+.10g bulk=%+.10g residual=%.3g"%(p0,q0,eps,lo,up,wd,residual))

one=(finite(.3,.8,0,.02,1.,n=22,lower=True),finite(.3,.8,0,.02,1.,n=22),finite(.3,.8,0,.02,1.,n=22,bulk=True))
assert max(abs(a-b) for a,b in zip(one,(-1.04980637,-1.02685566,.02295071)))<2e-7
print("One-site overlap in common orientation:",one)
