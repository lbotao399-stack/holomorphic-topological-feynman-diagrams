from itertools import combinations, product
import sympy as S
import numpy as np
from numpy.polynomial.legendre import leggauss

# Verify the actual four-orbit prefactors on the oriented five-edge graph.
edges=((0,1),(2,0),(0,3),(1,2),(3,2))
# In this verification vertex 2 is u and vertex 1 is x.
for eta_a,eta_b,eta_d,thetaY in product((-1,1),repeat=4):
    bc=(eta_a,eta_b,thetaY,eta_d,thetaY)
    fx=eta_a*eta_d
    gu=eta_b*eta_d*thetaY
    for sig,ta in product((-1,1),repeat=2):
        rep=(1,1,1,sig,ta)
        for x,u,y in product((-1,1),repeat=3):
            q=(1,x,u,y)
            changed=[rep[i]*q[a]*q[b] for i,(a,b) in enumerate(edges)]
            want=eta_d**int(sig==-1)*thetaY**int(ta==-1)
            got=np.prod([bc[i] for i,s in enumerate(changed) if s==-1],initial=1)
            got*=fx**int(x==-1)*gu**int(u==-1)
            assert got==want
print("512 exact mixed two-site gauge/parity weight checks.")
# At A=0 and no normal source, dense real covariance slots.
T=S.diag(1,2,3,4)
W=T.inv()
pairs=list(combinations(range(4),2))
for thetaX,thetaY in product((-1,1),repeat=2):
    out={ij:S.S.Zero for ij in pairs}
    for sig,ta in product((-1,1),repeat=2):
        G=S.Matrix([[-1,0],[0,-1],[-sig,1],[-ta,0]])
        Ai=(G.T*W*G).inv()
        V=W*G*Ai*G.T*W/2
        U=S.prod(T.diagonal())/Ai.det()
        weight=thetaX**int(sig==-1)*thetaY**int(ta==-1)
        for ij in pairs:
            sign=G.row_join(S.eye(4)[:,list(ij)]).det()
            out[ij]+=weight*sign*V[ij[0],ij[1]]/S.sqrt(U)
    if (thetaX,thetaY)!=(-1,-1):
        assert all(S.simplify(v)==0 for v in out.values()),(thetaX,thetaY,out)
    else:
        assert any(S.simplify(v)!=0 for v in out.values())
print("Exact zero-anchor covariance cancellation in three even-even classes; the fourth survives.")

pairs=list(combinations(range(4),2))
detmarks={}
for sg,ta in product((-1,1),repeat=2):
    G=S.Matrix([[-1,0],[0,-1],[-sg,1],[-ta,0]])
    detmarks[sg,ta]={ij:float(G.row_join(S.eye(4)[:,list(ij)]).det()) for ij in pairs}

def finite(A,p,q,eps,L,n=16,bulk=False,lower=False,bc=(1,1,1,1)):
    eta_a,eta_b,eta_d,thetaY=bc
    rx=eta_a*eta_d
    ru=eta_b*eta_d*thetaY
    def proj(z): return z.real if rx*ru==1 else z.imag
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
            weight=eta_d**int(sigma==-1)*thetaY**int(tau==-1)
            for jcase,qq in enumerate((q,-q)):
                wgt=weight*(rx if jcase else 1)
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
                        out[k]+=wgt*proj(((-1)**(k+3)*1j*(-qq*GS[k][0]+p*GS[k][1])/2)*mom*phi)/2
                else:
                    for i,j in pairs:
                        out[i,j]+=wgt*proj(detmarks[sigma,tau][i,j]*(J[i]*J[j]+V[i,j])*phi)/2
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


cases=[((-1,-1,-1,-1),.8,.5),((-1,-1,1,-1),.7,.7),((-1,1,1,-1),.6,.9),((-1,1,-1,-1),.8,.8)]
for bc,p,q in cases:
    args=(.37,p,q,.14,1.)
    lo=finite(*args,n=16,lower=True,bc=bc)
    up=finite(*args,n=16,bc=bc)
    wd=finite(*args,n=16,bulk=True,bc=bc)
    assert abs(lo-up+wd)<2e-7,(bc,lo,up,wd)
    print("Mixed source boxes",bc,"p,q",p,q,"lower upper bulk",lo,up,wd,"residual",abs(lo-up+wd))
for bc in ((-1,-1,-1,-1),(-1,1,-1,-1)):
    for A0 in (0.,.03,.1):
        args=(A0,.8,.7,0.,1.)
        up=finite(*args,n=24,bc=bc)
        wd=finite(*args,n=24,bulk=True,bc=bc)
        print("UV cutoff-limit quadrature at L=1",bc,"A",A0,"total",up-wd)
