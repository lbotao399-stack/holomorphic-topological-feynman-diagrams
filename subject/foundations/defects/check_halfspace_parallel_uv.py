"""Check literal image-graph factorization for the parallel half-space family."""
import itertools
import math

import mpmath as mp
import numpy as np


def incidence(lengths):
    N=sum(lengths)
    B=np.zeros((N,N-len(lengths)+2))
    A=0; end=B.shape[1]-1
    v=1; e=0
    branches=[]
    for n in lengths:
        vs=[A]+list(range(v,v+n-1))+[end]
        branches.append(list(range(e,e+n)))
        for j in range(n):
            B[e+j,vs[j]]=1
            B[e+j,vs[j+1]]=-1
        v+=n-1; e+=n
    return B,branches


def gaussian(B,t,fixed,source,power):
    V=B[:,1:-1]; F=B[:,[0,-1]]
    Lbb=V.T@(V/t[:,None])
    Lbf=V.T@(F/t[:,None])
    Lff=F.T@(F/t[:,None])
    E=-np.linalg.solve(Lbb,Lbf)
    S=Lff+Lbf.T@E
    Az=np.linalg.solve(Lbb,source)
    J=(V@(E@np.conj(fixed)+Az)+F@np.conj(fixed))/t
    phi=source@(E@fixed)-np.conj(fixed)@S@fixed
    if power==0.5:
        phi+=source@(E@fixed)+source@Az
    return V,J,np.exp(phi)/(math.prod(t)*np.linalg.det(Lbb))**power


def minor(V,J,chosen):
    X=np.zeros((V.shape[0],len(chosen)),dtype=complex)
    for j,e in enumerate(chosen):
        X[e,j]=-J[e]
    return np.linalg.det(np.column_stack([V,X]))


def literal(lengths,t,lam,kappa,omitted,eta):
    B,branches=incidence(lengths); N=len(t); P=len(lengths); free=N-P
    use=[j for j in range(N) if j!=omitted]
    if len(use)!=2*P:
        return 0j
    vh,jh,zh=gaussian(B,t,np.array([0.,0.]),np.asarray(lam),1)
    comb=[]
    for ids in itertools.combinations(range(len(use)),P):
        left=[use[i] for i in ids]
        right=[e for e in use if e not in left]
        comb.append(((-1)**(sum(ids)-P*(P-1)//2)*minor(vh,jh,left),right))
    full=0j
    for signs in itertools.product((-1,1),repeat=N):
        sig=B.copy()
        for e,s in enumerate(signs):
            sig[e]*=np.where(sig[e]<0,s,1)
        vr,jr,zr=gaussian(sig,t,np.array([1.,0.5]),1j*np.asarray(kappa),0.5)
        wt=math.prod(eta[b] for b,es in enumerate(branches) for e in es if signs[e]<0)
        full+=wt*zr*sum(c*minor(vr,jr,right) for c,right in comb)
    return (-1)**(N*(N-1)//2+P*free)*zh*full/2**free


def main():
    for P in (2,3):
        lengths=[3]+[2]*(P-1)
        t=np.array([((2*j+1)**2%13+5)/8 for j in range(sum(lengths))])
        eta=[1]*P
        lam=[0,1]+[1]*(P-1)
        kappa=[math.pi,0]+[0]*(P-1)
        volume=math.prod(literal([2],t[3+2*j:5+2*j],[1],[0],None,[1])
                         for j in range(P-1))
        errors=[]
        for omit in range(sum(lengths)):
            r=literal(lengths,t,lam,kappa,omit,eta)
            pred=((-1)**math.comb(P-1,2)*literal([3],t[:3],[0,1],
                   [math.pi,0],omit,[1])*volume if omit<3 else 0j)
            errors.append(abs(r-pred))
        print(P-1,"loops:",len(errors),"pointwise literal-image factorization checks;",
              "max absolute discrepancy",max(errors))
        assert max(errors)<2e-12

    mp.mp.dps=40
    for R in (mp.mpf("0.5"),mp.mpf("1.5")):
        f=lambda p: mp.exp(-2*mp.pi*R*mp.sqrt(p*(1-p)))*mp.cos(2*mp.pi*R*p)
        val=mp.quad(f,[0,0.5,1])
        assert abs(val)<mp.mpf("1e-37")
        vol=R*mp.quad(lambda s:mp.exp(-R*R/s)*s**(-mp.mpf("1.5")),[0,1,mp.inf])
        assert abs(vol-mp.sqrt(mp.pi))<mp.mpf("1e-19")
    print("Both signed endpoint channels pass the angular antisymmetry and volume tests.")
    for P in (1,2,3,4):
        val=(-1)**math.comb(P,2)*(2*mp.sqrt(mp.pi))**P
        print("K",P-1,"loops =",mp.nstr(val,24))


if __name__=="__main__":
    main()
