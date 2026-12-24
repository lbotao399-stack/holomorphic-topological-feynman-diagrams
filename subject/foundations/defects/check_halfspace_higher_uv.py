"""Check higher holomorphic dimension half-space parallel-path UV formulas."""
import itertools
import math
import mpmath as mp
import numpy as np


def incidence(lengths):
    N=sum(lengths); P=len(lengths)
    B=np.zeros((N,N-P+2)); end=B.shape[1]-1
    v=1; e=0; branches=[]
    for n in lengths:
        vs=[0]+list(range(v,v+n-1))+[end]
        branches.append(list(range(e,e+n)))
        for j in range(n):
            B[e+j,vs[j]]=1;B[e+j,vs[j+1]]=-1
        v+=n-1;e+=n
    return B,branches


def gauss(B,t,fixed,source,power):
    V=B[:,1:-1];F=B[:,[0,-1]]
    K=V.T @ (V/t[:,None]); Lbf=V.T @ (F/t[:,None]);Lff=F.T @ (F/t[:,None])
    E=-np.linalg.solve(K,Lbf); S=Lff+Lbf.T@E; shift=np.linalg.solve(K,source)
    J=(V@(E@fixed+shift)+F@fixed)/t
    phi=source@(E@fixed)-fixed@S@fixed
    if power==0.5:
        phi+=source@(E@fixed)+source@shift
    return J,np.exp(phi)/(np.linalg.det(K)*math.prod(t))**power


def coeff(V,J,choice):
    X=np.zeros((V.shape[0],len(choice)),dtype=complex)
    for i,e in enumerate(choice):X[e,i]=-J[e]
    return np.linalg.det(np.column_stack([V,X]))


def mul(left,right):
    out={}
    for a,x in left.items():
        for b,y in right.items():
            if set(a)&set(b):continue
            new=tuple(sorted(a+b))
            v=(-1)**sum(i>j for i in a for j in b)
            out[new]=out.get(new,0)+v*x*y
    return out


def literal(D,lengths,t,lam,kappa,omitted):
    B,branches=incidence(lengths);N=sum(lengths);P=len(lengths);free=N-P
    use=tuple(j for j in range(N) if j!=omitted)
    if len(use)!=D*P:return 0
    hol={():1}
    choices=tuple(itertools.combinations(use,P))
    for l in lam:
        J,z=gauss(B,t,np.array([0.,0.]),np.asarray(l),1)
        hol=mul(hol,{es:z*coeff(B[:,1:-1],J,es) for es in choices})
    real=0j
    for pat in itertools.product((-1,1),repeat=N):
        sig=np.where(B<0,B*np.asarray(pat)[:,None],B)
        J,z=gauss(sig,t,np.array([1.,0.5]),1j*np.asarray(kappa),0.5)
        for a,val in hol.items():
            b=tuple(e for e in use if e not in a)
            real+=(-1)**sum(i>j for i in a for j in b)*val*coeff(sig[:,1:-1],J,b)*z
    return (-1)**((math.comb(N,2)+P*free)*math.comb(D,2))*real/2**free


def case(D,P):
    lengths=[D+1]+[D]*(P-1)
    t=np.array([((j*3+1)**2%11+5)/9 for j in range(sum(lengths))])
    n0=D
    lam0=np.zeros((D-1,D))
    for i in range(D-1):lam0[i,i+1]=1
    kap0=[math.pi]+[0]*(D-1)
    lam=np.hstack([lam0]+[np.eye(D-1) for j in range(P-1)])
    kap=kap0+[0]*(D-1)*(P-1)
    vols=math.prod(literal(D,[D],t[D+1+j*D:D+1+(j+1)*D],np.eye(D-1),[0]*(D-1),None)
                    for j in range(P-1))
    err=[]
    for e in range(len(t)):
        v=literal(D,lengths,t,lam,kap,e)
        u=literal(D,[D+1],t[:D+1],lam0,kap0,e)*vols if e<=D else 0j
        u*=(-1)**(math.comb(D,2)*(D-1)**2*math.comb(P-1,2))
        err.append(abs(v-u))
    print(D-1,P-1,"(holomorphic dimensions, loops):",len(err),"literal face checks; error",max(err))
    assert max(err)<1e-11


if __name__=="__main__":
    for D in (2,3,4):
        case(D,2)
    mp.mp.dps=45
    total=0
    for R in (mp.mpf("0.5"),mp.mpf("1.5")):
        z=mp.pi*R
        J=mp.quad(lambda t:(1-t)*mp.exp(-2*z*mp.sqrt(t*(1-t)))*mp.cos(2*z*t),
                  [0,0.5,1])
        F=(2/z**2+1-mp.sin(z)*z*z*(mp.pi-2*mp.si(z))/2)/16
        assert abs(J-F)<mp.mpf("1e-40")
        total+=J
        print("5d angular",R,mp.nstr(J,34))
    for P in (1,2,3,4):
        print("5d",P-1,"loops:",mp.nstr(mp.sqrt(mp.pi)**P*(total-1),28))
