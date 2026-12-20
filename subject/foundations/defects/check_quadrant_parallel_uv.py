"""Independent literal image checks for a nonzero quadrant UV family."""
import itertools
import math
import mpmath as mp
import numpy as np


def incidence(lengths):
    N=sum(lengths);P=len(lengths);B=np.zeros((N,N-P+2))
    v=1; e=0; branches=[]
    for n in lengths:
        ids=[0]+list(range(v,v+n-1))+[B.shape[1]-1]
        branches.append(list(range(e,e+n)))
        for j in range(n):
            B[e+j,ids[j]]=1;B[e+j,ids[j+1]]=-1
        v+=n-1;e+=n
    return B,branches


def directional(B,t,src,slots,P):
    total={}
    N=len(t);free=N-P
    fixed=np.array([1.,0.5])
    for pat in itertools.product((-1,1),repeat=N):
        sig=np.where(B<0,B*np.asarray(pat)[:,None],B)
        V=sig[:,1:-1];F=sig[:,[0,-1]]
        K=V.T@(V/t[:,None]); Lbf=V.T@(F/t[:,None]); Lff=F.T@(F/t[:,None])
        E=-np.linalg.solve(K,Lbf); S=Lff+Lbf.T@E
        alpha=1j*np.asarray(src); shift=np.linalg.solve(K,alpha)
        J=(V@(E@fixed+shift)+F@fixed)/t
        phi=2*alpha@(E@fixed)+alpha@shift-fixed@S@fixed
        pref=np.exp(phi)/(math.sqrt(np.linalg.det(K)*math.prod(t))*2**free)
        for chosen in itertools.combinations(slots,P):
            A=np.zeros((N,P),complex)
            for j,e in enumerate(chosen):A[e,j]=-J[e]
            total[chosen]=total.get(chosen,0)+pref*np.linalg.det(np.column_stack([V,A]))
    return total


def literal(lengths,t,src1,src2,omitted):
    B,branches=incidence(lengths);N=len(t);P=len(lengths)
    slots=tuple(e for e in range(N) if e!=omitted)
    if len(slots)!=2*P:return 0j
    left=directional(B,t,src1,slots,P);right=directional(B,t,src2,slots,P)
    result=0j
    for left_ids,val in left.items():
        right_ids=tuple(e for e in slots if e not in left_ids)
        result+=(-1)**sum(a>b for a in left_ids for b in right_ids)*val*right[right_ids]
    return (-1)**(math.comb(N,2)+P*(N-P))*result


def test_factorization(P):
    lengths=[3]+[2]*(P-1); N=sum(lengths)
    t=np.array([((2*j+1)**2%13+5)/8 for j in range(N)])
    src1=[math.pi,0]+[0]*(P-1)
    src2=[0,math.pi]+[math.pi]*(P-1)
    v=math.prod(literal([2],t[3+2*j:5+2*j],[0],[math.pi],None)
                for j in range(P-1))
    errors=[]
    for e in range(N):
        actual=literal(lengths,t,src1,src2,e)
        pred=((-1)**math.comb(P-1,2)*literal([3],t[:3],[math.pi,0],[0,math.pi],e)*v
              if e<=2 else 0)
        errors.append(abs(actual-pred))
    assert max(errors)<1e-14
    print(P-1,"loops",N,"literal image-component checks, max error",max(errors))


def moments():
    mp.mp.dps=30
    Rs=(mp.mpf("0.5"),mp.mpf("1.5"))
    V=0
    for R,S in itertools.product(Rs,repeat=2):
        rho=R**2+S**2
        q=2*mp.pi*R*mp.quad(
            lambda p:mp.sin(2*mp.pi*S*p)*mp.besselk(0,2*mp.pi*mp.sqrt(rho*p*(1-p))),
            [0,mp.mpf("0.5"),1])
        assert q>0
        V+=q
        print("volume channel",R,S,mp.nstr(q,24))
    # Integrate the remaining angular one-form along all three oriented facets
    # directly, without identifying the image-summed edge terms.
    F=[0,0,0]
    for R,S in itertools.product(Rs,repeat=2):
        for j,(a,b) in enumerate([((0,0),(1,1)),((1,1),(0,1)),((0,1),(0,0))]):
            dp=(b[0]-a[0],b[1]-a[1])
            def integrand(t):
                p=a[0]+dp[0]*t;q=a[1]+dp[1]*t
                theta1=2*mp.pi*R*p;theta2=2*mp.pi*S*q
                z=mp.pi**2*(p*(1-p)+q*(1-q))
                coeff=mp.pi*(S*mp.sin(theta1)*mp.cos(theta2)*dp[0]
                        -R*mp.cos(theta1)*mp.sin(theta2)*dp[1])
                return coeff*2*mp.besselk(0,2*mp.sqrt((R**2+S**2)*z))
            F[j]+=mp.quad(integrand,[0,mp.mpf("0.5"),1])
    assert abs(F[0])<mp.mpf("1e-25")
    assert all(abs(x-V)<mp.mpf("1e-25") for x in F[1:])
    print("full volume",mp.nstr(V,24),"triangle facets",
          [mp.nstr(x,24) for x in F])
    for P in range(1,5):
        print(P-1,"loops, reduced kernel",
              mp.nstr((-1)**(1+math.comb(P-1,2))*2*V**P,24))


if __name__=="__main__":
    for P in (2,3):test_factorization(P)
    moments()
