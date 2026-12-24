"""Exact Gaussian/cofactor checks for separated parallel-path UV kernels."""
import itertools
import math
from fractions import Fraction as Q

import mpmath as mp
import sympy as S


def sign(k):
    return (-1)**k


def gaussian(B,t,fix,fixed,source):
    free=[j for j in range(B.cols) if j not in fix]
    V=B[:,free]; Z=B[:,fix]; diag=S.diag(*[1/u for u in t])
    A=V.T*diag*V; L=V.T*diag*Z
    Ein=-A.inv()*L
    Ft=S.Matrix(fixed); src=S.Matrix(source)
    Scomp=Z.T*diag*Z + L.T*Ein
    phi=(src.T*Ein*Ft-Ft.T*Scomp*Ft)[0]
    curr=diag*(V*(Ein*Ft+A.inv()*src)+Z*Ft)
    return (V,curr,phi,1/(A.det()*S.prod(t)))


def cofactor(V,J,dtrows):
    X=S.zeros(V.rows,len(dtrows))
    for k,e in enumerate(dtrows):
        X[e,k]=-J[e]
    return V.row_join(X).det()


def check_family(P):
    N=2*P
    B=S.zeros(N,P+2)
    for i in range(P):
        B[2*i,0],B[2*i,i+1]=1,-1
        B[2*i+1,i+1],B[2*i+1,P+1]=1,-1
    for case in range(2):
        t=tuple(S.Rational(((i+case)**2+3*i+4)%11+3,7) for i in range(N))
        lam=tuple(S.Rational(2*i+3-case,5) for i in range(P))
        mu=tuple(S.Rational((-1)**i*(i+1+case),6) for i in range(P+1))
        a,b=S.Rational(4,3),S.Rational(-1,2); delta=a-b
        V,J,phi,pref=gaussian(B,t,[0,P+1],[a,b],lam)
        W,Y,phi2,pref2=gaussian(B,t,[0],[0],mu)
        sums=tuple(t[2*i]+t[2*i+1] for i in range(P))
        r=tuple(t[2*i]/sums[i] for i in range(P))
        X=tuple(1/u for u in sums); v=sum(X); beta=tuple(x/v for x in X)
        assert phi==sum(lam[i]*(a-r[i]*delta)-delta**2/sums[i] for i in range(P))
        assert phi2==0
        F=tuple((1-r[i])*mu[i] for i in range(P))
        z=sum(F)-sum(mu)
        assert [Y[2*i] for i in range(P)]==[-F[i]+beta[i]*z for i in range(P)]
        rooted=S.zeros(P-1,N); anchored=S.zeros(P,N)
        for e in range(N):
            h=e//2
            dr=S.Rational(int(e%2==0)-r[h],sums[h])
            df=-mu[h]*dr
            dv=-X[h]**2
            anchored[h,e]=delta/sums[h]**2-lam[h]*dr
            for i in range(P-1):
                db=dv*(int(i==h)-beta[i])/v
                rooted[i,e]=-int(i==h)*df+db*z+beta[i]*df
        # Cancellation of incidence and edge-order signs leaves (-1)^P.
        for missing in range(N):
            all_e=[e for e in range(N) if e!=missing]
            native=0
            for inds in itertools.combinations(range(N-1),P):
                left=[all_e[i] for i in inds]
                right=[e for e in all_e if e not in left]
                native+=sign(sum(inds)-P*(P-1)//2)*cofactor(V,J,left)*cofactor(W,Y,right)
            native*=sign(P)*pref*pref2  # literal grouping sign only
            predicted=sign(P)*anchored.col_join(rooted)[:,all_e].det()
            assert native==predicted, (P,case,missing,native,predicted)
    return 4*P


def face_orientation(P,j):
    """Exact sign of a limiting clean-source UV face in x and r coordinates."""
    x=list(range(1,P+1)); v=sum(x); k=P-1
    beta=[Q(z,v) for z in x]
    # t=(r_i/x_i,(1-r_i)/x_i); choose rational r away from extremes except j.
    r=[Q(2,5)]*P; r[j]=Q(1)
    Jt=S.zeros(2*P,2*P)
    for i in range(P):
        Jt[2*i,i]=-Q(r[i],x[i]**2)
        Jt[2*i+1,i]=-Q(1-r[i],x[i]**2)
        Jt[2*i,P+i]=Q(1,x[i]);Jt[2*i+1,P+i]=-Q(1,x[i])
    ori=S.sign(Jt.det())*sign(P+j+1) # inward UV, r_j=1, j zero-based
    rows=S.zeros(2*P-1,2*P)
    for i in range(P):
        rows[i,i]=-1; rows[i,P+i]=-1  # ds_i/s_i^2 - dr_i
    for b in range(k):
        for a in range(P):
            rows[P+b,a]=-Q(int(a==b)-beta[b],v) # dY_b=-d beta_b
    cols=[i for i in range(2*P) if i!=P+j]
    actual=ori*sign(P)*rows[:,cols].det()
    # beta_j/v^(P-1), with r_j=1 boundary sign already included.
    assert actual==sign(P*(P-1)//2)*beta[j]/v**(P-1)


if __name__=="__main__":
    mp.mp.dps=45
    for P in (2,3,4,5):
        n=check_family(P)
        for j in range(P):
            face_orientation(P,j)
        # Independent beta marginal quadratures establish scale factors.
        volume=mp.mpf(1)/math.factorial(P-2)
        first=volume*mp.quad(lambda b:b*(1-b)**(P-2),[0,1])
        second=volume*mp.quad(lambda b:b*b*(1-b)**(P-2),[0,1])
        other=(first-second)/(P-1)
        assert abs(first-mp.mpf(1)/math.factorial(P))<mp.mpf("1e-40")
        norm=sign(P*(P-1)//2+1)*(mp.e-1)**P
        bare=norm*P*first
        rooted=-norm*(second+(P-1)*other)
        anchored=norm*(second+(P-1)*other)-norm*first*(mp.e+P-1)/(mp.e-1)
        assert abs(rooted+bare/P)<mp.mpf("1e-40")
        assert abs(anchored+bare/(mp.e-1))<mp.mpf("1e-40")
        print(P,n,"exact rational Gaussian/cofactor matches;",
              P,"exact inward UV signs; values",*[mp.nstr(z,24) for z in
                                                   (bare,anchored,rooted)])
