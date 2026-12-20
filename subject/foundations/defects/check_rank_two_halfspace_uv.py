"""Exact signed rank-two Gaussian checks for the finite-upper UV theorem."""
import itertools
import mpmath as mp
import sympy as S


def entry(a,b,e,f):
    return S.expand(a[0,e]*b[1,f]-a[0,f]*b[1,e])


def check(B,t):
    n=B.rows
    V=B[:,1:]
    T=S.diag(*t); A=V.T*T.inv()*V; Ainv=A.inv()
    cols=(V.T).nullspace()
    C=S.Matrix.hstack(*cols).T
    M=C*T*C.T; inv=M.inv()
    assert C.rows==2 and M.det()>0
    U=S.prod(t)*A.det()
    eps=(V.T*V).det()/V.T.col_join(C).det()
    assert eps**2*M.det()==U
    fixed=S.Rational(2,3)
    src=S.Matrix([S.I,2*S.I/3,-S.I/5])
    mean=Ainv*(src-V.T*T.inv()*B[:,0]*fixed)
    J=T.inv()*(V*mean+B[:,0]*fixed)
    # Complete effective Wick formula, tested using literal covariances.
    literal_cov=T.inv()*V*Ainv*V.T*T.inv()/2
    dm=[C[:,i]*C[:,i].T for i in range(n)]
    jac=-M.inv()*C*S.diag(*J)
    psi=-C*S.diag(*J)
    a,b,c=M[0,0],M[0,1],M[1,1]
    ua=[(dm[e][0,1]*a-b*dm[e][0,0])/a**2 for e in range(n)]
    va=[(dm[e][1,1]*a-c*dm[e][0,0])/a**2 for e in range(n)]
    for e,f in itertools.combinations(range(n),2):
        gaussian=(C[0,e]*C[1,f]-C[0,f]*C[1,e])*literal_cov[e,f]
        expected=-(dm[e]*inv*dm[f]-dm[f]*inv*dm[e])[0,1]/2
        assert gaussian==expected
        # Verify the claimed rational numerator over the common sqrt(det M).
        assert 2*expected*M.det()==-a**3*(ua[e]*va[f]-ua[f]*va[e])
        assert entry(psi,psi,e,f)==M.det()*entry(jac,jac,e,f)
    return True


if __name__=="__main__":
    edges=[(0,1),(0,2),(1,2),(1,3),(2,3)]
    for pat in itertools.product((1,-1),repeat=len(edges)):
        B=S.zeros(5,4)
        for e,((u,v),sig) in enumerate(zip(edges,pat)):
            B[e,u]=1; B[e,v]=-sig
        for t in ([S.Rational(x,5) for x in (1,3,2,5,7)],
                  [S.Rational(x,7) for x in (2,11,3,13,6)]):
            check(B,t)
    print("64 signed patterns/times, 640 literal covariance minors, 640 mean minors, 64 determinant normalizations")
    mp.mp.dps=38
    area=mp.quad(lambda u:1/mp.sqrt(u*(1-u)),[0,0.5,1])
    assert abs(area-mp.pi)<mp.mpf("1e-17")
    print("Ideal triangle unit test:",mp.nstr(area,20))
