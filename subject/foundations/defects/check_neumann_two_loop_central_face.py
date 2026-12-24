"""Exact folding and sign checks for the full Neumann central signed face."""
from itertools import product,combinations
import sympy as S

old=((0,1),(0,2),(0,3),(1,2),(2,3))
new=((0,1),(2,0),(0,3),(1,2),(3,2))
T=S.diag(*map(S.Rational,(2,1,3,5,7)))
W=T.inv()

def inc(edges,signs):
    B=S.zeros(5,4)
    for e,(i,j) in enumerate(edges):
        B[e,i]=1
        B[e,j]=-signs[e]
    return B

def dense(edges,signs,height):
    B=inc(edges,signs)
    G=B[:,1:]
    A=G.T*W*G
    h=B[:,0]*height
    C0=S.Matrix.hstack(*G.T.nullspace()).T
    C=C0[:,[3,4]].inv()*C0
    norm=S.prod(T.diagonal())*A.det()
    # Complementary incidence sign fixes the exterior orientation of C.
    ext=S.sign(G[[0,1,2],:].det())
    J=W*(h-G*A.inv()*G.T*W*h)
    E=(J.T*T*J)[0]
    Cov=W*G*A.inv()*G.T*W/2
    out=[]
    for i,j in combinations(range(5),2):
        cij=C[:,[i,j]].det()
        out.append((ext*cij*J[i]*J[j]/S.sqrt(norm),
                    ext*cij*Cov[i,j]/S.sqrt(norm)))
    return E,out

for height in (0,S.Rational(2,3)):
    for sig,tau in product((-1,1),repeat=2):
        rep=(1,1,1,sig,tau)
        E,original=dense(old,rep,height)
        Er,reversed_=dense(new,rep,height)
        assert Er==E
        assert reversed_==[(tau*a,tau*b) for a,b in original]
        for a,b,c in product((-1,1),repeat=3):
            q=(1,a,b,c)
            signs=tuple(rep[k]*q[i]*q[j] for k,(i,j) in enumerate(new))
            Eg,gauged=dense(new,signs,height)
            assert (Eg,gauged)==(Er,reversed_)
    if height==0:
        vals=[dense(new,signs,0)[1] for signs in product((-1,1),repeat=5)]
        assert all(sum(v[i][j] for v in vals)==0 for i in range(10) for j in range(2))
print("64 exact real Gaussian gauge comparisons and 8 reversal comparisons.")
print("All 10 top-form covariance slots of the literal 32-pattern sum cancel at A=0.")
