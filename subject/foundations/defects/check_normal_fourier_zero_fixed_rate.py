"""Exact literal coupled two-loop coefficient and sector-pullback check."""
from itertools import combinations, product
import sympy as S

def incidence(signs):
    # K4 minus edge (1,3); vertex zero is fixed in both directions.
    edges = [(0,1),(0,2),(0,3),(1,2),(2,3)]
    B = S.zeros(5,4)
    for e,(a,b) in enumerate(edges):
        B[e,a] = 1
        B[e,b] = -signs[e]
    return B[:,1:]

def chol_check(G,T,src):
    tt = S.diag(*[1/q for q in T])
    A = G.T*tt*G
    J = tt*G*A.inv()*src
    C = S.Matrix.hstack(*G.T.nullspace()).T
    cov = tt*G*A.inv()*G.T*tt/2
    psi = -C*S.diag(*J)
    U = S.prod(T)*A.det()
    return C, J, cov, psi, U

Hr = incidence([1]*5)
T = [S.Rational(x) for x in (1,3,5,7,11)]
lam = S.Matrix([1,-2,4])
C,J,_,psi,U = chol_check(Hr,T,lam)
forms = {}
for e in range(5):
    for f in range(e+1,5):
        forms[e,f] = psi[:,[e,f]].det()/U
results = []
for neg in range(5):
    sig = [1]*5
    sig[neg] = -1
    Rr = incidence(sig)
    Cr,_,V,_,Ur = chol_check(Rr,T,S.zeros(3,1))
    curv = {(e,f):V[e,f]*Cr[:,[e,f]].det() for e,f in combinations(range(5),2)}
    out = S.S.Zero
    for e,f in combinations(range(1,5),2):
        a,b = set(range(1,5))-{e,f}
        a,b = min(a,b),max(a,b)
        sgn = (-1)**sum(x>y for i,x in enumerate([e,f,a,b]) for y in [e,f,a,b][i+1:])
        out += sgn*forms[e,f]*curv[a,b]
    if out:
        results.append((neg,out,Ur))
assert results, "Vacuous example"
print("Nonzero signed literal coefficients (edge with negative image, numerator, real U):",results)

# Test polynomialized current coordinates by selecting largest-time pivots
# and directly differentiating the scaled solve at a rational ratio point.
r = S.symbols('r1:5',positive=True)
rat = [S.Rational(1,2),S.Rational(2,3),S.Rational(3,4),S.Rational(4,5)]
tv = [S.S.One/S.prod(r[:i])**2 for i in range(5)]
subs = dict(zip(r,rat))
times = [v.subs(subs) for v in tv]
C = S.Matrix.hstack(*Hr.T.nullspace()).T
P = list(reversed(list(C[:,::-1].rref()[1])))
P = [4-i for i in reversed(P)]
Cp = C[:,P].inv()*C
J0=S.zeros(5,1)
R = list(sorted(set(range(5))-set(P)))
for i,val in zip(R,Hr[R,:].T.inv()*lam):
    J0[i]=val
scaled = S.diag(*[1/tv[i] for i in P])*Cp*S.diag(*tv)*Cp.T
rhs = -S.diag(*[1/tv[i] for i in P])*Cp*S.diag(*tv)*J0
scaled = scaled.applyfunc(S.cancel)
rhs = rhs.applyfunc(S.cancel)
assert all(v.is_polynomial(*r) for v in list(scaled)+list(rhs))
X = scaled.subs(subs)
ell = X.inv()*rhs.subs(subs)
assert ell == chol_check(Hr,times,lam)[1][P,:]
_,_,_,_,_ = chol_check(Hr,times,lam)
Jt = chol_check(Hr,times,lam)[1]
derivative_t = -(Cp*S.diag(*times)*Cp.T).inv()*Cp*S.diag(*Jt)
for a in r:
    expected = X.inv()*(rhs.diff(a).subs(subs)-scaled.diff(a).subs(subs)*ell)
    assert expected == derivative_t*S.Matrix(tv).diff(a).subs(subs)
print("Four exact sector-coordinate derivative controls passed; pivot edges:",P)

# Certify uniform coefficient bounds used in the sector estimate.
def all_pivots(G):
    C = S.Matrix.hstack(*G.T.nullspace()).T
    for P in combinations(range(5),2):
        if C[:,P].det():
            rem = list(sorted(set(range(5))-set(P)))
            C1 = C[:,P].inv()*C
            yield C1,G[rem,:].T

ch = max(abs(x) for c,_ in all_pivots(Hr) for x in c)
b0 = max(abs(x) for _,g in all_pivots(Hr) for x in g.inv()*lam)
cr = max(abs(x) for sig in product((-1,1),repeat=5)
         for c,_ in all_pivots(incidence(sig)) for x in c)
assert (ch,b0,cr) == (1,4,1), (ch,b0,cr)
print("Exact pivot bounds (holomorphic C, source, signed real C):",ch,b0,cr)

assert 6*2*864**2*24 == 214990848

# Independent high-precision real Stiefel full coefficient in one angular sector.
import mpmath as mp
mp.mp.dps = 70
def MM(mat):
    return mp.matrix([[mp.mpf(str(mat[i,j].p))/int(mat[i,j].q)
                       for j in range(mat.cols)] for i in range(mat.rows)])
rr = incidence([1,1,1,-1,1])
Cp0 = S.Matrix.hstack(*rr.T.nullspace()).T
Pr0 = list(Cp0[:,::-1].rref()[1])
Pr = [4-i for i in Pr0]
Cp = Cp0[:,Pr].inv()*Cp0
Fr = S.zeros(5,2)
for e in range(5):
    for i,p in enumerate(Pr):
        if Cp[i,e]:
            assert e<=p
            Fr[e,i] = Cp[i,e]*S.prod(r[e:p])
f = MM(Fr.subs(subs))
Rchol = mp.cholesky(f.T*f)
Q = f*(Rchol.T**-1)
Pmat = mp.eye(5)-Q*Q.T
g = [Pmat*MM(Fr.diff(a).subs(subs))*(Rchol.T**-1) for a in r]
Ga = {(a,b):2*(g[a].T*g[b]-g[b].T*g[a]) for a,b in combinations(range(4),2)}
Cr,_,V,_,Ur = chol_check(rr,times,S.zeros(3,1))
H = S.Matrix(tv).jacobian(r).subs(subs)
# Transform literal edge-time 2-form into angular chart, orienting by r.
raw = S.zeros(5,5)
for a,b in combinations(range(5),2):
    raw[a,b] = V[a,b]*Cr[:,[a,b]].det()
    raw[b,a] = -raw[a,b]
raw = H.T*raw*H
pref = (Cp0[:,Pr].det())*(abs(rr[list(sorted(set(range(5))-set(Pr))),:].det()))
max_error = max(abs(Ga[a,b][0,1]/mp.mpf(str(pref))-
                    MM(raw)[a,b]/mp.sqrt(MM(S.Matrix([[Ur]]))[0,0]))
                for a,b in combinations(range(4),2))
assert max_error < mp.mpf("1e-60"), max_error
print("Six localized normalized real covariance pulls agree to:",mp.nstr(max_error,8))

# Nonzero normal-momentum term in this genuinely coupled signed graph.
p = S.Matrix([2,-1,3])
_,Jp,_,psip,Up = chol_check(rr,times,p)
_,Jh,_,psih,Uh = chol_check(Hr,times,lam)
assert Cp*S.diag(*times)*Jp == S.zeros(2,1)
Aang = S.Matrix.vstack(psih*H, psip*H).det()
assert Aang != 0
G = rr
ta = S.diag(*times)
V0 = G.T*ta.inv()*G
Tpull = S.diag(*times)*S.Matrix.eye(5)[:,4]
for scale in (2,5,11):
    _,Jp2,_,psip2,U2 = chol_check(rr,[scale*x for x in times],p)
    assert Jp2==Jp and psip2==psip and U2==scale**2*Up
    assert (p.T*(G.T*(scale*ta).inv()*G).inv()*p)[0] == scale*(p.T*V0.inv()*p)[0]
    assert S.Matrix.vstack(psih*(scale*H),psip2*(scale*H)).det()==scale**4*Aang
    assert psip2*S.Matrix(times) == S.zeros(2,1)  # Literal mean annihilates scaling vector.
# The i^2 factor for the physical imaginary mean is not included in Aang.
print("Nonzero signed mean-sector literal numerator:",Aang)
print("Exact momentum, damping, and radial horizontality controls at three scales passed.")
