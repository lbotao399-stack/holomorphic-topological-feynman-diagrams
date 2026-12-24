"""Exact angular sign and density checks for the coherent two-loop example."""
from itertools import combinations
import sympy as S
import mpmath as mp

b,x,y,r,s=S.symbols('b x y r s', positive=True)
T=S.Matrix([b*x*r,b,b*y*s,b*x*(1-r),b*y*(1-s)])
assert S.factor(T.jacobian((b,x,y,r,s)).det())==-b**4*x*y
G=S.Matrix([[-1,0,0],[0,-1,0],[0,0,-1],[1,-1,0],[0,1,-1]])
C=S.Matrix([[1,-1,0,1,0],[0,1,-1,0,1]])
assert C*G==S.zeros(2,3)
lam=S.Matrix([2,-1,3])
D=x*y+x+y
for values in [(2,3,5,S.Rational(1,3),S.Rational(2,5)),
               (3,S.Rational(3,5),S.Rational(7,4),S.Rational(2,3),S.Rational(1,2)),
               (1,1,1,S.Rational(1,2),S.Rational(1,2))]:
    sub=dict(zip((b,x,y,r,s),values))
    tv=T.subs(sub)
    dt=T.jacobian((x,y,r,s)).subs(sub)
    W=S.diag(*[1/t for t in tv])
    A=G.T*W*G
    U=S.prod(tv)*A.det()
    J=W*G*A.inv()*lam
    psi=-C*S.diag(*J)*dt
    V=W*G*A.inv()*G.T*W/2
    F=S.zeros(5,5)
    for i,j in combinations(range(5),2):
        F[i,j]=V[i,j]*C[:,[i,j]].det()
        F[j,i]=-F[i,j]
    F=dt.T*F*dt
    assert all(F[i,j]==0 for i,j in combinations(range(4),2) if (i,j)!=(0,1))
    assert S.simplify(F[0,1]/S.sqrt(U)+(1/(2*D**S.Rational(3,2))).subs(sub))==0
    combined=psi[:,[2,3]].det()*F[0,1]/U**S.Rational(3,2)
    expected=(lam[0]*lam[2]*x*y/(2*D**S.Rational(5,2))).subs(sub)
    assert S.simplify(combined-expected)==0, (combined,expected)

# Check a balanced but genuinely signed image channel with sigma=(1,-1,1,-1).
B=S.Matrix([[1,-1,0,0],[1,0,-1,0],[1,0,0,-1],[0,1,-1,0],[0,0,1,-1]])
sigma=[1,-1,1,-1]
edges=[(0,1),(0,2),(0,3),(1,2),(2,3)]
row_signs=S.diag(*[sigma[i] for i,j in edges])
Bs=row_signs*B*S.diag(*sigma)
u0=S.Matrix([11*q for q in sigma])
assert Bs*u0==S.zeros(5,1)
assert len([1 for i,j in edges if sigma[i]*sigma[j]==-1])==4

# Beta evaluation via transformed bounded integrations, not the antiderivative.
mp.mp.dps=65
a=mp.quad(lambda q:mp.sqrt(q/(1-q)),[0,1])
c=mp.quad(lambda q:q/mp.sqrt(1-q),[0,1])
expected=mp.pi/3
assert abs(a*c/2-expected)<mp.mpf('1e-30')
print("3 exact rational literal density controls and inward orientation negative.")
print("Balanced signed image coherence checked at nonzero endpoint height.")
print("Unsigned unit-source coefficient",mp.nstr(a*c/2,50))
