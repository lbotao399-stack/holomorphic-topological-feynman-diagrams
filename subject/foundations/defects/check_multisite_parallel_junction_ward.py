"""Exact three-site/rank-three effective Ward identity and witness envelope."""
from itertools import combinations,product
import math
import sympy as S

n=6
A0=S.Rational(2,3)
momentum=S.Matrix([S.Rational(3,5),S.Rational(4,7),S.Rational(5,8)])
for sig in product((-1,1),repeat=3):
    G=S.Matrix([[-1,0,0],[0,-1,0],[-sig[0],1,0],
                [0,0,-1],[-sig[1],0,1],[-sig[2],0,0]])
    h=A0*S.Matrix([1,1,0,1,0,1])
    for time in ((2,3,5,7,11,13),(S.Rational(1,3),S.Rational(3,5),S.Rational(4,7),S.Rational(5,8),S.Rational(3,4),S.Rational(7,9))):
        W=S.diag(*[1/S.sympify(t) for t in time])
        Ai=(G.T*W*G).inv()
        mu=Ai*(-G.T*W*h+S.I*momentum/2)
        J=W*(h+G*mu)
        V=W*G*Ai*G.T*W/2
        E=S.eye(n)
        def wick(ids):
            if not ids: return S.S.One
            i=ids[0]
            return J[i]*wick(ids[1:])+sum(V[i,j]*wick([k for k in ids[1:] if k!=j]) for j in ids[1:])
        def diff(ids,k):
            i,j,l=ids
            dJ=lambda i:2*V[i,k]*J[k]-(J[k]/time[k] if i==k else 0)
            dV=lambda i,j:2*V[i,k]*V[k,j]-(V[k,j]/time[k] if i==k else 0)-(V[i,k]/time[k] if j==k else 0)
            D=dJ(i)*J[j]*J[l]+J[i]*dJ(j)*J[l]+J[i]*J[j]*dJ(l)
            for a,b,c in ((i,j,l),(i,l,j),(j,l,i)):
                D+=dV(a,b)*J[c]+V[a,b]*dJ(c)
            logder=J[k]**2-S.S.One/(2*time[k])+V[k,k]
            # m=3 has (-1)^m from time slots and -1 from the convolved branch.
            return G.row_join(E[:,list(ids)]).det()*(D+logder*wick(list(ids)))
        for ids in combinations(range(n),4):
            lhs=sum((-1)**j*diff(ids[:j]+ids[j+1:],k) for j,k in enumerate(ids))
            rhs=0
            for j in range(3):
                g=G[:,[i for i in range(3) if i!=j]]
                # dβ = sum_j (-1)^(k+j)∂_jγ_j, followed by source IBP.
                rhs+=(-1)**(j+3)*S.I*momentum[j]*g.row_join(E[:,list(ids)]).det()
            rhs*=-wick(list(ids))/2
            assert S.simplify(lhs-rhs)==0,(sig,time,ids)
print("240 exact rank-three dense complex Ward coefficient comparisons.")
# Nonzero holomorphic minors may select b+one branch slot, or one slot per branch.
h=S.symbols('h')
a,d,c,e=S.symbols('a d c e')
Vh=S.Matrix([[h,a,d,0,0,0],[h,0,0,c,e,0]])
nonzero=[ij for ij in combinations(range(6),2) if Vh[:,ij].det()!=0]
assert len(nonzero)==8 and all(5 not in ij for ij in nonzero)
print("Eight exact admissible holomorphic base-slot patterns; unsourced slot excluded.")
# Deliberately loose explicit error envelope for A=1, lam=(1,1,1), lambda0=0.
slots=8*8*3
geo=36*2
heat=16*100**2*(math.sqrt(32*math.pi)**6)*32
spatial=200*4*8*40
C=slots*geo*heat*spatial
assert C<1e26
W=1e28
target=2*math.pi**1.5/math.e
assert 1e26/W < target
print("Loose variation constant",C,"; certified witness W=10^28, error <=.01, target imaginary",target)
