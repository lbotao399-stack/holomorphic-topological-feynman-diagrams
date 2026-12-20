"""Exact affine ratio Jacobians and boundary-domain replay."""
from fractions import Fraction as F
from itertools import combinations
import sympy as S

def stepdet(D,J):
    if not D: return 1
    return int(S.Matrix([[int(j<i) for j in J] for i in D]).det())

checks=0
for E in range(2,9):
    for k in range(1,E):
        for D in combinations(range(2,E+1),k):
            for J in combinations(range(1,E),k):
                ok=all(lo<=j<hi for lo,hi,j in zip((1,)+D[:-1],D,J))
                assert stepdet(D,J)==int(ok)
                checks+=1

# Exact ordinary affine reconstruction, signs, and cutoff map.
E=7; D=(3,5,7); J=(2,4,6); K=(1,3,5)
rK={1:F(2,3),3:F(3,4),5:F(4,5)}
av=(F(2),F(1,2),F(1,10)); A=F(3)
V=[]
for amp in (F(100),F(1000),F(100000)):
    eps=(A/amp)**2
    rs=dict(rK)
    prevI=1; prev=amp
    for i,j,v in zip(D,J,av):
        unit=F(1)
        for k in range(prevI,i):
            if k in K: unit*=rK[k]
        rs[j]=v/prev/unit
        prevI=i; prev=v
    assert all(0<x<1 for x in rs.values())
    aa=[amp]
    for k in range(1,E): aa.append(aa[-1]*rs[k])
    ts=[(A/x)**2 for x in aa]
    assert ts[0]==eps and sorted(ts)==ts
    assert tuple(aa[i-1] for i in D)==av
    assert ts[-1]==900
    assert all((ts[-1]<=L)==(aa[-1]**2*L>=A*A) for L in [F(500),F(900),F(1000)])
    V.append((rs,ts))
assert V[0][0][2]>V[1][0][2]>V[2][0][2]
assert V[0][1][2:]==V[1][1][2:]==V[2][1][2:]
assert all(V[0][1][i]>V[1][1][i]>V[2][1][i] for i in (0,1))
assert sum(j>k for j in J for k in K)==6
# Sorted-facet time Jacobian triangular sign.
eps=S.symbols("eps",positive=True)
rr=S.symbols("r1:5",positive=True)
tt=[eps/S.prod(r*r for r in rr[:k]) for k in range(1,5)]
det=S.Matrix(tt).jacobian(rr).det()
assert S.simplify(det-S.prod(-2*t/r for t,r in zip(tt,rr)))==0
print(f"Exact step determinants for {checks} candidate sectors (including coefficient-zero cases) passed.")
print("Ordinary da/r orientation, exact finite-box Heaviside constraint and single-bottleneck reconstruction passed.")
