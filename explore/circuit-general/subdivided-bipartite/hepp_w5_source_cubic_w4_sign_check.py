"""Exact canonical sign/average checks, independent of large W4 orbit sums."""
from fractions import Fraction as F
from itertools import combinations
import sympy as S
p,t=S.symbols("p t")
E=((0,1),(0,2),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5))
M=(0,2,1,4,3,5)
perm=[E.index(tuple(sorted((M[a],M[b])))) for a,b in E]
assert perm[7]==8 and M[E[7][0]] < M[E[7][1]]
assert sum(perm[i]>perm[j] for i,j in combinations(range(9),2))%2==0
E0=((0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,6),(6,1))
V=[-2-p,1+t,-1+t,1+p,-1-t,1-t,1]
def transfer(f,other):
    a,b=E0[f]
    rem=[tuple(a if i==b else i for i in e) for j,e in enumerate(E0) if j!=f]
    P=[e for j,e in enumerate(rem) if j!=other]
    g=dict(zip(sorted({i for e in P for i in e}),(5,1,3,4,2,0)))
    arr=[tuple(sorted(g[i] for i in e)) for e in P]
    k=[E.index(e) for e in arr]
    assert sum(k[i]>k[j] for i,j in combinations(range(9),2))==27
    s=V.copy()
    s[a]+=s[b]
    can=[None]*6
    for i,j in g.items(): can[j]=s[i]
    return can,k[2-int(other<2)]
v7,m7=transfer(6,1)
v8,m8=transfer(7,3)
assert (m7,m8)==(7,8)
assert all(S.expand(v8[i]-S.sympify(v7[M[i]]).subs(t,-t))==0 for i in range(6))
for i in range(6):
    ans=sum(w*j**i for w,j in zip((1,-1,-2,2),(2,-2,1,-1)))
    assert ans==(12 if i==3 else 60 if i==5 else 0)
for i in range(3):
    assert sum(w*j**i for w,j in zip((F(1,6),F(2,3),F(1,6)),(0,F(1,2),1)))==F(1,i+1)
print("W4 cubic reflection transfer, unchanged directed mark, Simpson and odd stencil pass")
