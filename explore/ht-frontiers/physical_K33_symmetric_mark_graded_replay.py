from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import prod
import sys
from htk.graph import Graph
from htk.topological_polynomial import BulkPolynomial, rational
from odd_three_point import integrate

G = Graph(6, [(i,j) for i in range(3) for j in range(3,6)])
perms = list(permutations(range(3)))
auts = list(set(tuple(3*p[i]+q[j] if not z else 3*p[j]+q[i]
                      for i in range(3) for j in range(3))
                for p in perms for q in perms for z in (0,1)))
assert len(auts)==72
pairs=lambda *ab: tuple(F(s) for s in ab)
def moments(b, degree, records):
    q=b.power+degree
    acc={}
    for col,(name,weights) in enumerate(records):
        raw=b.numerator*sum((w*c[0]**degree for w,c in zip(weights,b.current_numerators)),
                            b.context.constant(0))
        coeff={tuple(map(int,k)):rational(v) for k,v in raw.to_dict().items()}
        assert all(sum(k)+9==4*q for k in coeff)
        while coeff:
            k,v=coeff.popitem()
            orb={tuple(k[i] for i in p) for p in auts}
            value=v+sum(coeff.pop(u,F(0)) for u in orb)
            if value:acc.setdefault(min(orb),[]).append((col,value))
    ans=[[F(0),F(0)] for name,_ in records]
    for k,items in sorted(acc.items()):
        w=integrate("K33",tuple(t+1 for t in k),q)
        for col,v in items:
            for j in (0,1):ans[col][j]+=v*w[j]
    return {name:tuple(ans[i]) for i,(name,_) in enumerate(records)}

fixtures=[
 ([-1,0,1,-2,-1], (-1,0,1), (2,1,-3),
  {"archive_y03":pairs("14522/1575","-14/15"),
   "P4rc":pairs("87328/945","-590/63"), "P5linear":pairs("23132/945","-157/63"),
   "P5two":pairs("1368628/72765","-148/77"), "P5check":pairs("0","0")}),
 ([0,1,2,-3,-1], (-1,0,1), (2,0,-2),
  {"P5two":pairs("-65176/72765","304/3465"),
   "P5check":pairs("728/99","-859/1155")})
]
for i,(lam,X,Y,expected) in enumerate(fixtures):
    b=BulkPolynomial(G,[[l] for l in lam],H=1,T=1, method="pfaffian")
    assert b.power==F(9,2)
    xy=list((x,y) for x in X for y in Y)
    got={}
    if i==0:
        got.update(moments(b,1,[
          ("archive_y03",[1]+[0]*8),
          ("P4rc",[-x*y*(x+y) for x,y in xy]),
          ("P5linear",[x*x*y*y for x,y in xy])]))
    got.update(moments(b,2,[
        ("P5two",[x*y*(x+y) for x,y in xy]),
        ("P5check",[x**3+y**3 for x,y in xy])]))
    assert got==expected,(i,got)
    print("fixture",i,got,flush=True)
    if i==0 and "--full-quartic" in sys.argv:
        assert moments(b,4,[("P4",[1]*9)])=={
           "P4":pairs("-348389542/945945","43030957/1153152")}
def det(A,B):return A[0]*B[1]-A[1]*B[0]
assert det(pairs("174194771/227026800","-43030957/553512960"),
           pairs("-2729/14175","59/3024"))==F(200839,61641216000)
assert det(pairs("5783/170100","-157/45360"),
           pairs("342157/13097700","-37/13860"))==F(-202043,594111672000)
