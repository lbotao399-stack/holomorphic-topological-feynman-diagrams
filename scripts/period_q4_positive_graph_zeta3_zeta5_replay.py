from fractions import Fraction as F
from itertools import permutations
from math import factorial
import msys, cores
from verify import G, RED, PRISM, DUAL, cotrees, subgraphs, margin

triples=[
 ((3,1,2,1,2,3,2,1,3,2),(1,2,2,2,1,3,2,1,2),1,(F(-7,120),F(1,20),0)),
 ((3,1,1,2,1,3,3,1,2,3),(1,1,3,2,3,1,1,1,3),68,(F(7,2880),F(1,120),0)),
 ((3,1,1,2,2,3,2,3,2,1),(1,1,3,2,2,2,3,1,1),5,(F(-7,720),F(-2,15),F(1,6))),
]
weights=(2,68,5)
allp=set(range(9))
assert {frozenset(allp-{DUAL[i] for i in ct}) for ct in cotrees(RED)} == {frozenset(ct) for ct in cotrees(PRISM)}
aut=[]
for p in permutations(range(6)):
    row=[tuple(sorted((p[x],p[y]))) for x,y in PRISM]
    if set(row)==set(PRISM):
        aut.append(tuple(PRISM.index(e) for e in row))
S=msys.MultiSystem([cores.PRISM],4)
S.build(verbose=False)
sol,piv=S.solve(verbose=False)
D={S.reps[j][1]:x for j,x in sol.items()}
assert len(D)==len(S.reps)==106
summed=[F(0)]*3
for (a,pp,_,expect),w in zip(triples,weights):
    assert sum(a)==20 and sum(a[1:4])==4
    b=(a[0]-a[3],4-a[2],4-a[1],*a[4:])
    p=[0]*9
    for j,v in zip(DUAL,b):p[j]=4-v
    assert pp==min(tuple(p[i] for i in u) for u in aut)
    vals=(G,a),(RED,b),(PRISM,pp)
    assert all(margin(subgraphs(e),v,4)==1 for e,v in vals)
    be=F(factorial(3-a[0])*factorial(a[3]-1),factorial(3-a[0]+a[3]))
    got=tuple(be*D[pp].get(x,0) for x in ('1','z3','z5'))
    assert got==expect
    summed=[x+w*y for x,y in zip(summed,got)]
assert tuple(summed)==(0,0,F(5,6))
print(tuple(summed))

d=(3,1,2,1,2,3,2,2,2,2)
assert sum(d)==20 and sum(d[1:4])==4
b=(d[0]-d[3],4-d[2],4-d[1],*d[4:])
p=[0]*9
for j,v in zip(DUAL,b):p[j]=4-v
pp=min(tuple(p[i] for i in u) for u in aut)
assert all(margin(subgraphs(e),v,4)==1 for e,v in ((G,d),(RED,b),(PRISM,pp)))
be=F(factorial(3-d[0])*factorial(d[3]-1),factorial(3-d[0]+d[3]))
got=tuple(be*D[pp].get(x,0) for x in ('1','z3','z5'))
assert got==(F(-7,360),F(1,60),0)
assert tuple(8*x+y for x,y in zip(triples[1][3],got))==(0,F(1,12),0)
print("positive zeta(3) pair",pp,got)
