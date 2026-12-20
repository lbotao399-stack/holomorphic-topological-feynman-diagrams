#!/usr/bin/env python3
"""Compute all 13 positive q7/2 orbits from q5/2 shifts and direct inputs."""
from k5_q15_geometry import enumeration,orbit,INC
from k5_nonpositive_deficit_examples import calculate

from fractions import Fraction as F
from collections import Counter
import k5_q7 as base
import sympy as S
N=7
D=sorted(enumeration(N))
def deficits(a):return tuple(sum(a[e] for e in grp)-N for grp in INC)
P=[a for a in D if min(deficits(a))>0]
L=[]
for a,pr in zip(base.FIRST,base.FIRST_ROWS):
    for j in [None]+list(range(10)):
        Q=Counter(orbit(tuple(x+(i in C) for i,x in enumerate(a))) for C in base.COTREES if j is None or j in C)
        A=[Q[x] for x in P]
        if any(A):L.append((a,j,Q,A,pr))


basis=[];used=set();pp=set(P)
remain=list(range(len(L)))
while len(basis)<13:
    for j in sorted(remain,key=lambda j:(len(set(L[j][2])-pp-used),len(L[j][2]),j)):
        a,m,Q,A,r=L[j]
        if S.Matrix([L[i][3] for i in basis]+[A]).rank()==len(basis)+1:
            basis.append(j);used.update(set(Q)-pp);remain.remove(j);break
    else:raise ArithmeticError("rank deficient")
print("basis",[(L[j][0],L[j][1]) for j in basis],"direct",len(used),"det",S.Matrix([L[j][3] for j in basis]).det(),flush=True)
def best(a):
    d=deficits(a)
    return min(((-d[w],-len([i for i in range(5) if i not in (c,w) and d[i]>0]), c,w)
                for w in range(5) if d[w]<=0 for c in range(5) if c!=w))
U={}
for a in sorted(used):
    k,_,c,w=best(a)
    U[a]=calculate(a,c,w,k,N)
    print("direct", ''.join(map(str,a)), (k,c,w),U[a],flush=True)
def rhs(row):
    a,m,Q,A,r=row
    fac=F(1) if m is None else F(2*a[m],5)
    return [fac*r[i]-sum(v*U[b][i] for b,v in Q.items() if b not in pp) for i in range(2)]
R=S.Matrix([L[j][3] for j in basis]).inv()*S.Matrix([rhs(L[j]) for j in basis])
print("POSITIVE ROWS")
for a,row in zip(P,R.tolist()):print(''.join(map(str,a)),*(str(x) for x in row),flush=True)
assert len(P)==13

assert (len(L),S.Matrix([r[3] for r in L]).rank(),len(U))==(44,13,46)
assert S.Matrix([L[j][3] for j in basis]).det()==414720
assert Counter(best(a)[0] for a in U)=={0:32,1:12,2:2}
pinned = """1133223231	60	1/72	-1/960
1133223321	60	151/1440	-1/96
1133313222	60	299/1440	-1/48
1133313312	60	-29/144	1/48
1133322222	30	-35/144	71/2880
1133322231	120	157/1440	-7/640
1223223222	30	-11/720	1/640
1223223312	60	-11/360	1/320
1223232132	60	23/1440	-1/640
1223232222	60	121/1440	-49/5760
1223232231	120	67/1440	-3/640
1223233221	60	-11/360	1/320
2222222223	10	-37/720	1/192"""
expected={tuple(map(int,line.split()[0])):tuple(map(F,line.split()[2:]))
          for line in pinned.splitlines()}
assert all(tuple(map(F,map(str,v)))==expected[a] for a,v in zip(P,R.tolist()))
