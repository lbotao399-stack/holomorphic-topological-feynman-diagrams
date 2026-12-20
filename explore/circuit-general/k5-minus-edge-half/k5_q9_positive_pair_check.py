#!/usr/bin/env python3
"""One exact q9 positive pair RHS via independently computed direct data."""
from collections import Counter
from fractions import Fraction as F
from k5_q15_geometry import orbit,INC
from k5_nonpositive_deficit_examples import calculate
import k5_q7 as base
def deficits(a,n):return tuple(sum(a[j] for j in grp)-n for grp in INC)

def calc(a,n):
    d=deficits(a,n)
    k,_,c,w=min(((-d[w],-len([i for i in range(5) if i not in (c,w) and d[i]>0]), c,w)
        for w in range(5) if d[w]<=0 for c in range(5) if c!=w))
    return calculate(a,c,w,k,n)
a=tuple(map(int,"1222222233"))
mark=7; n=9
r=calc(a,7)
assert r==(-F(1,160),F(1,1536))
Q=Counter(orbit(tuple(x+(j in C) for j,x in enumerate(a))) for C in base.COTREES if mark in C)
non={x:c for x,c in Q.items() if min(deficits(x,n))<=0}
pos={x:c for x,c in Q.items() if x not in non}
print("r",r,"nonpositive",len(non),"positive",pos,flush=True)
rhs=[F(2*a[mark],7)*x for x in r]
for x,c in sorted(non.items()):
    w=calc(x,n)
    print(''.join(map(str,x)),c,w,flush=True)
    for i in range(2):rhs[i]-=c*w[i]
print("two orbit RHS",tuple(rhs),"normal",tuple(x/3 for x in rhs),flush=True)

assert len(non)==17
assert pos=={tuple(map(int,"2233233333")):3,tuple(map(int,"2233323333")):6}
assert tuple(x/3 for x in rhs)==(-F(367,161280),F(17,73728))
# Old q9 table is used only for independent comparison after the RHS.
assert (F(73,89600)-2*F(89,57600),-F(71,860160)+2*F(101,645120))==tuple(x/3 for x in rhs)
