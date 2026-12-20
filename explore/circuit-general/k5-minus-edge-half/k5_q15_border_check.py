
"""Compact isolated-pentagon border check at q15/2."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from hashlib import sha256
from math import prod
import k5_q7 as base
from k5_q15_geometry import orbit,converges

ORD=(
("1166616615",None),("1166616615",0),("1166616615",5),
("1166616624",None),("1166616624",0),("1166616624",1),("1166616624",5),
("1166616633",None),("1166616633",0),("1166626623",None),
("1166626632",None),("1166626632",0),("1166626641",None),
("1166626641",0),("1166636631",None),("1266626622",None),
)
HIGH={base.K5.index(e) for e in ((0,3),(0,4),(1,2),(1,4),(2,3))}

def comps(n,t):
    if n==1:
        if t>0:yield (t,)
        return
    for i in range(1,t-n+2):
        for b in comps(n-1,t-i):yield(i,*b)


def saturated():
    S=set()
    for a in comps(5,10):
        z=iter(a)
        b=tuple(7 if i in HIGH else next(z) for i in range(10))
        assert converges(b,15)
        S.add(orbit(b))
    assert len(S)==16
    return sorted(S)


def main():
    import sympy as S
    A=saturated()
    matrix=[]
    for key,mark in ORD:
        a=tuple(map(int,key))
        assert converges(a,13)
        row=Counter()
        for C in base.COTREES:
            if mark is not None and mark not in C:continue
            b=tuple(x+(i in C) for i,x in enumerate(a))
            assert converges(b,15)
            row[orbit(b)]+=1
        matrix.append([row[x] for x in A])
    det=int(S.Matrix(matrix).det())
    assert det%1009
    print("border determinant",det,"residue mod 1009",det%1009)
    print("lower_source mark "+" ".join("".join(map(str,x)) for x in A))
    for (key,m),r in zip(ORD,matrix):print(key,"unmarked" if m is None else m,*r)


if __name__=="__main__":
    main()
