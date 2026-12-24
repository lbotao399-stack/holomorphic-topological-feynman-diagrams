#!/usr/bin/env python3
"""Characteristic-zero rank for each multidegree of the rational-unit Lie cuts."""
from itertools import permutations, product
from collections import defaultdict
from math import gcd

SYMBOL = {
    "UUUVV": -32, "UUVUV": -16, "UUVVU": -16, "UUVVV": 64,
    "UVUUV": 16, "UVUVU": 16, "UVVUU": 32, "UVVUV": -32, "UVVVU": -32,
}
LINES = ((1, 0), (0, 1), (-1, -1))
def bracket(a,b):
    out=defaultdict(int)
    for w,x in a.items():
        for v,y in b.items():
            out[w+v]+=x*y
            out[v+w]-=x*y
    return {k:v for k,v in out.items() if v}
def nested(w):
    b={(w[-1],):1}
    for a in reversed(w[:-1]):
        b=bracket({(a,):1},b)
    return b
def evaluate(word, directions):
    z=0
    for w,c in word.items():
        for q,d in SYMBOL.items():
            y=c*d
            for a,s in zip(w,q):
                y *= directions[a][s=="V"]
            z+=y
    return z                   # C, not G; scalar -1/2 does not affect rank
def rank(M):
    A=[r[:] for r in M]
    i=0
    for j in range(len(A[0])):
        p=next((p for p in range(i,len(A)) if A[p][j]),None)
        if p is None: continue
        A[p],A[i]=A[i],A[p]
        a=A[i][j]
        for k in range(i+1,len(A)):
            b=A[k][j]
            if not b: continue
            tail=[a*x-b*y for x,y in zip(A[k][j:],A[i][j:])]
            content=gcd(*tail)
            A[k][j:]=[x//content for x in tail] if content else tail
        i+=1
        if i==len(A): break
    return i

expected={(5,):0,(4,1):0,(3,2):2,(3,1,1):2,(2,2,1):4,(2,1,1,1):6,(1,1,1,1,1):9}
for lam,r in expected.items():
    w=tuple(k for k,m in enumerate(lam) for _ in range(m))
    directions=list(product(LINES,repeat=len(lam)))
    a=[[evaluate(nested(w),p) for p in directions] for w in sorted(set(permutations(w)))]
    assert rank(a)==r
    print(lam,len(a),len(a[0]),r)
# Nonzero projections onto the two distinct GL2 summands.
A={(0,):1,(1,):2}; B={(1,):1}; T=B
for _ in range(4): T=bracket(A,T)
assert evaluate(T,((1,0),(0,1)))==320
A={(0,):1}
T=bracket(bracket(A,B),bracket(A,bracket(A,B)))
assert evaluate(T,((1,0),(0,1)))==16
