"""Exact independent verification of the frozen two-axis root windows."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import comb,factorial
from itertools import product
from functools import cache
import json,sys
A=json.loads(Path(sys.argv[1]).read_text()); W=json.loads(Path(sys.argv[2]).read_text())
C=[[{k:F(x) for k,x in v.items()} for v in row] for row in A['rows']]
I={k:tuple(map(F,v)) for k,v in A['outwardPrimitiveIntervals'].items()}
M={0:{0:F(1)},2:{1:F(1,6)},4:{2:F(1,12),3:-F(1,60)},6:{3:F(5,72),4:-F(1,24),5:F(1,126)}}
def raw(j):
    R=defaultdict(F)
    for h in range(j+1):
        for k,x in M.get(h,{}).items():R[k]+=comb(j,h)*x
    return R
P=[(a+b,j,v,c) for j,row in enumerate(C) for a,v in enumerate(row) for b,c in raw(j).items() if v and c]
assert max(k for k,j,v,c in P)<=7
@cache
def coord(i,n,a,o):
    l,h=o
    return sum(F(comb(i,k)*comb(a,k),comb(n,k))*l**(i-k)*(h-l)**k for k in range(min(i,a)+1))
def controls(T,Y,dt=0,dy=0):
    U=[(i-dt,j-dy,x*factorial(i)*factorial(j)/F(factorial(i-dt)*factorial(j-dy)),v) for i,j,v,x in P if i>=dt and j>=dy]
    n,m=7-dt,7-dy
    result=[]
    for a,b in product(range(n+1) if T[0]!=T[1] else [0],range(m+1) if Y[0]!=Y[1] else [0]):
        L=defaultdict(F)
        for i,j,x,v in U:
            w=x*coord(i,n,a,T)*coord(j,m,b,Y)
            if w:
                for k,q in v.items():L[k]+=w*q
        z=[sorted((q*u,q*v)) for k,q in L.items() for u,v in [I[k]]]
        result.append(tuple(map(sum,zip(*z))) if z else (F(0),F(0)))
    return min(a for a,b in result),max(b for a,b in result)
def box(T,V,sign,mon):
    l,h=map(F,V)
    assert l<h and l>0
    assert max(sign*x for x in controls(T,(l,l)))<0
    assert min(sign*x for x in controls(T,(h,h)))>0
    assert min(sign*x for x in controls(T,(l,h),dy=1))>0
    if mon:assert controls(T,(l,h),dt=1)[0]>0
    return l,h
prev=None
for r in range(1,5):
    L,H=(box((F(1,r),)*2,v,s,False) for s,v in zip((1,-1),W['early'][str(r)]))
    if prev:assert prev[0][1]<L[0] and prev[1][0]>H[1]
    prev=L,H
n=4
for l,h,V in W['cells']:
    assert l==n and (h==0 or h>l)
    T=(F(1,h) if h else F(0),F(1,l))
    L,H=(box(T,v,s,True) for s,v in zip((1,-1),V))
    assert L[1]<H[0]
    n=h
    print('exact axis signs and positive count derivative',l,h,flush=True)
assert n==0
print('strict integer threshold drift PASS')
