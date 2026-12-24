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
P=[(a+b,k-j,v,c*comb(k,j)) for k,row in enumerate(C) for j in range(k+1) for a,v in enumerate(row) for b,c in raw(j).items() if v and c]
assert max(k for k,j,v,c in P)<=7
@cache
def coord(i,n,a,o):
    l,h=o
    return sum(F(comb(i,k)*comb(a,k),comb(n,k))*l**(i-k)*(h-l)**k for k in range(min(i,a)+1))
def controls(T,Y,dt=0,dy=0,combined=False):
    U=([(i,j,x*(i+j),v) for i,j,v,x in P] if combined else [(i-dt,j-dy,x*factorial(i)*factorial(j)/F(factorial(i-dt)*factorial(j-dy)),v) for i,j,v,x in P if i>=dt and j>=dy])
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

previous=None
for r,V in enumerate(W['early'],1):
    l,h=map(F,V);T=(F(1,r),)*2
    assert controls(T,(l,l))[0]>0>controls(T,(h,h))[1] and controls(T,(0,0))[0]>0
    if previous:
        pl,ph,old=previous
        assert h<pl and r*l>old*ph
    previous=l,h,r
assert previous[2]==7
edge=F(0);prior=None
for item in W['tubes']:
    l,h,w0,w1=map(F,item)
    assert l==edge and l<h and 0<w0<w1
    if prior:assert max(prior[0],w0)<min(prior[1],w1)
    R=(l,h);B=(w0,w1)
    assert controls(R,(0,0))[0]>0 and controls(R,(w0,w0))[0]>0>controls(R,(w1,w1))[1]
    assert controls(R,B,dy=1)[1]<0<controls(R,B,dt=1)[0]
    assert controls(R,B,combined=True)[1]<0
    edge=h;prior=B
    print('strict exact unit-gauge tube',l,h,flush=True)
assert edge==F(1,7)
print('unit gauge: raw source rises, scaled source falls, on all integer counts')
