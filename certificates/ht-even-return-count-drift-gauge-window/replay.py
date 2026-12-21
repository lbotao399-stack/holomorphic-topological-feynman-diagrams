from collections import defaultdict
from functools import cache
from fractions import Fraction as F
from math import comb
from itertools import product
from pathlib import Path
import json,sys
A=json.loads(Path(sys.argv[1]).read_text());U=json.loads(Path(sys.argv[2]).read_text())
C=[[{n:F(v) for n,v in q.items()} for q in L] for L in A['rows']]
I={n:tuple(map(F,v)) for n,v in A['outwardPrimitiveIntervals'].items()}
mu={0:{0:F(1)},2:{1:F(1,6)},4:{2:F(1,12),3:-F(1,60)},6:{3:F(5,72),4:-F(1,24),5:F(1,126)}}
def add(L,k,x,q):
    if k not in L:L[k]=defaultdict(F)
    if x:
        for u,v in q.items():L[k][u]+=x*v
H={}
for k,P in enumerate(C):
    for v,D in enumerate(P):
        for j,M in mu.items():
            if j>k:continue
            for s,f in M.items():add(H,(v+s,k-j,j),comb(k,j)*f,D)
Ht={};Hh={};K={};Ax={};G={}
for (v,i,j),q in H.items():
    if v:add(Ht,(v-1,i,j),v,q)
    if i:add(Hh,(v,i-1,j),i,q);add(K,(v,i-1,j+1),-i,q)
    add(K,(v,i,j),i+v,q)
    add(Ax,(v,0,i+j),1,q)
    for h in range(i+1):add(G,(v,h,j+i-h),comb(i,h),q)

@cache
def bn(k,n,i,l,u):
    return sum(F(comb(k,j)*comb(i,j),comb(n,j))*l**(k-j)*(u-l)**j for j in range(min(k,i)+1))
def support(P,b,s):
    n=[max(k[i] for k in P) for i in range(3)]
    B=[]
    for q,(l,u) in zip(n,b):
        B.append([[bn(k,q,i,l,u) for k in range(q+1)] for i in (range(q+1) if l!=u else (0,))])
    best=None
    for W in product(*B):
        L=defaultdict(F)
        for k,q in P.items():
            f=W[0][k[0]]*W[1][k[1]]*W[2][k[2]]*s
            if f:
                for u,v in q.items():L[u]+=f*v
        c=sum(min(x*y for y in I[n]) for n,x in L.items() if x)
        best=c if best is None else min(best,c)
    assert best>0,best
    return best

Y=(F(19,20),F(21,20));Z=(F(0),F(0))
prior=None;edge=F(0)
for a,b,l,u in U['tubes']:
    a,b,l,u=map(F,(a,b,l,u));T=(a,b);X=(l,u)
    assert a==edge and l>Y[1] and l<u
    if prior:assert max(prior[0],l)<min(prior[1],u)
    support(H,(T,(l,l),Y),1)
    support(H,(T,(u,u),Y),-1)
    support(Hh,(T,X,Y),-1)
    support(Ht,(T,X,Y),1)
    support(K,(T,X,Y),-1)
    support(Ax,(T,Z,Y),1)
    print('exact gauge-window count tube',a,b,flush=True)
    prior=X;edge=b
assert edge==F(1,7)
prior=None
E=[tuple(map(F,q)) for q in U['early']]
for r,(l,u) in enumerate(E,1):
    T=(F(1,r),)*2
    support(G,(T,(l,l),Y),1);support(G,(T,(u,u),Y),-1);support(Ax,(T,Z,Y),1)
    if prior:
        assert prior[1]*(r-1)<l*r
        if r<7:assert u<prior[0]
    prior=l,u
assert len(E)==7
a,b=E[5];c,d=E[6]
assert c<a<d<b
D={}
for (v,p,j),q in G.items():add(D,(0,p,j),F(1,6)**v-F(1,7)**v,q)
assert support(D,(Z,(a,d),Y),1)>40003
print('all positive integer counts, fixed gauge [20/21,20/19], strict both directions PASS')
