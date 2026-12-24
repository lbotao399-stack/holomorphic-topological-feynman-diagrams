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


Z=(F(0),F(0))
def even(P):
    assert all(j%2==0 for v,h,j in P)
    return {(v,h,j//2):q for (v,h,j),q in P.items()}
assert set(map(int,U))==set(range(4,16))
for a in range(4,16):
    W=U[str(a)];Y=(F(a,8),F(a+1,8));VV=tuple(y*y for y in Y)
    Q,Dh,Dt=map(even,(H,Hh,Ht));MAX={}
    for (v,h,j),q in H.items():
        add(MAX,(v,h,j),(v+h),q)
        if h:add(MAX,(v,h-1,j),-h*Y[1],q)
    MAX=even(MAX)
    prior=None;edge=F(0)
    assert len(W['tubes'])==16
    for b,c,l,u,x in W['tubes']:
        b,c,l,u,x=map(F,(b,c,l,u,x));T=(b,c);X=(l,u)
        assert b==edge and b<c and l>Y[1] and l<u
        if prior:assert max(prior[0],l)<min(prior[1],u)
        M={k:defaultdict(F,q) for k,q in MAX.items()}
        for k,q in Q.items():add(M,k,-x,q)
        support(Q,(T,(l,l),VV),1);support(Q,(T,(u,u),VV),-1)
        support(Dh,(T,X,VV),-1);support(Dt,(T,X,VV),1);support(M,(T,X,VV),-1)
        support(Ax,(T,Z,Y),1)
        prior=X;edge=c
    assert edge==F(1,7)
    E=[tuple(map(F,x)) for x in W['early']];assert len(E)==7
    for r,(l,u) in enumerate(E,1):
        T=(F(1,r),)*2
        support(G,(T,(l,l),Y),1);support(G,(T,(u,u),Y),-1);support(Ax,(T,Z,Y),1)
    for n,((l,u),(L,U1)) in enumerate(zip(E,E[1:]),1):
        if U1>=l:
            assert L<l<=U1<u
            D={}
            for (v,i,j),q in G.items():add(D,(0,i,j),F(1,n)**v-F(1,n+1)**v,q)
            support(D,(Z,(l,U1),Y),1)
        if n*u>=(n+1)*L:
            m=(n+1)*L;M=n*u
            assert n*l<m<=M<(n+1)*U1
            D={}
            for (v,i,j),q in G.items():add(D,(0,i,j),F(1,n)**(v+i)-F(1,n+1)**(v+i),q)
            support(D,(Z,(m,M),Y),-1)
    print('all 16 tubes and early joins verified on reciprocal gauge band',*map(str,Y),flush=True)
print('wide monotonicity strict for every fixed g in [1/2,2] and all positive integer counts')
