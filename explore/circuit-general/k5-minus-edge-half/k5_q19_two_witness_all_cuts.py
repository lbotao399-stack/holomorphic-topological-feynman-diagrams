#!/usr/bin/env python3
"""Brute all proper edge-subset strict convergence of both sparse q19 witnesses."""
from collections import Counter
from itertools import combinations
from k5_q19_first_positive_ten_rows import ROWS,N,POS,COTREES
from k5_q19_second_positive_eleven_rows import SOURCE,recipe
E=tuple(combinations(range(5),2))

def subset_cycles():
    O=[]
    for m in range(1,(1<<10)-1):
        J=tuple(i for i in range(10) if m&(1<<i))
        P=list(range(5));rank=0
        def find(k):
            while P[k]!=k:k=P[k]
            return k
        for k in J:
            i,j=E[k];a,b=find(i),find(j)
            if a!=b:P[b]=a;rank+=1
        O.append((J,len(J)-rank))
    assert len(O)==1022
    return tuple(O)

def obtained():
    Z={(19,tuple(map(int,x))) for x in ("1289889282","1289899281")}
    for w,kind,label,v,j in recipe:
        a=tuple(map(int,label))
        if kind=="marked":
            Z.add((N-2,a))
            for C in COTREES:
                if v in C:Z.add((N,tuple(x+(k in C) for k,x in enumerate(a))))
        else:
            Z.add((N,a))
            f=POS[tuple(sorted((v,j)))]
            for k in range(5):
                if k in (v,j):continue
                r=POS[tuple(sorted((v,k)))];t=POS[tuple(sorted((j,k)))]
                for u in (t,f):
                    y=list(a);y[r]-=1;y[u]+=1;Z.add((N,tuple(y)))
    return Z

P=subset_cycles();Z=obtained();minimum={}
for n,a in sorted(Z):
    assert min(a)>=1 and sum(a)==3*n
    m=min(2*sum(a[j] for j in s)-n*h for s,h in P)
    assert m>0,(a,n,m)
    minimum[n]=min(minimum.get(n,m),m)
print("strict all 1022 proper subsets independently verified",
      dict(Counter(n for n,a in Z)),"minimum doubled margin",minimum)
