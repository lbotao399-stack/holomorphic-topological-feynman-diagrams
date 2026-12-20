#!/usr/bin/env python3
"""Exact BBV polynomial and full lower-weight-product rank controls."""
from period_external_hoffman_rank_replay import load as _load,values,coords,hoffman,P,z
from functools import lru_cache
load=lru_cache(maxsize=1)(_load)
def monomials(w,start=0,sys=None):
    S=list(range(3,w+1,2)) if sys is None else sys
    if sys is None:S=[2]+S
    if w==0:yield ()
    else:
        for i in range(start,len(S)):
            k=S[i]
            if k<=w:
                for t in monomials(w-k,i,S):yield (k,)+t
def rank(vectors):
    rows=[]
    for Q in vectors:
        P=dict(Q)
        for a,Z in rows:
            f=P.get(a,0)
            if f:
                for x,z in Z.items():P[x]=P.get(x,0)-f*z
        key=next((x for x,z in P.items() if z),None)
        if key is not None:
            ob=P[key]
            rows.append((key,{x:z/ob for x,z in P.items() if z}))
    return len(rows)
def nested():
    T=load();V=values()
    for n, names in [(8,['P64']),(10,['B11']),(11,['C11','B101']),(12,['B20','B120']),(13,['B111'])]:
        mon=[coords(P(*k),T) for k in monomials(n)]
        new=[coords(V[n][k],T) for k in names]
        a,b=rank(mon),rank(mon+new)
        assert a==len(mon) and b-a==len(names)
        assert (a,b)=={8:(3,4),10:(5,6),11:(7,9),12:(8,10),13:(10,11)}[n]
        print(n,a,b,b-a,names,flush=True)

def full_decomposable():
    T=load();V=values()
    selected={8:['P64'],10:['B11'],11:['B101'],12:['B20','B120'],13:['B111']}
    for n, names in selected.items():
        D=[]
        for j in range(2,n//2+1):
            for a in hoffman(j):
              for b in hoffman(n-j):
                D.append(coords(P(a,b),T))
        E=[coords(V[n][k],T) for k in names]
        if n%2:E=[coords(z(n),T)]+E
        H=[coords(z(*a),T) for a in hoffman(n)]
        h=rank(H)
        assert h==len(H),('deficient formal Hoffman coordinate matrix',n,h,len(H))
        assert rank(H+D+E)==h,('product/target outside full formal Hoffman span',n)
        p,q=rank(D),rank(D+E)
        assert (p,q)=={8:(3,4),10:(6,7),11:(7,9),12:(10,12),13:(13,15)}[n]
        if n==11:
            assert rank(D+[coords(z(11),T),coords(V[11]['C11'],T)])==9
            assert rank(D+E+[coords(V[11]['C11'],T)])==9
        print('decomposable rank',n,p,q,q-p,names,flush=True)
if __name__=='__main__':full_decomposable(); nested()
