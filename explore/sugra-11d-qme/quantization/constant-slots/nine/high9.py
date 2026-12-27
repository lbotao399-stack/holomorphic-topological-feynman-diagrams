"""Highest orbit of the unique weight-seven marked class."""
from frame9 import *
from functools import lru_cache
top=(12,-2,-3)
@cache
def induced(w):
    if w==top:
        x=cohom(4,top)[0]
        assert len(x)==1
        return x
    if not multiplicity(top,w):
        return []
    out=[]
    for i,j in ((1,0),(2,1)):
        prev=adj(w,j,i)
        src=induced(prev)
        if not src: continue
        x=[{} for _ in src]
        for t in basis(4,w):
            values=move((9,9,t),i,j,0)
            if not values: continue
            for k,y in enumerate(src):
                d=sum(y.get(z,0)*a for (_,_,z),a in values.items())%P
                if d:x[k][t]=d
        out.extend(x)
    return out
def input_columns():
    F=[]
    for q in (10,11,12):
        for u,v,w in states(4,7,q):
            for x in induced(w):
                F.append((q,{(u,v,t):a for t,a in x.items()}))
        print('induced',q,len(F),flush=True)
    return F
def project_one(X,M,r):
    Y=rows(4,8,r,11)
    A=[[0]*len(Y) for _ in X]
    for drop in (0,1):
        project(Y,drop+1,1,[(x,1,v) for (q,x),v in zip(X,A) if q==r+drop])
    M.extend(map(list,zip(*A)))
    print('rows',r,len(Y),rank(M),flush=True)
if __name__=='__main__':
    X=input_columns()
    M=[]
    for r in (9,10,11): project_one(X,M,r)
    print('ranks',rank(M))
    assert rank(M) == 16
