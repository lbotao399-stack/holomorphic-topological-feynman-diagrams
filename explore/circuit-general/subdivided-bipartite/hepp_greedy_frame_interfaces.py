"""Exact greedy-frame adjacency controls for the actual four-face core."""
from itertools import combinations
from fractions import Fraction as F
from random import Random
from collections import Counter

fam=((0,1,2),(0,1,3),(0,2,3),(1,2,3))
E=((0,1),)+tuple((fam[j][i],4+j) for i in range(3) for j in range(4))
E+=tuple((i,j) for j in (8,9) for i in range(4))
N=len(E);V=10

def greedy(seq):
    par=list(range(V));tree=[];ct=[];nb=[[] for _ in range(V)]
    def rt(i):
        while par[i]!=i:i=par[i]
        return i
    for e in seq:
        a,b=E[e];u,v=rt(a),rt(b)
        if u==v:ct.append(e)
        else:
            par[u]=v;tree.append(e)
            nb[a].append((b,e,1));nb[b].append((a,e,-1))
    out=[]
    for e in ct:
        a,b=E[e];row=[0]*N;row[e]=1
        work=[(b,None,[])]
        while work:
            p,q,path=work.pop()
            if p==a:
                for k,s in path:row[k]=s
                break
            for u,k,s in nb[p]:
                if u!=q:work.append((u,p,(*path,(k,s))))
        out.append(row)
    return set(tree),ct,out

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def orth(rows,roots):
    vs=[]
    for rr in rows:
        v=[F(r)*d for r,d in zip(rr,roots)]
        for w in vs:
            k=dot(v,w)/dot(w,w)
            v=[x-k*y for x,y in zip(v,w)]
        vs.append(v)
    return vs
def parallel(a,b):
    for x,y in zip(a,b):
        if x or y:
            if not x or not y:return False
            k=x/y;break
    else:return False
    return all(x==k*y for x,y in zip(a,b))

rng=Random(4317)
# Cache exact frames by order and equal-pair rank position.
got=Counter()
for item in range(112):
    p=list(range(N));rng.shuffle(p)
    j=rng.randrange(N-1)
    q=p[:];q[j],q[j+1]=q[j+1],q[j]
    roots=[None]*N
    for i,k in enumerate(p):roots[k]=1+(j if i==j+1 else i)
    Ta,ca,Ra=greedy(p);Tb,cb,Rb=greedy(q)
    Q=orth(Ra,roots);W=orth(Rb,roots)
    if Ta!=Tb:
        assert len(Ta^Tb)==2
        assert all(parallel(a,b) for a,b in zip(Q,W))
        got["tree exchange identical lines"]+=1
    elif ca!=cb:
        mismatch=[i for i,(a,b) in enumerate(zip(ca,cb)) if a!=b]
        assert len(mismatch)==2 and mismatch[1]==mismatch[0]+1
        for j,(a,b) in enumerate(zip(Q,W)):
            if j not in mismatch:assert parallel(a,b)
            else:
                steps=Q[mismatch[0]:mismatch[1]+1]
                c=[x-sum(dot(b,w)/dot(w,w)*y for w,y in zip(steps,ws)) for x,*ws in zip(b,*steps)]
                assert not any(c)
        got["cotree exchange same isolated plane"]+=1
    else:
        assert all(parallel(a,b) for a,b in zip(Q,W))
        got["unchanged exact frame lines"]+=1
assert len(got)==3
print(dict(got))
