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


def det(a):
    M=[list(map(F,r)) for r in a]; d=F(1); n=len(M)
    for i in range(n):
        j=next((j for j in range(i,n) if M[j][i]),None)
        if j is None:return F(0)
        if j!=i:M[i],M[j]=M[j],M[i];d=-d
        p=M[i][i];d*=p
        for k in range(i+1,n):
            c=M[k][i]/p
            for l in range(i+1,n):M[k][l]-=c*M[i][l]
    return d

def run():
    C=greedy(tuple(range(N)))[2]
    rng=Random(89271); checks=Counter(); minSigma=None; minA=None; maxBlocks=0; rows_hist=Counter()
    for nu in range(192):
        order=list(range(N));rng.shuffle(order)
        _,piv,rows=greedy(order);idx={j:i for i,j in enumerate(order)}
        cuts=set(rng.sample(range(N-1),nu%7))
        rs=[F(0) if i in cuts else F(rng.randrange(1,4),4) for i in range(N-1)]
        def prod(a,b):
            p=F(1)
            for j in range(a,b):p*=rs[j]
            return p
        Z=[[F(c)*prod(idx[e],idx[j]) if c else F(0) for e,c in enumerate(row)]
            for j,row in zip(piv,rows)]
        assert all(row[j]==1 for j,row in zip(piv,Z))
        A=[[dot(c,z) for z in Z] for c in C]
        d=abs(det(A)); assert d
        G=[[dot(a,b) for b in Z] for a in Z]
        ds=d*d/det(G)
        assert ds>0
        minSigma=ds if minSigma is None else min(minSigma,ds)
        minA=d if minA is None else min(minA,d)
        if nu%7:
            # Each normalized row lies entirely in the block containing its pivot.
            for j,row in zip(piv,Z):
                for e,w in enumerate(row):
                    if w:assert not any(idx[e]<=i<idx[j] for i in cuts)
        ends=sorted((*cuts,N-1)); blocks=[]; start=0
        lower=set()
        for end in ends:
            block=set(order[start:end+1]); before=set(lower);lower.update(block)
            def cr(es):
                pa=list(range(V));loops=0
                def rt(i):
                    while pa[i]!=i:i=pa[i]
                    return i
                for e in es:
                    i,j=map(rt,E[e])
                    if i==j:loops+=1
                    else:pa[i]=j
                return loops
            got=sum(e in block for e in piv)
            assert got==cr(lower)-cr(before)
            blocks.append(got);start=end+1
        assert sum(blocks)==len(C)==12
        maxBlocks=max(maxBlocks,len(blocks));rows_hist.update(blocks)
        checks[len(cuts)]+=1
    print("nonzero exact rank of global projected fixed cycle frame across flags",dict(sorted(checks.items())))
    print('all block cycle-row counts, histogram',dict(sorted(rows_hist.items())), 'max blocks',maxBlocks)
    print('min |det(C Z^T)|',minA,'min det(C Pi C^T)',minSigma)
if __name__=='__main__':run()
