"""Cold check for the path-coloured K4 and its K5-e boundary sums."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod
import sys


def loops(edges,S):
    parent=list(range(1+max(max(e) for e in edges)))
    def root(i):
        while parent[i]!=i:
            i=parent[i]
        return i
    n=0
    for i in S:
        a,b=map(root,edges[i])
        if a==b:n+=1
        else:parent[b]=a
    return n


def bounds(edges,a,q):
    n=len(edges)
    return min(sum(a[i] for i in S)-q*loops(edges,S)
               for k in range(1,n) for S in combinations(range(n),k))


def cotrees(edges):
    n=len(edges)
    little=n-1-max(max(e) for e in edges)
    # Vertex labels may be nonconsecutive after contraction; only call on K4/K5-e.
    return [C for C in combinations(range(n),little+1)
            if loops(edges,[i for i in range(n) if i not in C])==0]


def boundary():
    edges=((0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4))
    COT=cotrees(edges)
    assert len(COT)==75  # K5-e: 125-50 spanning trees.
    Q=F(3,2)
    for e in [(1,2),(1,3),(1,4)]:
        m=edges.index(e)
        b=[F(1,2)]+[F(1)]*8;b[m]=F(0)
        rows=[tuple(x+(k in C) for k,x in enumerate(b)) for C in COT if m in C]
        assert len(set(rows))==len(rows)==40 and all(sum(a)==5*(Q+1) for a in rows)
        assert min(bounds(edges,a,Q+1) for a in rows)==F(1,2)
        aa,bb=e
        red=tuple(tuple(sorted((aa if i==bb else i,aa if j==bb else j))) for k,(i,j) in enumerate(edges) if k!=m)
        assert bounds(red,[x for k,x in enumerate(b) if k!=m],Q)==F(1,2)
        counts=Counter(red)
        double={f for f,n in counts.items() if n==2}
        assert len(counts)==6 and len(double)==2
        half=double|{red[0]}
        # Each double contracts to index 1/2 with beta factor pi.
        d=Counter(i for f in half for i in f)
        assert sorted(d.values())==([1,1,1,3] if e==(1,2) else [1,1,2,2])
        print("mark",e,"40 convergent cotrees, min margin 1/2, half-edge degrees",sorted(d.values()))
    print("path upper sum = (2/3)*pi**2 * contracted K4 path period")


def numerical():
    import mpmath as mp
    mp.mp.dps=75
    val=128*mp.dirichlet(4,[0,1,0,-1])+mp.mpf(16)/3*mp.pi**2*mp.catalan
    val2=64*mp.quad(lambda x: mp.log(x)**2/(1-x*x)*(mp.pi/2-2*mp.atan(x)),[0,.1,.5,.9,1])
    assert abs(val-val2)<mp.mpf("1e-69")
    print("angular/contour numerical agreement:",mp.nstr(val,63))


def schwinger():
    import numpy as np
    from scipy.stats import qmc
    edges=tuple(combinations(range(4),2))
    a=tuple(F(1,2) if e in ((0,1),(1,2),(2,3)) else F(1) for e in edges)
    Q=F(3,2)
    assert bounds(edges,a,Q)==F(1,2)
    COT=cotrees(edges)
    assert len(COT)==16
    stats=Counter()
    for perm in permutations(range(6)):
        E=[tuple(sum(i in C for i in perm[:j+1]) for j in range(5)) for C in COT]
        emin=tuple(min(x[j] for x in E) for j in range(5))
        assert emin in E
        sig=tuple(sum(a[i] for i in perm[:j+1])-Q*e for j,e in enumerate(emin))
        assert min(sig)>0
        R=tuple(sorted(tuple(x-y for x,y in zip(e,emin)) for e in E))
        stats[sig,R]+=1
    print("projective sectors",sum(stats.values()),"grouped signatures",len(stats))
    for seed in (12,31):
        Y=qmc.Sobol(d=5,scramble=True,seed=seed).random_base2(14)
        answer=0.
        for (sig,mon),n in stats.items():
            X=Y**np.array([float(1/x) for x in sig])
            XP=[(np.ones(len(X)),)+tuple(X[:,j]**k for k in range(1,max(e[j] for e in mon)+1)) for j in range(5)]
            U=sum(prod(XP[j][k] for j,k in enumerate(e)) for e in mon)
            answer += n*float(1/prod(sig))*np.mean(U**(-1.5))
        print("independent Schwinger quadrature",seed,answer,flush=True)
        assert abs(answer-174.799398940397)<0.02


if __name__=="__main__":
    boundary()
    numerical()
    if "--schwinger" in sys.argv:schwinger()
