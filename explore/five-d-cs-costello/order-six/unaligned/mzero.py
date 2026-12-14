"""Conformal edge reflections and odd wheels with mixed spokes.

p is the tuple of fifteen doubled powers in EDGES order. Return coefficients
of sqrt(pi) times 1, pi**2, pi**4, with three normalized integrations.
"""
from collections import Counter
from functools import cache, lru_cache
from fractions import Fraction
from importlib.util import spec_from_file_location, module_from_spec
from itertools import combinations
from math import factorial, prod
from pathlib import Path

from flint import fmpq as Q


HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("aligned_wheel", HERE.parent/"aligned/wheel.py")
w=module_from_spec(spec)
spec.loader.exec_module(w)
V=range(6)
EDGES=tuple(combinations(range(4),2))+tuple((i,j) for j in (4,5) for i in range(4))+((4,5),)
IDX={f:k for k,e in enumerate(EDGES) for f in (e,e[::-1])}
TRIANGLES=tuple(tuple(IDX[e] for e in combinations(tri,2)) for tri in combinations(V,3))
# Vertices 1,2,A,B,X,Y numbered 0,...,5.
FIRST=((4,0,2),)
OTHER=(((0,2,5),(2,0,4)),((1,2,4),(3,0,4)))


def strict(p):
    return (max(p)<13 and all(sum(p[k] for k in tri)<26 for tri in TRIANGLES)
            and all(sum(p[IDX[i,j]] for i in V if i!=j)==26 for j in V))


def flip(p,c,x,y):
    a=[j for j in V if j!=c and p[IDX[j,c]]]
    if len(a)!=4 or x not in a or y not in a or min(p[IDX[j,c]] for j in a)<1:
        return
    z,t=[i for i in a if i not in (x,y)]
    delta=p[IDX[x,c]]+p[IDX[y,c]]-13
    q=list(p)
    for i,j,h in ((x,c,-1),(y,c,-1),(z,c,1),(t,c,1),(x,y,1),(z,t,-1)):
        q[IDX[i,j]]+=h*delta
    if not strict(q):
        return
    ratio=Q(1)
    shift=0
    for i in a:
        u,v=p[IDX[i,c]],q[IDX[i,c]]
        ratio*=w.gamma(v)/w.gamma(u)
        shift+=v%2-u%2
    return tuple(q),ratio,shift


def wheel(p):
    assert len(p)==15 and strict(p)
    for sequence in ((FIRST,) if p[14]==0 else OTHER):
        row=p
        prefactor=Q(1)
        shift=0
        for step in sequence:
            data=flip(row,*step)
            if not data:
                break
            row,f,d=data
            prefactor*=f
            shift+=d
        else:
            for order in ((2,4,3,5,0),(0,2,1,3,4)):
                i,j,k,l,t=order
                if row[IDX[i,k]] or row[IDX[j,l]]:
                    continue
                rim=tuple(row[IDX[a,b]] for a,b in ((i,j),(j,k),(k,l),(l,i)))
                if not all(x%2 for x in rim):
                    continue
                hub=tuple(row[IDX[t,a]] for a in (i,j,k,l))
                assert sum(hub)+sum(rim)==52
                assert shift==4
                return rim,hub,prefactor,sequence
    raise ValueError(p)


@cache
def gamma(x):
    return w.gamma(x) if x>0 else 2*gamma(x+2)/x


@cache
def initial(node,k):
    # The series starts at s=11/2 and the pole lies at node/2.
    if node%2==0:
        return w.initial(node//2,k)
    assert node<11
    return -sum(Q(1,t**k) for t in range(1,(11-node)//2))


@lru_cache(maxsize=16384)
def angular(nodes):
    # Two parallel arithmetic progressions of half-poles. The radial
    # residue has already been evaluated before summing harmonic degrees.
    n=len(nodes)
    u,v=w.radial(nodes,nodes)
    X=w.X
    u=u(2*X)*(2**(2*n-1))*w.M
    v=v(2*X)
    g=u.gcd(v)
    u,v=u//g,v//g
    assert u.degree()+2<=v.degree() and u(-X)*v==u*v(-X)
    sums=Counter()
    result=Counter()
    degree=0
    for root,power in v.roots():
        node=int(2*root)
        assert 2*root==node and power<=3
        degree+=power
        den=(v//((X-root)**power))(X+root)
        num=u(X+root)
        a=[]
        for r in range(power):
            h=(num[r]-sum(a[i]*den[r-i] for i in range(r)))/den[0]
            a.append(h)
            k=power-r
            result[0]+=initial(node,k)*h
            sums[node%2,k]+=h
    assert degree==v.degree()
    for (integer,k),h in sums.items():
        if not h:
            continue
        assert k%2==0
        zeta=(-1)**(k//2+1)*2**(k-1)*w.bernoulli(k)/factorial(k)
        result[k]+=h*zeta*(1 if integer else 2**k-1)
    assert not result[4] and not result[6], (nodes,result)
    return tuple(result[k] for k in (0,2,4))


def evaluate(rim,hub):
    ds=tuple((11-b)//2 for b in rim)
    assert min(ds)>=0 and sum(ds)>=3
    centers=w.shifts(rim,hub,0,0)
    assert w.margin(rim,centers)>0
    nodes=tuple(sorted(a for t,d in zip(centers,ds) for a in range(t-d,t+d+1,2)))
    key=min(tuple(i-nodes[0] for i in nodes),tuple(nodes[-1]-i for i in reversed(nodes)))
    assert max(Counter(nodes).values())<=2
    scale=w.gamma(13)*prod(Q(factorial(d))/gamma(b) for d,b in zip(ds,rim))
    return tuple(x*scale for x in angular(key))


def period(p):
    rim,hub,factor,_=wheel(p)
    return tuple(Fraction(str(factor*x)) for x in evaluate(rim,hub))
