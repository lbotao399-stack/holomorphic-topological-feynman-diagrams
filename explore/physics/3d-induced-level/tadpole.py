"""Exact abelian tadpole controls, with every edge orientation recorded."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod, comb
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/'code'))
from htk import brute
from htk.graph import Graph
from htk.linalg import det
from fan_sign import moments


def graph(n):
    edges=[(0,1)]
    for i in range(1,n):
        edges.extend(((i,i+1),(i,n+1)))
    edges.extend(((0,n),(n,n+1)))
    return Graph(n+2,edges)


def pfaffian(n,seed):
    G=graph(n)
    t=[F((3*i+seed)**2+2,i+1) for i in range(G.ne)]
    sources=[(seed,)]+[(0,)]*n+[(-seed,)]
    raw=brute.density(G,t,sources,T=1,check_basic=True)
    full=brute.laplacian(G,t)
    U=det(full)*prod(t)
    forests=det([row[1:] for row in full[1:]])*prod(t)
    assert U>0 and forests>0
    h=n//2
    coeff=F(prod(range(1,n,2)),2**h)*seed**n
    coeff*= (forests*prod(t[j] for j,e in enumerate(G.edges) if e[1]==n+1))**(h-1)
    assert raw.same_as(brute.Density(coeff/U**n,U))
    return G.ne


def archived():
    data=json.loads((ROOT/'explore/taxonomy/higher-order-completion/tadpole_moments.json').read_text())
    g=Graph(6,data['edges'])
    raw={tuple(p):F(c) for p,c in data['bare_numerator']}
    check={}
    for chosen in combinations(range(9),4):
        sub=[[g.incidence()[i][j] for j in range(1,5)] for i in chosen]
        if det(sub):
            p=tuple(int(i not in chosen)+int(v==5) for i,(u,v) in enumerate(g.edges))
            check[p]=F(3,4)
    assert raw==check
    assert data['moments'][0]['edges']==[]
    assert F(data['moments'][0]['value']['sqrtpi^4'])==value(4)
    return len(check)


def value(n):
    return F(2**(n-1)*n*factorial(n),(n-1)*factorial(n//2)**2*factorial(2*n))


def rise(a,b):
    return prod(a+j for j in range(b))


def signs(n):
    path=[2,0]
    other=[0]
    for j in range(2,n+1):
        path[-1:-1]=[2*j,2*j-1]
        other.extend((2*j-2,2*j-1))
    path.extend((2*n+1,1))
    other.extend((2*n,2*n+1,1))
    counts=[sum(a>b for a,b in combinations(x,2)) for x in (path,other)]
    assert counts==[5*n-2,2*n]
    return counts


def radial(n):
    # Check the Fourier integral by the simple upper-half-plane residues.
    h=n//2
    for ell in (0,1,2,7,20):
        a=ell+F(1,2)
        residues=sum(F(1,2*(a+i)*prod((a+j)**2-(a+i)**2
                                      for j in range(n+1) if j!=i))
                     for i in range(n+1))
        beta=F(comb(2*n,n),rise(2*a,2*n+1))
        assert residues==beta
        mult=F((2*ell+n+1)*rise(ell+1,n),factorial(n+1))
        summand=mult*beta/comb(2*n,n)
        pref=F(1,2**(2*n+1)*factorial(n+1))
        def tail(x,pref=pref):
            return pref*(1/rise(x,n-1)+1/rise(x+1,n-1))/(n-1)
        assert summand==tail(a)-tail(a+1)
    # Half-gamma powers after dividing out pi**h.
    half=F(1,2)
    pref=F(prod(range(1,n,2)),2**h)*rise(half,h)**(n+1)
    pref/=2**n*rise(half,n)
    pref*=(2/rise(half,h+1))**n*(n+1)**(n+1)*comb(2*n,n)
    assert pref*tail(half)==value(n)
    return [n,*signs(n),str(value(n))]


def fan(n,max_order):
    M=moments(n)
    checked=[]
    for j in range(1,max_order+1,2):
        pivot=sum((-1)**i*comb(j,i)*M(j-i,i,0,0) for i in range(j+1))
        assert pivot>0
        checked.append(str(pivot))
    return [n,*checked]


if __name__=='__main__':
    report=dict(archived_terms=archived(),
                cofactors=[[n,sum(pfaffian(n,seed) for seed in (1,3,5))]
                           for n in (2,4,6)],
                scalar=[radial(n) for n in range(2,42,2)],
                fan_pivots=[fan(n,9) for n in (2,4,6,8)])
    print(json.dumps(report,indent=2))
