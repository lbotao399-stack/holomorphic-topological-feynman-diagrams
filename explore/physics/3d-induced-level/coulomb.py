"""Exact joint abelian tadpole moments by the Coulomb heat semigroup.

moment(ds) returns the normalized mean of the spoke-current monomial
at source one. The actual kernel is the bare scalar times this mean,
with the source power increased by sum(ds).
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import comb, factorial, prod
from pathlib import Path
import json


def rise(a,k):
    return prod((a+i for i in range(k)),start=Q(1))


def derivative(p,R):
    out=defaultdict(Q)
    for (a,b,k,j),c in p.items():
        if R:
            if a:
                out[a-1,b,k,j]+=a*c
            out[a,b,k+1,j]-=c
        elif b:
            out[a,b-1,k,j]+=b*c
        out[a,b,k+2,j+1]+=c/2
    return out


@cache
def apply(n,q,r):
    """Monomials R^a t^b u^k times F^(j) after q V/u and r B/u^2."""
    if q==r==0:
        return {(0,0,0,0):Q(1)}
    p=apply(n,q-1,r) if q else apply(n,0,r-1)
    out=defaultdict(Q)

    def add(d,x=0,y=0,scale=1):
        for (a,b,k,j),c in d.items():
            out[a+x,b+y,k-(1 if q else 2),j]+=scale*c

    dr=derivative(p,True)
    dt=derivative(p,False)
    if q:
        add(dr)
        add(dt,x=1)
    else:
        dtt=derivative(dt,False)
        add(dtt)
        add(derivative(dr,True),scale=-1)
        add(dt,scale=-n-2)
        add(derivative(dt,True),x=1,scale=-2)
        add(dtt,y=1,scale=-2)
    out={key:c for key,c in out.items() if c}
    assert all(a+2*b<=k<=j for a,b,k,j in out)
    return out


@cache
def radial(n,k,j):
    """Integral divided by the unmarked integral, via gamma duplication."""
    nu=n//2+1
    return (Q(factorial(k),2**k)*rise(Q(2*nu-3,2),j-k)
            /rise(Q(2*nu-2,1),2*j-k)*2**(2*j-k))


@cache
def matrix(n,q,r):
    return sum(c*radial(n,k,j) for (_,_,k,j),c in apply(n,q,r).items())


def by_derivatives(ds):
    n=len(ds)
    assert n>=2 and n%2==0 and all(type(d) is int and d>=0 for d in ds)
    table={(0,0):Q(1)}
    for i,d in enumerate(ds,1):
        # Insert the marked coordinate d times at cumulative heat fraction i.
        for _ in range(d):
            new=defaultdict(Q)
            for (q,r),c in table.items():
                new[q,r]+=c
                new[q+1,r]+=2*c
                new[q,r+1]-=c
            table=new
        # Integrate the first i fractions up to the next one.
        table={key:c*i/(i+key[0]+2*key[1]) for key,c in table.items() if c}
    multiplier=prod(rise(Q(3,2),d) for d in ds)/rise(Q(2*n+1,2),sum(ds))
    return multiplier*sum(c*matrix(n,*key) for key,c in table.items())


@cache
def polynomial(ds):
    """Average the ordered uniform fractions and the tilted angular coordinate."""
    n=len(ds)
    # State indices are powers of cumulative time, external radius, 1-2Y.
    state={(0,0,0):Q(1)}
    for i,d in enumerate(ds,1):
        for _ in range(d):
            new=defaultdict(Q)
            for (k,p,a),c in state.items():
                new[k+2,p,a]+=c
                new[k,p+2,a]+=c
                new[k+1,p+2,a]-=2*c
                new[k+2,p+2,a]+=c
                new[k+1,p+1,a+1]+=2*c
                new[k+2,p+1,a+1]-=2*c
            state={w:c for w,c in new.items() if c}
        state={(k,p,a):i*c/(i+k) for (k,p,a),c in state.items()}
    out=defaultdict(Q)
    for (_,p,a),c in state.items():
        k=(a+1)//2
        out[p]+=c*rise(Q(1,2),k)/rise(n//2,k)
    return dict(out)


def moment(ds,path=0):
    """Unit-source moment, including power path on the first edge 0->1."""
    n=len(ds)
    assert n>=2 and n%2==0 and all(type(d) is int and d>=0 for d in (*ds,path))
    v=sum(c*(rise(Q(n+k,2),path+1)-rise(Q(n+k-1,2),path+1))
          for k,c in polynomial(tuple(ds)).items())
    return 2*v*prod(rise(Q(3,2),d) for d in ds)/((path+1)*rise(Q(2*n+1,2),path+sum(ds)))


def all_edges(n,edges):
    """Oriented labels agree with tadpole.md. Count repeats in the edge list."""
    state={(0,)*(n+1):1}
    for i,j in edges:
        assert 0<=i<j<=n+1
        if j==n+1 and i>0:
            form={i:1}
        elif (i,j)==(0,n):
            form={None:1,0:-1}
        else:
            assert j==i+1
            form={0:1}|{k:-1 for k in range(1,i+1)}
        new=defaultdict(int)
        for k,c in form.items():
            for w,q in state.items():
                u=list(w)
                if k is not None:
                    u[k]+=1
                new[tuple(u)]+=q*c
        state=new
    return sum(c*moment(ds[1:],ds[0]) for ds,c in state.items())


def archive():
    base=Path(__file__).resolve().parents[2]/'taxonomy/higher-order-completion'
    data=json.loads((base/'tadpole_all_edges.json').read_text())
    from tadpole import value
    for row in data['moments']:
        edges=[tuple(data['edges'][i]) for i in row['edges']]
        observed=all_edges(4,edges)*value(4)
        assert observed==Q(row['value'].get('sqrtpi^4','0')),(edges,observed,row)
    return len(data['moments'])


def check(n,depth):
    count=0
    for d in range(depth+1):
        for word in combinations_with_replacement(range(n),d):
            ds=tuple(word.count(i) for i in range(n))
            value=moment(ds)
            assert value==by_derivatives(ds)>0
            swapped=ds[::-1]
            assert value==moment(swapped)
            if d<depth:
                assert sum(moment(tuple(a+(i==j) for i,a in enumerate(ds))) for j in range(n))==value
            for path in (1,2,3):
                v=moment(ds,path)
                assert v==sum((-1)**j*comb(path,j)*moment(swapped,j) for j in range(path+1))
                assert 0<v<value
            count+=1
    assert count==comb(n+depth,depth)
    return [n,depth,count]


if __name__=='__main__':
    settings=((2,7),(4,5),(6,4),(8,3),(10,3))
    tests=[[0,0,0,0],[2,0,1,2],[1,0,2,0,1,3],[0,1,0,2,2,0,1,0],[1]*10]
    print(json.dumps(dict(archive=archive(),checks=[check(n,d) for n,d in settings],
                          samples=[[ds,*[str(moment(ds,j)) for j in range(4)]] for ds in tests]),
                     indent=2))
