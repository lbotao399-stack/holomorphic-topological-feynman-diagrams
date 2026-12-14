"""Aligned wheel for arbitrary odd dimension and a polynomial diagonal."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from importlib.util import module_from_spec,spec_from_file_location
from math import factorial as fact,prod
from pathlib import Path
import json

from flint import fmpq as Q, fmpq_poly as Poly

HERE=Path(__file__).resolve().parent
spec=spec_from_file_location('aligned_wheel',HERE.parent/'aligned/wheel.py')
w=module_from_spec(spec)
spec.loader.exec_module(w)
X=w.X
radial=lru_cache(8192)(w.radial.__wrapped__)
w.parts=lru_cache(8192)(w.parts.__wrapped__)


def gamma(t):
    if t>0:
        return w.gamma(t)
    assert t%2
    return prod(Q(2,k) for k in range(t,0,2))


def geometry(v):
    a,b,c,d,e,f,g,h,i=v
    n=sum(v)//4
    assert n%2 and 4*n==sum(v) and min(v)>0 and max(v)<n
    rim=(a,2*n-a-c-h,2*n-b-e-i,b)
    hub=(d,c,2*n-c-i-d-g,i)
    assert all(x%2 and x<n for x in rim) and all(x%2==0 for x in hub)
    power=(a+b+d+f-2*n)//2
    assert sum(hub)+sum(rim)==4*n+2*power and power>=0
    assert sum(rim)-2*power<3*n
    return n,rim,hub,power


def centers(n,rim,hub,h,j):
    total=0
    out=[]
    for i in range(4):
        total+=n-hub[i]-(rim[i]+rim[i-1])//2
        total+=h+j if i==0 else h-j if i==2 else 0
        out.append(total)
    assert total==0
    return tuple(out)


@lru_cache(128)
def moves(n,h):
    if not h:
        return {(0,0):(w.ONE,w.ONE)}
    out={}
    for (delta,j),(a,b) in moves(n,h-1).items():
        s=X+delta
        for sign in (1,-1):
            w.combine(out,(delta,j+sign),a,b)
            w.combine(out,(delta+sign,j),-a*(s+sign*Q(n-2,2)),b*s)
    return out


@lru_cache(128)
def multiplicity(n):
    return 2*X*prod(X*X-Q(i*i,4) for i in range(1,n-2,2))/fact(n-2)


def spectral(n,rim,hub,h):
    ds=[(n-2-b)//2 for b in rim]
    for j in {-h,h}:
        assert w.margin(rim,centers(n,rim,hub,h,j))>0
    out={}
    for (delta,j),(a,b) in moves(n,h).items():
        left,right=[],[]
        for i,(center,d) in enumerate(zip(centers(n,rim,hub,h,j),ds)):
            t=delta if i>=2 else 0
            left.extend(range(center-d-t,center+d-t+1,2))
            right.extend(range(center-d+t,center+d+t+1,2))
        low=min(left+right)
        assert all((t-low)%2==0 for t in left+right)
        l,r=[tuple(sorted((t-low)//2 for t in col)) for col in (left,right)]
        u,v=radial(l,r)
        w.combine(out,0,a*u,b*v)
    u,v=out[0]
    u*=multiplicity(n)
    g=u.gcd(v)
    u,v=u//g,v//g
    assert u.degree()+2<=v.degree()
    assert u(-X)*v==u*v(-X)
    assert all(u(Q(i,2))==0 for i in range(1,n-2,2))
    return u,v


@lru_cache(65536)
def period(v):
    n,rim,hub,h=geometry(v)
    factor=prod(map(gamma,v))*prod(Q(fact((n-2-b)//2))/gamma(b) for b in rim)
    u,d=spectral(n,rim,hub,h)
    # Sum the full half-integer lattice and divide by two.
    out=Counter()
    total=0
    for a,r in d.roots():
        assert a==int(a) and r<=7
        total+=r
        if r<2:
            continue
        p,q=u(X+a),(d//((X-a)**r))(X+a)
        coeff=[]
        for l in range(r-1):
            x=(p[l]-sum(coeff[t]*q[l-t] for t in range(l)))/q[0]
            coeff.append(x)
            out[r-l]+=x
    assert total==d.degree()
    return tuple(Fraction(str(factor*out[k]*z)) for k,z in
                 ((2,Q(1,2)),(4,Q(1,6)),(6,Q(1,15))))


if __name__=='__main__':
    for v,expected in map(json.loads,(HERE.parent/'aligned/wheel.jsonl').read_bytes().splitlines()):
        assert list(period(tuple(v)))==[Fraction(dict(expected).get(k,'0')) for k in (1,3,5)]
    print(period.cache_info())
