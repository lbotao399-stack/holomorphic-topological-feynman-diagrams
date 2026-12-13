"""Exact sum of every Wilson ordering on a path with one attachment per vertex.

weighted_path(jets,p,q) uses path order for the derivatives, and z**p,z**q
as the two tests. The scalar includes heat and orientation normalizations.
No color or Wilson connection coefficients are applied.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import permutations
from math import comb, factorial as fac, prod
import json


def clean(f):
    return {k:v for k,v in f.items() if v}


@cache
def associated(l,m):
    """The |m|th derivative of the Legendre polynomial, ascending exponents."""
    n = abs(m)
    return {l-2*k-n: Q((-1)**k*fac(2*l-2*k),
                        2**l*fac(k)*fac(l-k)*fac(l-2*k-n))
            for k in range((l-n)//2+1)}


def legendre(f,m):
    """Triangular polynomial decomposition at one fixed rotation weight."""
    f = dict(f)
    while f:
        k = max(f)
        l = k+abs(m)
        P = associated(l,m)
        coefficient = Q(f[k])/P[k]
        yield l,coefficient
        for degree,v in P.items():
            f[degree] = f.get(degree,0)-coefficient*v
        f = clean(f)


def lower(f,m):
    """Action of 2y d_z - bar z d_y at rotation weight m."""
    ans = Counter()
    for k,w in f.items():
        if m>0:
            ans[k+1] += (2*m+k)*w
        if k:
            ans[k-1] -= k*w
    return clean(ans)


def transfer(f,m):
    out = Counter()
    for l,w in legendre(f,m):
        row = lower(associated(l,m),m)
        if l==-m:
            assert not row
            continue
        factor = w/((l+m)*(l+1-m))
        for k,v in row.items():
            out[k] += factor*v
    return clean(out)


def multiply(f,m,j):
    """Multiply by bar z**j, restoring the chosen azimuthal factor."""
    for _ in range(min(max(m,0),j)):
        row = Counter()
        for k,w in f.items():
            row[k] += w
            row[k+2] -= w
        f = clean(row)
    return f


def rising(j):
    return Q(fac(2*j+1),4**j*fac(j))


def weighted_path(jets,p,q):
    """Normalized, uncolored sum over all Wilson line orderings."""
    v = len(jets)
    assert v>=2 and p>0 and q>0 and min(jets)>=0 and p+q==v-1+sum(jets)
    f,m = {0:Q(1)},p
    for i,j in enumerate(jets):
        f,m = multiply(f,m,j),m-j
        if i+1<v:
            f,m = transfer(f,m),m-1
    assert m==-q
    f = multiply(f,q,q)
    mean = sum((w/(k+1) for k,w in f.items() if k%2==0),Q(0))
    return Q((-1)**v,2**(v-1))*prod(map(rising,jets))*mean


def positive_path(jets,p,q):
    """Absolute contributions in the homogeneous harmonic basis, then one sign."""
    v = len(jets)
    assert v>=2 and p>0 and q>0 and min(jets)>=0 and p+q==v-1+sum(jets)
    a = v//2
    if v%2==0 or min(p,q)<a:
        return Q(0)
    m = p
    # The key is harmonic degree. Keep multiplicities for an exact count.
    states = {p:(Q(1),1)}
    for i,j in enumerate(jets):
        for _ in range(j):
            out = Counter()
            count = Counter()
            for l,(w,n) in states.items():
                if l-1>=abs(m-1):
                    out[l-1] += w*Q(2*l,2*l+1)
                    count[l-1] += n
                out[l+1] += w*Q((l-m+1)*(l-m+2),2*(l+1)*(2*l+1))
                count[l+1] += n
            states = {l:(w,count[l]) for l,w in out.items()}
            m -= 1
        if i+1<v:
            states = {l:(w/(l+m),n) for l,(w,n) in states.items() if l+m}
            m -= 1
    value,number = states[q]
    assert m==-q and number==comb(sum(jets),q-a) and value>0
    return (Q((-1)**(a+1)*4**q*fac(q)**2,2**(v-1)*fac(2*q+1))*
            prod(map(rising,jets))*value)


def endpoint(jets):
    v = len(jets)
    assert v%2
    a = v//2
    J = sum(jets)
    q = a+J
    den = prod(i+2*sum(jets[:i]) for i in range(1,v))
    return (Q((-1)**(a+1)*4**J*fac(q)**2,fac(2*q+1)*den)*prod(map(rising,jets)))


def endpoint_sum(a,q):
    assert q>=a and (q-a)%2==0
    b = prod(Q(2*q+1-2*k,2*k+2) for k in range((q-a)//2))
    return Q((-1)**(a+1)*fac(q)**2,fac(2*q+1)*fac(2*a))*b


def compositions(v,n):
    if v==1:
        yield (n,)
    else:
        for k in range(n+1):
            for suffix in compositions(v-1,n-k):
                yield (k,)+suffix


def sign(n):
    l = list(range(n))
    triples = [('X',0,n)]+[(n+i-1,i,n+i) for i in range(1,n-1)]+[('Y',n-1,2*n-2)]
    labels = tuple(l)+sum(triples,())
    p = [k for a in [*range(2*n-1),'X','Y'] for k,v in enumerate(labels) if a==v]
    eps = (-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
    assert eps == (-1)**(1+n*(n+1)//2)
    return eps


def low_orders():
    from links import chain,sy
    data = []
    for total in range(5):
        for jets in compositions(3,total):
            for p in range(1,total+2):
                q = total+2-p
                answer = weighted_path(jets,p,q)
                value = sum(chain(word,jets,(p,q)) for word in permutations('cde'))
                assert sy.expand(value-answer)==0,(jets,p,q,value,answer)
                data.append([jets,p,q,str(answer)])
    return dict(comparisons=len(data),digest=sha256(str(data).encode()).hexdigest())


def replay():
    data = []
    counters = Counter()
    for v in range(2,26):
        sign(v)
        for p in range(1,v-1):
            value = weighted_path((0,)*v,p,v-1-p)
            check = Q((-1)**(p+1)*fac(p)**2,fac(2*p+1)*fac(2*p)) if v==2*p+1 else 0
            assert value==check
            counters['bare'] += 1
            if value:
                data.append([v,str(value)])
    for v in range(2,10):
        for total in range(5):
            for jets in compositions(v,total):
                if v%2==0:
                    if v==2 and not total:
                        continue
                    assert not weighted_path(jets,1,total+v-2)
                    counters['reflection'] += 1
                else:
                    a = v//2
                    assert weighted_path(jets,a,a+total)==endpoint(jets)
                    assert weighted_path(jets,a+total,a)==endpoint(jets[::-1])
                    counters['extreme_tests'] += 2
                    if a>=2:
                        assert not weighted_path(jets,a-1,a+1+total)
                        counters['below_threshold'] += 1
    for v in range(3,10,2):
        for total in range(5):
            for jets in compositions(v,total):
                for p in range(v//2,v//2+total+1):
                    q = v-1+total-p
                    unsigned = positive_path(jets,p,q)
                    assert unsigned==weighted_path(jets,p,q)
                    assert unsigned==positive_path(jets[::-1],q,p)
                    counters['strict_sign'] += 1
    values = {}
    for h in range(2,13,2):
        row = Counter()
        for v in range(3,h+2,2):
            a = v//2
            first = Q(0)
            for half in compositions(v,(h-v+1)//2):
                jets = tuple(2*j for j in half)
                scale = Q(1,prod(2**j*fac(j+1) for j in jets))
                for p in range(1,h):
                    value = weighted_path(jets,p,h-p)*scale
                    if p==a:
                        first += value
                    row[p] += value
                    counters['weighted_terms'] += 1
            assert first==endpoint_sum(a,h-a)
            counters['endpoint_sums'] += 1
        for p in range(1,h):
            target = Q(1,2**h)*(Q(1,h+1)-Q(int(p%2==0),(p+1)*(h+1-p)))
            assert row[p]==target,(p,h,row[p],target)
        assert row[1]==Q(1,2**h*(h+1))
        values[h] = [str(row[p]) for p in range(1,h)]
    return dict(three_vertices=low_orders(),counts=dict(counters),
                nonzero_bare_by_vertex_count=data,weighted_by_test_degree=values)


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
