"""Ordered Ward paths checked by original exterior rows and direct Wick sums."""
from itertools import permutations, product
from fractions import Fraction as Q
from functools import lru_cache
from math import prod
from collections import Counter
from hashlib import sha256
import json
from flint import fmpz_mat, fmpq_mat


def forms(order):
    """Evaluate the original exterior product at a rational point."""
    v = len(order)
    t = [0]*v
    for j,i in enumerate(order):
        t[i] = 2*j+1
    x = [i+6 for i in range(v)]
    y = [2*i+3 for i in range(v)]
    z = [i*i+4*i+9 for i in range(v)]
    # Wilson and bulk coordinates in that order. The bulk dz terms are
    # already outside these partial differentials.
    def row():
        return [0]*(4*v)
    first,gauge = row(),row()
    first[order.index(0)] = 1
    a = t[-1]-x[-1]
    gauge[order.index(v-1)] = 2*a
    gauge[-3:] = [-2*a,2*y[-1],z[-1]]
    denom = 2*(a*a+y[-1]**2+z[-1]**2)
    rows = [first,gauge]
    b = list(range(v,2*v-1))
    edges = [(i,i+v) for i in range(v)]+[(i+v,i+v+1) for i in range(v-1)]
    for i,j in edges:
        def P(k):
            return (t[k],0,0) if k<v else (x[k-v],y[k-v],z[k-v])
        dx,dy,dz = [r-s for r,s in zip(P(i),P(j))]
        A,B = row(),row()
        for point,sign in ((i,1),(j,-1)):
            if point<v:
                A[order.index(point)] = sign*dy
            else:
                h = v+3*(point-v)
                A[h:h+3] = [sign*dy,-sign*dx,0]
                B[h:h+3] = [0,2*sign*dz,-sign*dy]
        assert dy
        rows.extend((A,B))
        denom *= dy
    triples = [('X',0,b[0])]+[(b[i-1],i,b[i]) for i in range(1,v-1)]+[('Y',v-1,b[-1])]
    flags = tuple(order)+sum(triples,())
    perm = [i for e in [*range(len(edges)),'X','Y'] for i,f in enumerate(flags) if e==f]
    parity = sum(i>j for h,i in enumerate(perm) for j in perm[h+1:])
    value = Q(int(fmpz_mat(rows).det()),denom)*(-1)**(parity+len(edges)+v)
    expected = (-1)**v*prod(2*(z[i]*y[i+1]-y[i]*z[i+1]) for i in range(v-1))
    assert value==expected and value, (order,value,expected)
    return int(value)


def covariance(v):
    u = [i**2+3 for i in range(v)]
    s = [2*i+5 for i in range(v-1)]
    K = [[0]*v for _ in range(v)]
    for i,w in enumerate(u):
        K[i][i] = w
    for i,w in enumerate(s):
        K[i][i] += w
        K[i+1][i+1] += w
        K[i][i+1] = K[i+1][i] = -w
    G = fmpq_mat(K).inv()
    return tuple(tuple(Q(str(G[i,j])) for j in range(v)) for i in range(v))


def moments(v,degree):
    # At the specified positive heats, the transverse Gaussian has covariance
    # G in (z,bar z), G/2 in y. Expand B on every edge without using harmonics.
    G = covariance(v)
    @lru_cache(None)
    def pair_y(indices):
        if not indices:
            return Q(1)
        return sum(G[indices[0]][i]*pair_y(indices[1:j]+indices[j+1:])/2
                   for j,i in enumerate(indices) if j)
    sign = (-1)**v
    terms = []
    for choice in product((0,1),repeat=v-1):
        bars = tuple(i+b for i,b in enumerate(choice))
        real = tuple(i+1-b for i,b in enumerate(choice))
        terms.append((bars,sign*(-1)**sum(choice)*pair_y(real)))
    def test(jets,p):
        total = Q(0)
        for bars,weight in terms:
            if not weight:
                continue
            # Product of the pairings of each barred leg with either end.
            values = [Q(1)]
            for i in bars+jets:
                values = [(G[i][-1]*values[j] if j<len(values) else 0)
                          +(G[i][0]*values[j-1] if j else 0)
                          for j in range(min(len(values)+1,p+1))]
            total += weight*values[p]
        return total
    from itertools import combinations_with_replacement
    counts = Counter()
    digest = sha256()
    for r in range(degree+1):
        for jets in combinations_with_replacement(range(v),r):
            for p in range(1,v-1+r):
                q = v-1+r-p
                val = test(jets,p)
                expected = 0 if v%2==0 or min(p,q)<v//2 else (-1)**(v//2+1)
                assert (val>0)-(val<0)==expected,(v,jets,p,q,val)
                counts[expected] += 1
                digest.update(f'{jets},{p},{q},{val}\n'.encode())
    return dict(max_total=degree,counts=dict(counts),digest=digest.hexdigest())


def replay():
    rows = {}
    for v in range(2,10):
        words = list(permutations(range(v))) if v<=6 else [tuple(range(v)),tuple(range(v-1,-1,-1))]
        determinants = set(forms(w) for w in words)
        assert len(determinants)==1
        rows[v] = [len(words),determinants.pop()]
    return dict(determinants=rows,
                wick={v:moments(v,d) for v,d in [(3,5),(4,2),(5,3),(7,2),(9,0)]})


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
