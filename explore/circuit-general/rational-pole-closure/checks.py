"""Original-integral checks against beta formulas, including nonregular specializations."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import prod, factorial, ceil
import json

from flint import fmpz_mat

from reduce import Reduction, polar_terms


def generic(vertices, heights):
    """Check every affine-dependence constraint on the chosen heights."""
    rows = [[1,*v[:-1],w] for v,w in zip(vertices,heights,strict=True)]
    n = 0
    for j in range(2,len(rows)+1):
        for sub in combinations(rows,j):
            rk = fmpz_mat([row[:-1] for row in sub]).rank()
            if rk < j:
                assert fmpz_mat(sub).rank() == rk+1
                n += 1
    return n


def rising(p,k):
    return prod((p+i for i in range(k)), start=Q(1))


def gamma(p):
    """Strip Gamma(r) at the fixed representative r in (0,1] of p modulo 1."""
    assert p > 0
    return rising(p-ceil(p)+1,ceil(p)-1)


def normal(r,q,v):
    a,b,c,d = r.full(q,v)
    return gamma(c)*gamma(d)*gamma(q-c-d)*gamma(q-a)*gamma(q-b)/(gamma(q)*gamma(c+d))


def term(r,q,v,k):
    a,b,c,d = r.full(q,v)
    return normal(r,q,v)*(-1)**k*rising(d,k)*rising(q-a,k)/(factorial(k)*rising(c+d,k))


def doubled(name, first, residues):
    vertices = [(1,1,0,0),(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1)]
    heights = [0,0,0,0,1]
    assert generic(vertices,heights) == 2
    r = Reduction(vertices,heights,first,residues)
    exceptional = {}
    generators = set()
    for i,k in r.exceptions:
        row = r.shifts(i,k)
        for q,v in row:
            assert q <= r.bound and v in r.level(q)
            generators.add((q,v))
        x = sum(c*normal(r,q,v) for (q,v),c in row.items())
        assert x == term(r,*r.low[i],k)
        exceptional[i,k] = x
    for i,x in enumerate(r.low):
        for k in range(14):
            value = sum(c*exceptional[j] for j,c in r.taylor(i,k).items())
            assert value == term(r,*x,k)
    checked = []
    for j in range(4,8):
        q = Q(first)+j
        poles = Counter()
        for v in r.level(q):
            finite = sum(c*normal(r,w,b) for (w,b),c in r.evaluate(q,v).items())
            assert finite == normal(r,q,v)
            parts = Counter()
            for i,entry in r.row(q,v).items():
                for h,c in polar_terms(entry).items():
                    for k in range(-h+1):
                        parts[h+k] += c*term(r,*r.low[i],k)
            assert set(parts) <= {0,-1,-2,-3,-4}
            assert parts[0] == finite and all(not b for a,b in parts.items() if a < 0)
            poles[-min(parts)] += 1
        checked.append(dict(q=str(q), size=len(r.level(q)), pole_orders=dict(sorted(poles.items()))))
    assert max(poles) == 4
    return dict(name=name, low_count=len(r.low), roots=[v[2] for v in r.rules],
                stopping_bound=r.bound, generators=len(generators),
                low_taylor_checks=14*len(r.low), checked=checked)


def cycle():
    """Simplex control, including q=1 where no division by q-1 is allowed."""
    vertices = [(1,0,0),(0,1,0),(0,0,1)]
    assert generic(vertices,[0,0,0]) == 0
    reduction = Reduction(vertices,[0,0,0],1,[Q(1,3)]*3)
    assert reduction.first_q == 1 and len(reduction.level(1)) == 1
    assert reduction.bound == 3
    def value(q,a):
        return prod(gamma(x) for x in reduction.full(q,a))/gamma(q)
    count = 0
    for q in range(1,10):
        for a in reduction.level(q):
            v = sum(c*value(w,b) for (w,b),c in reduction.evaluate(Q(q),a).items())
            assert v == value(q,a)
            count += 1
    return dict(levels=9, moments=count, bound=reduction.bound)


def check():
    cases = [('integer',1,[1]*4),('odd pole',Q(1,2),[1]*4),
             ('mixed',Q(1,2),[Q(1,2),1]*2),('thirds',Q(2,3),[Q(1,3)]*4)]
    return dict(cycle=cycle(),double=[doubled(*case) for case in cases])


if __name__ == '__main__':
    print(json.dumps(check(),indent=2))
