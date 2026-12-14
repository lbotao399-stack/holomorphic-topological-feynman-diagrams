"""Exact six-point integrals with odd rim and vanishing bond 45."""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product, combinations
from pathlib import Path
import json
import sys

from flint import fmpq as Q, fmpq_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "unaligned"))
from mzero import evaluate, flip, gamma, strict, EDGES as OLD
from star import angular
from ibp import identity
sys.path.pop(0)

EDGES = ((0,1),(1,2),(2,3),(0,3),(0,2),(1,3)) + OLD[6:]
E = {f:i for i,e in enumerate(EDGES) for f in (e,e[::-1])}
TO = tuple(E[e] for e in OLD)
FROM = tuple(TO.index(i) for i in range(15))
V = range(6)
PERM = tuple(tuple((u*i+w)%4 for i in range(4))+(4^t,5^t)
             for t in (0,1) for u in (1,3) for w in range(4))
GROUP = tuple(tuple(E[v[i],v[j]] for i,j in EDGES) for v in PERM)
ZERO = Q(0)


def act(p, g):
    return tuple(p[i] for i in g)


def canonical(p):
    return min(act(p, g) for g in GROUP)


def check(p):
    assert p[14] == 0 and min(p[4:]) >= 0 and min(p[:4]) >= -5
    assert all((x % 2) == (i < 4) for i, x in enumerate(p))
    assert strict(act(p, TO))


def cycle(p, rim, origin):
    edges = tuple(p[E[i,j]] for i,j in zip(rim, rim[1:]+rim[:1]))
    hubs = tuple(p[E[i,origin]] for i in rim)
    assert all(x%2 for x in edges) and sum(edges)+sum(hubs) == 13*len(rim)
    return edges,hubs


def boundary(p):
    check(p)
    if not min(p[6:14]):
        # A vacant spoke. Rotate to 04=0, then delete 4.
        q = list(next(act(p,g) for g in GROUP if not p[g[6]]))
        factor = Q(1)
        for i in (1,2,3):
            r = q[E[i,4]]
            assert 0 < r < 13
            factor *= gamma(13-r)/gamma(r)
            j,k = sorted({1,2,3}-{i})
            q[E[j,k]] += 13-r
            q[E[i,4]] = 0
        assert max(q)<13 and all(sum(q[E[i,j]] for j in V if i!=j)==26 for i in (0,1,2,3,5))
        a,b = angular(*cycle(q,(0,1,3),2))
        return ZERO,factor*a,factor*b
    # A vacant diagonal. Rotate to 02=0. Two four-star reflections exchange the diagonals.
    assert not min(p[4:6])
    q = act(next(act(p,g) for g in GROUP if not p[g[4]]), TO)
    factor = Q(1)
    for i in (4,5):
        q,c,k = flip(q,i,0,2)
        assert k==4
        factor *= c
    q = act(q,FROM)
    assert q[5] == q[14] == 0 and q[4]==sum(p[4:6])
    a,b,c = evaluate(*cycle(q,(1,4,3,5),0))
    assert not c
    return ZERO,factor*a,factor*b


def equations():
    for line in (HERE/"bond.txt").read_text().splitlines():
        assert len(line)==18
        base = tuple(int(x,18)-5 for x in line[:15])
        check(base)
        x,y,j = map(int,line[15:])
        assert y<j<4
        out = Counter()
        for row,c in identity(act(base,TO),x,y,j).items():
            p = act(row,FROM)
            check(p)
            out[canonical(p)] += c
        yield {p:c for p,c in out.items() if c}


def priority(p):
    return sum(p[4:6]),max(p[4:6]),sum(x*x for x in p),p


def subtract(r,c,b):
    for j,v in b.items():
        t = r.get(j,ZERO) - c*v
        if t:
            r[j] = t
        else:
            r.pop(j,None)


@cache
def solve():
    rows = list(equations())
    inner = sorted({p for row in rows for p in row if min(p[4:14])},key=priority)
    lookup = {p:i for i,p in enumerate(inner)}
    assert len(inner)==len(rows)==20811
    outer = {p:boundary(p) for p in sorted({p for row in rows for p in row if not min(p[4:14])})}
    pivots = {}
    # Three extra slots represent the negative of the coefficients of the right side.
    for row in rows:
        r = {}
        for p,c in row.items():
            if p in lookup:
                r[lookup[p]] = Q(c)
            else:
                subtract(r,-c,dict(zip((-1,-2,-3),outer[p])))
        while True:
            i = max(r)
            assert i>=0
            c = r.pop(i)
            if i not in pivots:
                pivots[i] = {j:t/c for j,t in r.items()}
                break
            subtract(r,c,pivots[i])
    values = {-1:(Q(1),ZERO,ZERO), -2:(ZERO,Q(1),ZERO), -3:(ZERO,ZERO,Q(1))}
    for i in range(len(inner)):
        values[i] = tuple(-sum((c*values[j][a] for j,c in pivots[i].items()),ZERO) for a in range(3))
    answer = {p:values[i] for p,i in lookup.items()}
    complete = {**outer, **answer}
    for row in rows:
        assert not any(sum(c*complete[p][a] for p,c in row.items()) for a in range(3))
    solve.outer = outer
    solve.fill = sum(map(len,pivots.values()))
    return answer


def expand(v):
    # Relative to pi^(-3/2) in the common order of the six-vertex calculation.
    return (ZERO,)+v+(ZERO,)*6


@cache
def basis():
    return {p:expand(v) for p,v in solve().items()}


def period(p):
    p = canonical(p)
    return basis()[p] if min(p[4:14]) else expand(boundary(p))


def stats(d):
    h = sha256()
    for p in sorted(d):
        h.update((str(p)+str(d[p])+"\n").encode())
    return dict(count=len(d),nonzero=[sum(bool(v[a]) for v in d.values()) for a in range(3)],
                sha256=h.hexdigest())



def exhaust(b):
    # Sum of the six edges on 0123 is 26. The last spoke at 4 and
    # every spoke at 5 are forced by the incident sums.
    tests = [tuple(E[e] for e in combinations(t,2)) for t in combinations(V,3)]
    count = 0
    reps = set()
    for r in product(range(-5,12,2),repeat=4):
        if r > min(tuple(r[g[i]] for i in range(4)) for g in GROUP):
            continue
        for t in range(2,13,2):
            d = t,26-sum(r)-t
            if d[1] not in range(2,13,2):
                continue
            sums = tuple(26-r[i]-r[i-1]-d[i%2] for i in range(4))
            allowed = [range(max(2,u-12),min(13,u),2) for u in sums]
            for x,y,z in product(*allowed[:3]):
                a = x,y,z,26-x-y-z
                if a[3] not in allowed[3]:
                    continue
                p = r+d+a+tuple(v-u for u,v in zip(a,sums))+(0,)
                if any(p[i]+p[j]+p[k]>=26 for i,j,k in tests):
                    continue
                if all(p<=act(p,g) for g in GROUP):
                    reps.add(p)
                    count += len({act(p,g) for g in GROUP})
    assert reps == b.keys() and count == 322108
    return count


def verify(b):
    # Two independent arctangent series for a rational enclosure of pi.
    def angle(d,n):
        return sum(Q((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n))
    lo,hi = [(4*(angle(2,n)+angle(3,n)))**2 for n in (64,65)]
    assert 9<lo<hi<10
    def bound(v):
        a,x,y = v
        return a+min(x*lo,x*hi)+min(y*lo**2,y*hi**2)
    least = min(bound(v) for v in b.values())
    assert least>0
    witnesses = []
    for k in sorted(b):
        if fmpq_mat([list(b[p][1:]) for p in witnesses+[k]]).rank()>len(witnesses):
            witnesses.append(k)
        if len(witnesses)==2:
            break
    mat = fmpq_mat([list(b[k][1:]) for k in witnesses])
    assert mat.nrows()==2 and mat.det()
    return dict(floor_1e30=int(least*10**30),witnesses=witnesses,
                values=[list(map(str,b[k])) for k in witnesses],det=str(mat.det()))


if __name__=="__main__":
    b = solve()
    print(json.dumps(dict(interior=stats(b),filled=solve.fill,
          stars=stats({p:v for p,v in solve.outer.items() if not min(p[6:14])}),
          rings=stats({p:v for p,v in solve.outer.items() if min(p[6:14])}),
          labelled=exhaust(b),positive_rank=verify(b)),indent=2))
