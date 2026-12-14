"""Independent double-star integration in every row of the six-point vacant bond.

The only reuse in the evaluator is the three-side integration library. Compare
all channels with the conformal-reflection and angular-wheel IBP calculation.
"""
from collections import Counter
from functools import cache
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from math import prod, gcd
from operator import itemgetter
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'explore/circuit-general/cores'))
from halfq import gamma
from odd_three_point import _unit_star, _with_measure
from flint import fmpq as Q
sys.path.insert(0,str(ROOT/'explore/five-d-cs-costello/order-six/bipartite'))
import bond

q = F(13,2)
V = range(6)
E = ((0,1),(1,2),(2,3),(0,3),(0,2),(1,3)) + tuple(
    (u,h) for h in (4,5) for u in range(h))
ix = {e:k for k,(i,j) in enumerate(E) for e in ((i,j),(j,i))}
triangles = tuple(tuple(ix[e] for e in combinations(t,2)) for t in combinations(V,3))
groups = []
for f in permutations(range(4)):
    if {f[0],f[2]} not in ({0,2},{1,3}):
        continue
    for g in ((4,5),(5,4)):
        p = f+g
        groups.append(tuple(ix[p[i],p[j]] for i,j in E))
assert len(groups) == 16
act = tuple(itemgetter(*g) for g in groups)
hubs = tuple(itemgetter(*(i-6 for i in g[6:14])) for g in groups)


def canonical(p):
    return min(f(p) for f in act)


def strict(p):
    return (not p[14] and max(p)<13 and min(p[:4])>=-5 and min(p[4:])>=0
            and all(p[i]+p[j]+p[k]<26 for i,j,k in triangles))


def exhaust():
    """Enumerate the two sets of spokes first. Only two powers remain free."""
    stars = [s for s in product(range(2,13,2),repeat=4) if sum(s)==26]
    counts, out = 0, set()
    for a,b in product(stars,repeat=2):
        w = a+b
        if any(f(w)<w for f in hubs):
            continue
        s = [26-i-j for i,j in zip(a,b)]
        for t,d in product(range(-5,12,2),range(2,13,2)):
            u = s[0]-t-d
            p = (t, u+26-s[0]-s[3],t+26-s[0]-s[1],u,d,d+26-s[0]-s[2])+w+(0,)
            if p[5] and strict(p):
                counts += len({f(w) for f in hubs})
                out.add(canonical(p))
    return counts,out


def rat(f):
    return Q(f.numerator, f.denominator)


@cache
def star(r):
    """Return coefficients after stripping pi^(3/2); distances are v,u,1."""
    beta = tuple(F(i,2) for i in r)
    assert min(beta)>=0 and max(beta)<q and sum(beta)>q
    if min(beta):
        prefactor = prod(gamma(x)[0] for x in beta)
        return {k:rat(v/prefactor) for k,v in _unit_star(beta,q).items()}
    i = r.index(0)
    a,b = [v for v in beta if v]
    coeff = prod(gamma(x)[0] for x in (q-a,q-b,a+b-q))
    coeff /= prod(gamma(x)[0] for x in (a,b,2*q-a-b))
    order = int(2*(q-a-b))
    return {(order*(i==1),order*(i==0),0):rat(coeff)}


@cache
def terminal(a,b,c):
    g = gamma(q)[0]
    return tuple(rat(g*f) for f in _with_measure(a,b,c,q))


def direct(p, infinity=None):
    assert strict(p)
    assert all(sum(p[ix[i,j]] for j in V if j!=i)==26 for i in V)
    def data(point):
        a,b,c = t = tuple(i for i in range(4) if i!=point)
        s,r = (star(tuple(p[ix[i,h]] for i in t)) for h in (4,5))
        return s,r,-p[ix[a,c]],-p[ix[b,c]]
    if infinity is None:
        s,r,u,v = min(map(data,range(4)),key=lambda z:len(z[0])*len(z[1]))
    else:
        s,r,u,v = data(infinity)
    x = y = Q(0)
    for (a,b,c),f in s.items():
        for (d,e,k),g in r.items():
            h = f*g
            X,Y = terminal(u+a+d,v+b+e,c+k)
            x += h*X
            y += h*Y
    return Q(0),x,y


def row(p,x,y,j):
    """Divergence with j at infinity, cancelling scalar products before lifting."""
    terms = Counter()
    # Divergence 13 minus the xy edge derivative and half each other power.
    diag = 26-2*p[ix[x,y]]
    for i in V:
        if i in (x,y,j):
            continue
        coef = p[ix[x,i]]
        if not coef:
            continue
        diag -= coef
        for a,b,sign in ((y,i,1),(x,y,-1)):
            v = list(p)
            v[ix[x,i]] += 2
            v[ix[a,b]] -= 2
            # Reconstruct edges to infinity from the five finite row sums.
            for k in V:
                if k != j:
                    v[ix[k,j]] = 26-sum(v[ix[k,l]] for l in V if l not in (k,j))
            v = tuple(v)
            if not strict(v):
                return None
            terms[canonical(v)] += sign*coef
    terms[canonical(p)] += diag
    return normalized(terms)


def normalized(terms):
    u = sorted((r,v) for r,v in terms.items() if v)
    if not u:
        return ()
    g = gcd(*(b for a,b in u))*(1 if u[0][1] > 0 else -1)
    return tuple((r,b//g) for r,b in u)


def run():
    labelled,inside = exhaust()
    calculated = bond.solve()
    assert inside == set(calculated)
    table = {**calculated,**bond.solve.outer}
    digest = sha256()
    counts = Counter()
    for k,p in enumerate(sorted(table)):
        actual = direct(p)
        assert actual == table[p], (p,actual,table[p])
        digest.update((str(p)+' '+str(actual)+'\n').encode())
        counts['interior' if p in inside else 'vacant spoke' if 0 in p[6:14]
               else 'vacant diagonal'] += 1
        if k%127 == 2:
            for j in range(4):
                assert direct(p,j)==actual
                counts['alternative gauges'] += 1
    used = {normalized(r) for r in bond.equations()}
    sampled = set()
    more = {}
    for k,p in enumerate(sorted(table)):
        if k%37 != 7:
            continue
        for y,j in combinations(range(4),2):
            for x in V:
                if x in (y,j):
                    continue
                r = row(p,x,y,j)
                if not r or r in used or r in sampled:
                    continue
                sampled.add(r)
                if not min(p[4:14]):
                    counts['base on a second zero'] += 1
                if any(not min(v[4:14]) for v,c in r):
                    counts['touches a second zero'] += 1
                answer = [Q(0)]*3
                for v,c in r:
                    if v not in table:
                        assert not min(v[4:14])
                        if v not in more:
                            more[v] = direct(v)
                            assert more[v] == bond.boundary(v)
                        f = more[v]
                    else:
                        f = table[v]
                    for j0 in range(3):
                        answer[j0] += c*f[j0]
                assert not any(answer)
    return dict(labelled=labelled,checks=dict(counts),sha256=digest.hexdigest(),
                unused_identities=len(sampled),extra_boundaries=len(more))


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
