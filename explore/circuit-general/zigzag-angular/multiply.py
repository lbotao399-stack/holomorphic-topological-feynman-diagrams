"""Complete fixed-source contraction for Z5 and V7_3 before the plane integral."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
import json
from math import factorial, prod
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mpoly_ctx

from spectral import L, spec, spectral, swap

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE/'three-stars'))
import star


C = fmpq_mpoly_ctx.get(('z', 'b', 'U', 'V', 'F', 'G', 'K'))
Z, B, U, V, F, G, K = C.gens()
A, E, W = Z*B, (1-Z)*(1-B), Z-B


@lru_cache(maxsize=32)
def order(edges):
    """Match all original edges, preserving the input labels and edge order."""
    es = [tuple(sorted(e)) for e in edges]
    vertices = sorted({x for e in es for x in e})
    if len(vertices) not in (6, 7) or len(es) != len(vertices)+4 or len(set(es)) != len(es):
        raise ValueError('Expected a simple six- or seven-vertex five-loop graph.')
    for p, center, one, z, r in permutations(vertices, 5):
        remaining = sorted(set(vertices)-{p, center, one, z, r})
        route = [(one,p), (p,r), (r,z), (center,p), (center,r)]
        route.extend((u,v) for v in remaining for u in (center,one,z))
        if len(vertices) == 6:
            route.extend(((one,z), (center,one)))
        if {tuple(sorted(e)) for e in route} == set(es):
            return tuple(es.index(tuple(sorted(e))) for e in route)
    raise ValueError('No path and triangle decomposition on these edges.')


def cuts(edges):
    vertices = sorted({x for e in edges for x in e})
    for size in range(3, len(vertices)):
        for subset in combinations(vertices, size):
            ids = tuple(j for j,(u,v) in enumerate(edges) if u in subset and v in subset)
            if len(ids) >= size:
                yield ids, size-1


def aggregate(record):
    """Group all integer weights by their spectral multiset and remaining stars."""
    edges = tuple(map(tuple, record['core_edges']))
    ids = order(edges)
    q = int(record['q'])
    tests = list(cuts(edges))
    result = Counter()
    for alpha, coefficient in record['terms']:
        if len(alpha) != len(edges) or sum(alpha) != 5*q or not 0 < min(alpha) <= max(alpha) < q:
            raise ValueError('Wrong scalar homogeneity or power range.')
        beta = tuple(q-a for a in alpha)
        if any(sum(beta[j] for j in js) >= q*rank for js,rank in tests):
            raise ValueError('Divergent scalar face.')
        b = tuple(beta[j] for j in ids)
        h, s = spec(q, *b[:5])
        if max(h)-min(h) >= q-1:
            raise ArithmeticError('No open Mellin strip.')
        # In the six-vertex case b[8] is a direct |1-z| power.
        # In the seven-vertex case both remaining leaves are independent.
        stars = (b[5:9],) if len(ids) == 10 else tuple(sorted((b[5:8]+(0,), b[8:11]+(0,))))
        scale = prod(factorial(q-x-1) if j < 3 else factorial(x-1) for j,x in enumerate(b))
        result[h, s, stars] += int(coefficient)*scale
    return {k:v for k,v in result.items() if v}


def lift(p):
    return p.compose(Z, B, U)


def path(q, h, s):
    """Numerator over A^(q-2) E^(q-1) W^(2q-3)."""
    r, v, u, g, k, t = spectral(q, h, s)
    if t:
        raise ArithmeticError('Unexpected weight-five ladder term.')
    k = k/6
    g = (g + 3*L*k)/2
    u = (u - L**2*k/2 + L*g)/2
    v = -(v + L*u)
    if not (swap(k) == k and swap(g) == -g and swap(u) == u and swap(v) == -v):
        raise ArithmeticError('Unexpected reflection parity.')
    return lift(r) + (lift(v)*V + lift(u)*F + lift(g)*G + lift(k)*K)*E**(q-1)


@lru_cache(maxsize=4096)
def lifted_term(i, j, k, l, m):
    """Lift a single triangle monomial, multiplying by W to clear its T factor."""
    if m not in (0, 1):
        raise ArithmeticError('Triangle not linear in T.')
    return A**i * E**j * U**k * V**l * (F if m else W)


@lru_cache(maxsize=512)
def triangle(q, u, v, w):
    p, a, b, d = star.star(q, u, v, w)
    c = sum(coefficient*lifted_term(*map(int, powers)) for powers,coefficient in p.terms())
    return c, a, b, 2*d+1


def sum_products(q, terms, denominator):
    """Perform all multiplications before the last integration."""
    if not terms:
        return C.constant(0), (0,0,0)
    grouped = defaultdict(list)
    for (h,s,stars),c in terms.items():
        grouped[h,s].append((stars,c))
    arities = {len(stars) for h,s,stars in terms}
    if len(arities) != 1:
        raise ValueError('Mixed graph families.')
    arity, = arities
    parts = {}
    for h,s,stars in terms:
        for key in stars:
            if key not in parts:
                p,a,b,d = triangle(q, *key[:3])
                parts[key] = (p,a,b+key[3],d)
    a,b,d = [max(r[i] for r in parts.values()) for i in (1,2,3)]
    table = {key:p*A**(a-i)*E**(b-j)*W**(d-k) for key,(p,i,j,k) in parts.items()}
    total = C.constant(0)
    for (h,s),block in grouped.items():
        if arity == 1:
            inner = sum(c*table[key] for (key,),c in block)
        else:
            pairs = defaultdict(list)
            for (first,second),c in block:
                pairs[first].append((second,c))
            inner = sum(table[first]*sum(c*table[key] for key,c in items)
                        for first,items in pairs.items())
        total += path(q,h,s)*inner
    # Gamma(q) in the angular measure cancels the position-space divisor.
    total *= Q((-1)**(q-1), int(denominator)*factorial(2*q-2))
    return total, (arity*a+q-2, arity*b+q-1, arity*d-1)


def rows(total, denominator):
    """Collect by transcendental factor and cancel all common rational factors."""
    groups = defaultdict(dict)
    ctx = fmpq_mpoly_ctx.get(('z','b'))
    z,b = ctx.gens()
    for powers,c in total.terms():
        x,y,i,j,n,g,k = map(int,powers)
        if g+k > 1:
            raise ArithmeticError('More than one ladder.')
        label = 'G' if g else 'K' if k else ''
        groups[n,i,j,label][x,y] = c
    for (n,i,j,label),coefficients in sorted(groups.items()):
        p = ctx.from_dict(coefficients)
        rem = []
        for v,e in zip((z*b,(1-z)*(1-b),z-b), denominator):
            while e:
                div,r = divmod(p,v)
                if r:
                    break
                p = div
                e -= 1
            rem.append(e)
        a,h,d = rem
        for (x,y),c in p.terms():
            yield [int(x)-a,-h,int(y)-a,-h,d,n,i,j,label,str(c)]


def from_record(record):
    """Return the complete complex-plane integrand with the angular factor included."""
    return list(rows(*sum_products(int(record['q']), aggregate(record), int(record['denominator']))))


def reference(q, core='Z5'):
    """Generate full reference periods with the same plane data as the physical sum."""
    if core not in ('Z5', 'V7_3') or q not in (2,3,4) or (q == 2 and core != 'Z5'):
        raise ValueError('No such control table.')
    table = json.loads((BASE/'fiveloop'/'tables'/f'{core}_q{max(3,q)}.json').read_text())
    if table['core'] != core or int(table['q']) != max(q,3):
        raise ArithmeticError('Reference metadata mismatch.')
    data = table['values'] if q > 2 else [([1]*10, {'z7':'441/8'})]
    for i,(a,c) in enumerate(data):
        value = from_record(dict(core_edges=table['edges'], q=q, denominator=1, terms=[[a,'1']]))
        yield dict(q=q, index=i, alpha=a, expect=c, rows=value)
