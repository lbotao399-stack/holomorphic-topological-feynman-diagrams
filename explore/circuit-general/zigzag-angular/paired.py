"""Two independent three-link convolutions on V7_0 and V7_2."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations
import json
from math import factorial, prod

from flint import fmpq as Q, fmpq_mpoly_ctx

from multiply import BASE, cuts, path
from spectral import spec

C = fmpq_mpoly_ctx.get(('z', 'b', 'U', 'V', 'F', 'G', 'K', 'g', 'k'))
Z, B, U, V, F, G, K, g, k = C.gens()
A, E = Z*B, (1-Z)*(1-B)


@lru_cache(maxsize=16)
def layout(edges):
    es = [tuple(sorted(e)) for e in edges]
    vertices = sorted({x for e in es for x in e})
    if len(vertices) != 7 or len(es) != 11 or len(set(es)) != len(es):
        raise ValueError('Expected a simple seven-vertex five-loop graph.')
    for c, one, z, p, r, u, v in permutations(vertices):
        first = [(one,p), (p,r), (r,z), (c,p), (c,r)]
        for reflected in (False, True):
            s, t = (one,c) if reflected else (c,one)
            second = [(t,u), (u,v), (v,z), (s,u), (s,v), (t,z)]
            route = first + second
            if {tuple(sorted(e)) for e in route} == set(es):
                return tuple(es.index(tuple(sorted(e))) for e in route), reflected
    raise ValueError('No two-path decomposition found.')


@lru_cache(maxsize=None)
def shape(q, powers):
    h,s = spec(q,*powers)
    if max(h)-min(h) >= q-1:
        raise ValueError('No open Mellin strip.')
    # Translating H and s by the same integer does not affect any residue.
    return tuple(i-s for i in h)


def aggregate(record):
    edges = tuple(map(tuple, record['core_edges']))
    ids, reflected = layout(edges)
    q = int(record['q'])
    result = Counter()
    tests = list(cuts(edges))
    fact = [factorial(j) for j in range(q)]
    for alpha, coefficient in record['terms']:
        if len(alpha) != 11 or sum(alpha) != 5*q or not 0 < min(alpha) <= max(alpha) < q:
            raise ValueError('Wrong scalar homogeneity or power range.')
        beta = tuple(q-a for a in alpha)
        if any(sum(beta[j] for j in js) >= q*rank for js,rank in tests):
            raise ValueError('Divergent scalar face.')
        b = tuple(beta[j] for j in ids)
        first, second = shape(q,b[:5]), shape(q,b[5:10])
        if not reflected and second < first:
            first, second = second, first
        scale = prod(fact[q-x-1] if j in (0,1,2,5,6,7) else fact[x-1] for j,x in enumerate(b))
        result[first,second,b[10]] += int(coefficient)*scale
    return reflected, {k:v for k,v in result.items() if v}


@lru_cache(maxsize=256)
def numerator(q, h, reflected):
    polynomial = path(q, h, 0)
    if reflected:
        # z -> 1-z interchanges U,V and reverses W and F. Its own
        # ladders are g and k. The denominator contains an odd W power.
        return -polynomial.compose(1-Z, 1-B, V, U, -F, g, k)
    return polynomial.compose(Z, B, U, V, F, G, K)


def sum_products(q, reflected, terms, denominator):
    if not terms:
        return C.constant(0), (0,0,0)
    max_power = max(d for _,_,d in terms)
    distance = A if reflected else E
    groups = defaultdict(lambda: defaultdict(list))
    table = {}
    for (first,second,d),value in terms.items():
        groups[first][d].append((second,value))
        if second not in table:
            table[second] = numerator(q,second,reflected)
    total = C.constant(0)
    for first, blocks in groups.items():
        p = table[first] if not reflected and first in table else numerator(q, first, False)
        inner = sum(distance**(max_power-d)*sum(c*table[key] for key,c in entries)
                    for d,entries in blocks.items())
        total += p*inner
    # Both path factors include Gamma(q-1). The remaining Gamma(q)
    # cancels between the period conversion and the plane measure.
    total *= Q((-1)**(q-1), int(denominator)*factorial(2*q-2))
    a,b = (2*q-3+max_power, 2*q-3) if reflected else (2*q-4, 2*q-2+max_power)
    return total, (a,b,2*q-4)


def rows(total, denominator):
    groups = defaultdict(dict)
    ctx = fmpq_mpoly_ctx.get(('z','b'))
    z,b = ctx.gens()
    for powers,c in total.terms():
        x,y,i,j,n,r,s,t,u = map(int,powers)
        label = 'G'*r + 'K'*s + 'g'*t + 'k'*u
        if label not in ('','G','K','g','k','GG','GK','KK','Gg','Gk','Kg','Kk'):
            raise ArithmeticError('Unexpected product type.')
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
    """Return all plane rows in the same order and normalization as multiply.from_record."""
    reflected, weights = aggregate(record)
    return list(rows(*sum_products(int(record['q']), reflected, weights, int(record['denominator']))))


def reference(q, core):
    if core not in ('V7_0','V7_2') or q not in (3,4):
        raise ValueError('No such paired reference table.')
    table = json.loads((BASE/'fiveloop'/'tables'/f'{core}_q{q}.json').read_text())
    if table['core'] != core or int(table['q']) != q:
        raise ArithmeticError('Reference metadata mismatch.')
    for i,(a,c) in enumerate(table['values']):
        value = from_record(dict(core_edges=table['edges'], q=q, denominator=1, terms=[[a,'1']]))
        yield dict(q=q, index=i, alpha=a, expect=c, rows=value)
