"""Contract an entire K33+e scalar-period sum before the last integration."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import factorial, prod

from flint import fmpq

from star import A, B, D, ctx, norm, star


def topology(edges):
    """Select the added edge as fixed hubs 0 and 1, and find the common third hub z."""
    edges = [tuple(sorted(e)) for e in edges]
    degrees = Counter(v for e in edges for v in e)
    if len(set(edges)) != 10 or len(edges) != 10 or sorted(degrees.values()) != [3]*4 + [4]*2:
        raise ValueError('Expected a simple K33 plus one edge.')
    hubs = tuple(sorted(v for v in degrees if degrees[v] == 4))
    remaining = set(degrees)-set(hubs)
    leaves = sorted(v for v in remaining if all(tuple(sorted((u, v))) in edges for u in hubs))
    if hubs not in edges or len(leaves) != 3:
        raise ValueError('The added edge or the three stars are absent.')
    z, = remaining-set(leaves)
    arms = tuple(tuple(edges.index(tuple(sorted((v, u)))) for u in (z, *hubs)) for v in leaves)
    if sorted([edges.index(hubs)] + [j for arm in arms for j in arm]) != list(range(10)):
        raise ValueError('The star split does not cover the original edges.')
    # Positivity of beta reduces the convergence test to induced vertex subsets.
    cuts = []
    for size in range(3, 6):
        for subset in combinations(degrees, size):
            ids = tuple(j for j, (u, v) in enumerate(edges) if u in subset and v in subset)
            if len(ids) >= size:
                cuts.append((ids, size-1))
    return arms, cuts


def aggregate(record):
    """Return the full gamma-weighted polynomial grouped by the three unordered stars."""
    q = int(record['q'])
    arms, cuts = topology(record['core_edges'])
    weights = Counter()
    denominator = int(record['denominator']) * factorial(q-1)
    if denominator <= 0:
        raise ValueError('Expected a positive scalar denominator.')
    for alpha, coefficient in record['terms']:
        if len(alpha) != 10 or sum(alpha) != 5*q or min(alpha) < 1 or max(alpha) >= q:
            raise ValueError('Invalid scalar powers.')
        beta = tuple(q-a for a in alpha)
        if any(sum(beta[j] for j in ids) >= q*rank for ids, rank in cuts):
            raise ValueError('A scalar period violates a strict face inequality.')
        key = tuple(sorted(tuple(beta[j] for j in arm) for arm in arms))
        weights[key] += int(coefficient) * prod(factorial(n-1) for n in beta)
    return {key: value for key, value in weights.items() if value}, denominator


def combine(q, weights, denom):
    """Each key consists of three triples in order z,0,1. All weights are integers."""
    stars = sorted({z for triple in weights for z in triple})
    if not stars:
        return []
    parts = {z: star(q, z[1], z[2], z[0]) for z in stars}
    a, b, d = [max(r[i] for r in parts.values()) for i in (1, 2, 3)]
    table = {z: p*A**(a-u)*B**(b-v)*D**(d-e) for z, (p, u, v, e) in parts.items()}
    grouped = defaultdict(lambda: defaultdict(list))
    for (x, y, z), c in weights.items():
        grouped[x][y].append((z, c))
    total = ctx.constant(0)
    for x, block in grouped.items():
        first = ctx.constant(0)
        for y, items in block.items():
            inner = sum(c*table[z] for z, c in items)
            first += table[y]*inner
        total += table[x]*first
    r = norm(total*fmpq(1, denom), 3*a, 3*b, 3*d)
    return [[int(i)-r.a, int(j)-r.b, -r.d, int(m), int(k), int(l), str(c)]
            for (i, j, k, l, m), c in r.p.terms()]


def from_record(record):
    """Rows [m,n,d,k,i,j,c] give c A^m B^n D^d T^k (log A)^i (log B)^j before d^(2q)z/pi^q."""
    return combine(int(record['q']), *aggregate(record))


def plane(q, terms):
    """Yield [i,j,k,l,r,n,p,s,c] for the final complex-plane integral against d²z/pi.

    With b = zbar and F = P01-P10 the term is
    c z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n (log A)^p (log B)^s.
    The rows describe a single combined integrand. Separate terms can have poles.
    """
    scale = Fraction((-1)**(q-1)*factorial(q-1), factorial(2*q-2))
    for m, n, d, k, i, j, c in terms:
        yield [m, n, m, n, k-2*d-2*q+2, k, i, j, str(scale*Fraction(c))]
