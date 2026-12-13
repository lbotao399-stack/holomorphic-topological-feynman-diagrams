"""Exact tests on the Koszul step, angular normalization and formal degrees."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from json import dumps
from math import comb, factorial, prod


# Terms indexed by an exterior mask, ordered F labels, and tau power.
def mon(mask=0, labels=(), tau=0):
    return {(mask, tuple(sorted(labels)), tau): 1}


def add(*terms):
    out = Counter()
    for term in terms:
        out.update(term)
    return {m: z for m, z in out.items() if z}


def scale(a, n):
    return {m: z*n for m, z in a.items() if n*z}


def multiply(a, b):
    out = Counter()
    for (i, u, p), x in a.items():
        for (j, v, q), y in b.items():
            if i & j:
                continue
            sign = (-1)**sum((j & ((1 << k)-1)).bit_count()
                             for k in range(6) if i & (1 << k))
            out[i+j, tuple(sorted(u+v)), p+q] += sign*x*y
    return {m: z for m, z in out.items() if z}


def diff(a, j):
    bit = 1 << j
    return {(i-bit, u, p): z*(-1)**((i & (bit-1)).bit_count())
            for (i, u, p), z in a.items() if i & bit}


def koszul():
    theta, beta, tau = mon(31), mon(32), mon(tau=1)
    kappa = add(*(mon(2**a+2**b, ((a, b),)) for a, b in combinations(range(5), 2)))
    v = []
    for j in range(5):
        a, b, c, d = (i for i in range(5) if i != j)
        v.append(scale(add(mon(labels=((a,b), (c,d))),
                           scale(mon(labels=((a,c), (b,d))), -1),
                           mon(labels=((a,d), (b,c)))), (-1)**j))

    def differential(z):
        return add(*(multiply(c, diff(z, i)) for i, c in
                     enumerate(v+[add(kappa, tau)])))

    assert not differential(kappa)
    assert scale(differential(theta), 2) == multiply(kappa, kappa)
    assert not multiply(multiply(kappa, kappa), kappa)
    counts = []
    for j in range(5):
        a, c = diff(kappa, j), diff(theta, j)
        assert not differential(a)
        assert differential(c) == scale(multiply(kappa, a), -1)
        assert differential(add(c, multiply(beta, a))) == multiply(tau, a)
        counts.append(len(differential(c)))

    # Divide tau^j - (-kappa)^j by tau+kappa at every exponent tested.
    neg = scale(kappa, -1)
    for j in range(1, 40):
        power = mon()
        terms = []
        for k in range(j):
            terms.append(multiply(mon(tau=j-1-k), power))
            power = multiply(power, neg)
        assert differential(multiply(beta, add(*terms))) == add(
            mon(tau=j), scale(power, -1))
    return {'kappa_squared_terms': len(multiply(kappa, kappa)),
            'syzygy_boundary_terms': counts, 'division_max_power': 39}


def compositions(n, m):
    if m == 1:
        yield (n,)
    else:
        for k in range(n+1):
            for u in compositions(n-k, m-1):
                yield (k,)+u


def rising(x, n):
    return prod(x+i for i in range(n))


def sphere():
    # Integrate real-coordinate monomials by Gaussian factorization.
    half = Fraction(1, 2)
    table = [sum(comb(m, j)*rising(half, j)*rising(half, m-j)
                 for j in range(m+1)) for m in range(13)]
    count = 0
    for degree in range(13):
        edge = (-1)**degree*rising(11*half, degree)
        for alpha in compositions(degree, 5):
            moment = prod(table[k] for k in alpha)/rising(11*half, degree)
            assert edge*moment == (-1)**degree*prod(factorial(k) for k in alpha)
            count += 1
    return {'max_derivative': 12, 'diagonal_monomials': count}


def sectors():
    contact_checks = split_checks = 0
    for n in range(1, 33):
        for j in range(4*n+1):
            # For R_n, j means the shifted tau power.
            a = 2-2*n+j
            for r in range(n+1):
                vertices, edges = 10*r+2, 12*r+1
                assert 5*edges+1 == 6*(vertices-1)
                ordinary = 3*vertices+6*(n-r)-3*a-2*edges
                weight = -5*vertices+30*(n-r)+5*a+20*r+5*edges
                assert (ordinary, weight) == (12*n-2-3*j, 20*n+5+5*j)
                assert -vertices+2*(n-r)+a == -edges-1+2*n+a
                contact_checks += 1
        for i in range(n+1):
            a, b = 10*i+2, 10*(n-i)+2
            e, f = 12*i+1, 12*(n-i)+1
            assert (a+b-1, e+f) == (10*n+3, 12*n+2)
            assert ((a-1)*5*f) % 2 == 1
            assert (e*(e-1)//2) % 2 == (f*(f-1)//2) % 2 == 0
            assert comb(a+b-1, a)*factorial(a)*factorial(b-1) == factorial(a+b-1)
            split_checks += 1
    return {'max_n': 32, 'degree_checks': contact_checks, 'splits': split_checks}


if __name__ == '__main__':
    print(dumps({'translation': koszul(), 'tree': sphere(), 'formal': sectors()}, indent=2))
