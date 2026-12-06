"""Three-point position integrals for half-integer prism and K3,3 periods.

The final side-length triangle gives rational coefficients of pi^2 and pi^4
in the original projective Schwinger measure.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod

from halfq import gamma


def _shift(key, *changes):
    out = list(key)
    for i, step in changes:
        out[i] += step
    return tuple(out)


def _derivative(terms, i):
    result = Counter()
    for key, value in terms.items():
        for slot in (i, 3):  # d_i also differentiates the perimeter
            if key[slot]:
                result[_shift(key, (slot, -1))] += key[slot] * value
    return result


def _laplacian(terms, i, q):
    j, k = (i+1) % 3, (i+2) % 3
    result = Counter()
    dj, dk = _derivative(terms, j), _derivative(terms, k)
    for slot, first in ((j, dj), (k, dk)):
        result.update(_derivative(first, slot))
        for key, value in first.items():
            result[_shift(key, (slot, -1))] += (2*q-1) * value
    for key, value in _derivative(dj, k).items():
        for slot, sign in ((j, 1), (k, 1), (i, -1)):
            result[_shift(key, (j, -1), (k, -1), (slot, 2))] += sign * value
    return {key: v for key, v in result.items() if v}


@lru_cache(maxsize=2048)
def star(beta, q):
    """Gamma-normalized star, removing pi for half powers or pi^(3/2) for integers.

    The key contains exponents of the opposite three distances and their sum.
    """
    b = 2*q - sum(beta)
    if {F(x).denominator for x in beta} not in ({1}, {2}):
        raise ValueError("a three-point star requires three integer or three half-integer powers")
    if min(beta) <= 0 or max(beta) >= q or sum(beta) <= q:
        raise ValueError("nonintegrable three-point star")
    if b < 0:
        i = max(range(3), key=beta.__getitem__)
        lower = star(_shift(beta, (i, -1)), q)
        return {key: v/(4*(beta[i]-q)) for key, v in _laplacian(lower, i, q).items()}
    if b == 0:
        key = tuple(int(-2*(q-x)) for x in beta) + (0,)
        return {key: prod(gamma(q-x)[0] for x in beta)}
    nu = [sum(beta)-x-q for x in beta]
    orders = [int(abs(v)-F(1, 2)) for v in nu]
    result = {}
    for k in product(*(range(m+1) for m in orders)):
        degree = int(q-F(3, 2))-sum(k)
        if degree < 1:
            raise ArithmeticError("the positive three-Bessel integral diverged")
        key = tuple(int(-v-F(1, 2))-i for v, i in zip(nu, k)) + (-degree,)
        value = F(2)**(int(F(5, 2)-q)-sum(k)) * factorial(degree-1) / gamma(b)[0]
        result[key] = value * prod(factorial(m+i)//(factorial(i)*factorial(m-i))
                                   for m, i in zip(orders, k))
    return result


@lru_cache(maxsize=1024)
def _harmonic(n, weight=1):
    return sum((F(1, j**weight) for j in range(1, n+1)), F(0))


def _gamma_numerator(s):
    """Constant and linear terms of z Gamma(s+z)/Gamma(1+z)."""
    if s >= 1:
        return 0, factorial(s-1)
    constant = F((-1)**(-s), factorial(-s))
    return constant, constant * _harmonic(-s)


@lru_cache(maxsize=8192)
def _two_sides(a, b):
    """Symmetric cutoff finite part of u^a v^b on 0<u,v<1, u+v>1."""
    a0, a1 = _gamma_numerator(a+1)
    b0, b1 = _gamma_numerator(b+1)
    s = a+b+3
    # Taylor coefficients of Gamma(1+z)/Gamma(s+z).
    if s >= 1:
        h = _harmonic(s-1)
        c0 = F(1, factorial(s-1))
        c1 = -c0*h
        c2 = c0*(h*h + _harmonic(s-1, 2))/2
    else:
        c0 = 0
        c1 = (-1)**(-s)*factorial(-s)
        c2 = -c1*_harmonic(-s)
    square = F(1, (a+1)*(b+1)) if a != -1 and b != -1 else F(0)
    constant = square - a1*b1*c0 - (a1*b0+a0*b1)*c1 - 2*a0*b0*c2
    return constant, F(a0*b0*c0, 6)


@lru_cache(maxsize=65536)
def _triangle(sorted_powers, h):
    """Moments of (1-u)^h(1-v)^h(1-w)^h, with u+v+w=2."""
    a, b, c = sorted_powers

    def moment(i, j, k, degree):
        return _triangle(tuple(sorted((i, j, k))), degree)

    if h:
        # (1-u)(1-v)(1-w) = -1 + uv + uw + vw - uvw.
        terms = [(-1, moment(a,b,c,h-1)), (1, moment(a+1,b+1,c,h-1)),
                 (1, moment(a+1,b,c+1,h-1)), (1, moment(a,b+1,c+1,h-1)),
                 (-1, moment(a+1,b+1,c+1,h-1))]
    elif c < 0:
        terms = [(F(1,2), moment(a+1,b,c,0)), (F(1,2), moment(a,b+1,c,0)),
                 (F(1,2), moment(a,b,c+1,0))]
    else:
        # Expand the smallest nonnegative power as (2-u-v)^k.
        remaining = list(sorted_powers)
        k = next(x for x in remaining if x >= 0)
        remaining.remove(k)
        i, j = remaining
        terms = [(comb(k,r)*comb(k-r,t)*2**(k-r-t)*(-1)**(r+t), _two_sides(i+r, j+t))
                 for r in range(k+1) for t in range(k-r+1)]
    return tuple(sum(x * values[channel] for x, values in terms) for channel in (0, 1))


def _multiply(left, right):
    result = Counter()
    for (a,b,c), x in left.items():
        for (i,j,k), y in right.items():
            result[a+i,b+j,c+k] += x*y
    return {key: v for key, v in result.items() if v}


@lru_cache(maxsize=8192)
def _unit_star(beta, q):
    # Fix the first two vertices one unit apart. The opposite distances
    # are v, u, 1. Distinct homogeneous terms can then coincide.
    value = Counter()
    for (v, u, _, c), coefficient in star(beta, q).items():
        value[u,v,c] += coefficient
    return {key: v for key, v in value.items() if v}


@lru_cache(maxsize=65536)
def _with_measure(a, b, c, q):
    h = int(q-F(3, 2))
    powers = tuple(sorted((a+1, b+1, -a-b-c-5-4*h)))
    scale = F(2)**(c+2+2*h) / (gamma(q)[0]*gamma(q-F(1, 2))[0])
    return tuple(scale * value for value in _triangle(powers, h))


def _position_integral(stars, direct, q):
    # The terminal distances on 01,02,12 are 1,u,v. The rational
    # parts of their gamma factors survive the normalized star integrals.
    polynomial = {(int(-2*direct[1]), int(-2*direct[2]), 0):
                  prod(gamma(x)[0] for x in direct if x)}
    for beta in stars:
        polynomial = _multiply(polynomial, _unit_star(beta, q))
    result = [F(0), F(0)]
    for (a,b,c), coefficient in polynomial.items():
        for i, value in enumerate(_with_measure(a,b,c,q)):
            result[i] += coefficient * value
    return tuple(result)


def _pole(q):
    if isinstance(q, (float, bool, complex)):
        raise TypeError("the pole order must be exact")
    q = F(q)
    if q.denominator != 2 or q < F(5,2):
        raise ValueError("expected a half-integer pole at least 5/2")
    return q


def _check_three_terminal(stars, direct, q):
    m = len(stars)
    powers = tuple(x for row in stars for x in row) + tuple(x for x in direct if x)
    loops = 2*m + sum(bool(x) for x in direct) - 2
    if (m < 2 or len(direct) != 3 or any(len(row) != 3 for row in stars)
            or any(type(x) is not int for x in (*powers, *direct))
            or min(powers) < 1 or max(powers) >= q or sum(powers) != loops*q):
        raise ValueError("invalid three-terminal Schwinger powers or projective degree")
    if any(sum(row) >= 2*q for row in stars):
        raise ValueError("divergent star at infinity")
    for terminal_power, (i, j) in zip(direct, combinations(range(3), 2)):
        margin = terminal_power or q
        margin += sum(min(0, row[i]+row[j]-q) for row in stars)
        if margin <= 0:
            raise ValueError("divergent two-terminal subgraph")
    return loops


def three_terminal(stars, direct, q):
    """Schwinger powers at each trivalent vertex and on 01,02,12 (zero if absent).

    Returns coefficients of pi^(loops/2) and pi^(loops/2+2).
    """
    q = _pole(q)
    _check_three_terminal(stars, direct, q)
    beta = [tuple(q-x for x in row) for row in stars]
    return _position_integral(beta, tuple(q-x if x else 0 for x in direct), q)


def integrate(name, powers, q):
    """One convergent period in the edge ordering of cores.PRISM or cores.K33."""
    import cores
    import gutil
    q = _pole(q)
    if name not in cores.FAMILIES or len(powers) != 9 or any(type(a) is not int for a in powers):
        raise ValueError("expected nine integer powers on the prism or K33")
    if name == "K33":
        return three_terminal(list(zip(powers[:3], powers[3:6], powers[6:])), (0,0,0), q)
    if not gutil.convergent(cores.PRISM, powers, q):
        raise ValueError("divergent projective period")
    return _position_integral((tuple(powers[:3]), tuple(powers[3:6])), powers[6:], q)


def tetrahedron(spokes, rims, q):
    """K4 with one half-integer edge after a parallel reduction; channels pi, pi^3."""
    import gutil
    q = _pole(q)
    endpoints = ((0,1), (0,2), (0,3), (1,2), (2,3), (1,3))
    powers = tuple(spokes) + tuple(rims)
    if any(isinstance(a, (float, bool, complex)) for a in powers):
        raise TypeError("tetrahedron powers must be exact")
    fractional = [edge for edge, a in zip(endpoints, powers) if F(a).denominator == 2]
    if (len(spokes) != 3 or len(rims) != 3 or len(fractional) != 1 or any(F(a).denominator > 2 for a in powers)
            or not gutil.convergent(endpoints, powers, q)):
        raise ValueError("expected a convergent tetrahedron with one half-integer edge")
    satellite = next(i for i in range(4) if i not in fractional[0])
    fixed = [i for i in range(4) if i != satellite]
    beta = {edge: q-a for edge, a in zip(endpoints, powers)}
    star_powers = tuple(beta[tuple(sorted((i, satellite)))] for i in fixed)
    return _position_integral((star_powers,), tuple(beta[p] for p in combinations(fixed, 2)), q)


def terminal_order(edges):
    """Find three terminals and independent trivalent vertices of a simple graph."""
    indices = {tuple(sorted(edge)): i for i, edge in enumerate(edges)}
    vertices = sorted({v for edge in edges for v in edge})
    if len(indices) != len(edges) or len(vertices) < 5:
        return None
    for fixed in combinations(vertices, 3):
        rows = [tuple(indices.get(tuple(sorted((i, j)))) for i in fixed)
                for j in vertices if j not in fixed]
        direct = tuple(indices.get(pair) for pair in combinations(fixed, 2))
        if (all(None not in row for row in rows)
                and 3*len(rows) + sum(i is not None for i in direct) == len(edges)):
            return rows, direct
    return None


def integrate_network(order, coefficients, q):
    """Collect equivalent trivalent stars before integrating a weighted numerator."""
    rows, direct_indices = order
    pairs = tuple(combinations(range(3), 2))
    relabelings = [(perm, tuple(pairs.index(tuple(sorted((perm[i],perm[j])))) for i,j in pairs))
                   for perm in permutations(range(3))]
    grouped = Counter()
    for powers, coefficient in coefficients:
        direct = tuple(powers[i] if i is not None else 0 for i in direct_indices)
        key = min((tuple(direct[j] for j in pair_order),
                   tuple(sorted(tuple(powers[row[j]] for j in perm) for row in rows)))
                  for perm, pair_order in relabelings)
        grouped[key] += F(coefficient)
    result = [F(0), F(0)]
    orbits = 0
    for (direct, stars), coefficient in grouped.items():
        if coefficient:
            orbits += 1
            for i, value in enumerate(three_terminal(stars, direct, q)):
                result[i] += coefficient*value
    return tuple(result), orbits
