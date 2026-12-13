"""Fast exact projective K4 with one half-integral edge.

period(alpha, q) accepts edges 01, 02, 03, 12, 13, 23 in that order.
The two returned Fractions are coefficients of pi and pi cubed.
See period.md for the regulator, the pole bound and the cut normalization.
"""
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import combinations
from math import factorial, prod
from numbers import Rational

from flint import fmpq_poly

EDGES = tuple(combinations(range(4), 2))
TRIANGLES = tuple(tuple(j for j, e in enumerate(EDGES) if v not in e) for v in range(4))
ZERO = fmpq_poly()
ONE = fmpq_poly([1])
Z = fmpq_poly([0, 1])


def _ordering(edge):
    i, j = edge
    k, l = (v for v in range(4) if v not in edge)
    return tuple(EDGES.index(tuple(sorted(e))) for e in ((i,k),(i,l),(j,k),(j,l),(k,l)))


ORDER = tuple(map(_ordering, EDGES))


@cache
def _half_gamma(n):
    """Gamma(n+1/2) divided by sqrt(pi), for integral n."""
    if n < 0:
        return Q((-4)**(-n) * factorial(-n), factorial(-2*n))
    return Q(factorial(2*n), 4**n * factorial(n))


@cache
def _divide(constant, width):
    """Taylor series of 1/(constant+z) with nonzero integer constant."""
    return fmpq_poly([(-1)**i * constant**(width-1-i) for i in range(width)], constant**width)


@lru_cache(maxsize=2)
def _calculator(d):
    """Keep the intermediate states of the two most recent odd dimensions."""
    @cache
    def bubble(a, b, width):
        # G(a,b)/G(1,1), where D = d + z.
        if a > b:
            return bubble(b, a, width)
        if b == 1:
            return ONE
        j = b-1
        ratio = fmpq_poly([2*(a+j)-d, -1]) * fmpq_poly([d-a-j-1, 1])
        ratio *= _divide(d-2*j-2, width)
        return (bubble(a, j, width) * ratio / j).truncate(width)

    @cache
    def shifted(i, n, width):
        # n = S-d, where S is the sum of the five uncut indices.
        if i == 1:
            if n == 1:
                return ONE
            return (shifted(1, n-1, width) * _divide(1-n, width)).truncate(width)
        j = i-1
        ratio = fmpq_poly([j-n, 1]) * fmpq_poly([d+2*n-2*j-2, -1])
        ratio *= _divide(d-2*j-2, width)
        return (shifted(j, n, width) * ratio / j).truncate(width)

    @cache
    def solve(a, b, c, h, e, width):
        # Coefficients of the two masters, both multiplied by z. A path
        # ending at a vanishing index only uses ordinary Taylor series.
        if not e:
            if not c or not h:
                return ZERO, ZERO
            return (Z * bubble(a, b, width) * bubble(c, h, width)).truncate(width), ZERO
        if not c or not h:
            i, j = (a, h) if not c else (b, c)
            n = a+b+c+h+e-d
            return ZERO, (Z * bubble(j, e, width) * shifted(i, n, width)).truncate(width)
        pole = d-2*e-a-b
        child = width + (not pole)
        r = solve(a+1, b, c, h, e-1, child)
        s = solve(a+1, b, c-1, h, e, child)
        t = solve(a, b+1, c, h, e-1, child)
        u = solve(a, b+1, c, h-1, e, child)
        out = []
        for j in (0, 1):
            p = a*(r[j]-s[j])+b*(t[j]-u[j])
            if pole:
                p = (p * _divide(pole, width)).truncate(width)
            else:
                if p[0]:
                    raise ArithmeticError('Exceeded the simple coefficient pole bound')
                p = p.right_shift(1)
            out.append(p)
        return tuple(out)

    return solve


@cache
def _period(d, a, b, c, h, e):
    first, second = _calculator(d)(a, b, c, h, e, 3)
    if first[0] or second[0] or second[1]:
        raise ArithmeticError('A convergent kite retained a pole')
    n = a+b+c+h+e-d
    m = d//2
    # The removed power equals q-n, q = m+1/2.
    scale = prod(factorial(x-1) for x in (a,b,c,h,e)) * _half_gamma(m-n) / _half_gamma(m)
    x = _half_gamma(m-1)**2 * _half_gamma(1-m) / factorial(d-3)
    residue = (_half_gamma(m-1) * factorial(n-1)
               / (_half_gamma(m+n-1)*_half_gamma(m-n)))
    return (scale*x*residue*Q(str(second[2])), scale*x*x*Q(str(first[1])))


def period(alpha, q):
    """Return (a,b) when the Schwinger period is pi*(a+b*pi**2)."""
    alpha = tuple(alpha)
    if len(alpha) != 6:
        raise ValueError('A tetrahedron has six edges')
    if any(isinstance(t, bool) or not isinstance(t, Rational) for t in (*alpha, q)):
        raise TypeError('Use exact integer or Fraction powers')
    if q.denominator != 2 or q < Q(5,2):
        raise ValueError('The level must be half-integral and at least 5/2')
    odd = [i for i, t in enumerate(alpha) if t.denominator == 2]
    if len(odd) != 1 or any(t.denominator > 2 for t in alpha):
        raise ValueError('Exactly one exceptional half-integral edge is required')
    if sum(alpha) != 3*q or any(t <= 0 or t >= q for t in alpha):
        raise ValueError('Wrong total degree or edge bounds')
    if any(sum(alpha[j] for j in triangle) <= q for triangle in TRIANGLES):
        raise ValueError('Divergent triangle')
    a,b,c,h,e = (int(alpha[i]) for i in ORDER[odd[0]])
    # Keep the smaller pair on the side decreased by the recursion.
    a,b,c,h = min(((a,b,c,h),(b,a,h,c),(c,h,a,b),(h,c,b,a)),
                  key=lambda p: (p[2]+p[3], p))
    return _period(int(q.numerator),a,b,c,h,e)
