"""Rational G-function coefficients for convergent projective graph periods.

Integrate one edge by beta, then use one common generating variable for the
two remaining polynomials. Positive coefficients and a rational tail bound.
Input powers are positive integers. The pole can be integral or half-integral.
See subject/foundations/periods/ALL_ORDERS.md for the proof.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, permutations, islice
from math import comb, factorial, isqrt, lcm, prod
from numbers import Integral

from flint import fmpz_mpoly_ctx

from .graph import Graph


def _integer(x, name):
    if isinstance(x, bool) or not isinstance(x, Integral):
        raise TypeError(f"{name} must be an integer")
    return int(x)


def _power(x):
    if isinstance(x, (bool, float)):
        raise TypeError("pole must be an exact rational")
    q = F(x)
    if q <= 0 or q.denominator not in (1, 2):
        raise ValueError("positive integer or half-integer pole required")
    return q


def _cotrees(g):
    for cut in combinations(range(g.ne), g.loops):
        omitted = frozenset(cut)
        parent = list(range(g.nv))

        def root(i):
            while parent[i] != i:
                i = parent[i]
            return i

        for i, (u, v) in enumerate(g.edges):
            if i not in omitted:
                a, b = root(u), root(v)
                if a == b:
                    break
                parent[a] = b
        else:
            yield omitted


def _prefix(order, cotrees):
    values = []
    for cut in cotrees:
        h = 0
        row = []
        for i in order[:-1]:
            h += int(i in cut)
            row.append(h)
        values.append(tuple(row))
    minimum = tuple(map(min, zip(*values, strict=True)))
    support = tuple(
        sorted(tuple(a - b for a, b in zip(v, minimum, strict=True)) for v in values)
    )
    if (0,) * len(minimum) not in support:
        raise ArithmeticError("no simultaneous greedy basis")
    return minimum, support


def _normalizer(count, pole):
    if F(pole).denominator == 1:
        return F(count), F(1, count ** int(pole))
    # Square rational slightly above count, to keep the outside constant rational.
    num = isqrt(256 * count - 1) + 1
    root = F(num, 16)
    return root**2, root ** (-int(2 * pole))


@dataclass(frozen=True)
class _Sector:
    twice_exponents: tuple
    left: tuple
    right: tuple


def _moments(poly, twice_exponents):
    # Integrate all powers with a common denominator, no floating arithmetic.
    tables = []
    den = 1
    for s, k in zip(twice_exponents, poly.degrees(), strict=True):
        divisors = [s + 2 * j for j in range(int(k) + 1)]
        common = lcm(*divisors)
        den *= common
        tables.append([2 * (common // d) for d in divisors])
    total = sum(
        int(c) * prod(tab[int(j)] for tab, j in zip(tables, exps, strict=True))
        for exps, c in poly.terms()
    )
    return F(total, den)


@dataclass(frozen=True)
class GPeriod:
    """Positive scalar period. Construct with GPeriod.build(graph, q, alpha).

    coefficients() yields the terms at z=1 in increasing degree. interval(j)
    intersects the raw and accelerated bounds through j. The sum is the integral,
    with no Gamma factors left to multiply. Computation has no implicit cap.
    """

    a: int
    b: F
    dimension: int
    sectors: tuple
    scale_a: F
    scale_b: F
    prefactor: F
    slope: int
    shift: int

    @classmethod
    def build(cls, graph, q, alpha, pivot=0):
        if not isinstance(graph, Graph):
            raise TypeError("graph must be an htk.Graph")
        g = graph
        if not g.is_connected() or g.ne < 2 or g.loops < 1:
            raise ValueError(
                "connected graph with at least two edges and a cycle required"
            )
        q = _power(q)
        alpha = tuple(_integer(i, "edge power") for i in alpha)
        if (
            len(alpha) != g.ne
            or sum(alpha) != q * g.loops
            or not all(0 < i < q for i in alpha)
        ):
            raise ValueError("check the powers, homogeneity and 0 < alpha_e < q")
        pivot = _integer(pivot, "pivot")
        if not 0 <= pivot < g.ne:
            raise ValueError("invalid pivot edge")
        a, b = alpha[pivot], q - alpha[pivot]
        beta = F(factorial(a - 1)) / prod(b + i for i in range(a))
        left, right = [], []
        for cut in _cotrees(g):
            (left if pivot in cut else right).append(cut)
        if not left or not right:
            raise ValueError("the pivot must be neither a loop nor a bridge")
        ma, fa = _normalizer(len(left), a)
        mb, fb = _normalizer(len(right), b)
        d = g.ne - 2
        pieces = Counter()
        shift = 0
        for order in permutations(i for i in range(g.ne) if i != pivot):
            u, la = _prefix(order, left)
            v, lb = _prefix(order, right)
            h = 0
            twice = []
            for i, e in enumerate(order[:-1]):
                h += alpha[e]
                s = 2 * h - 2 * a * u[i] - int(2 * b) * v[i]
                if s <= 0:
                    raise ValueError("non-integrable graph period at a sector face")
                shift = max(shift, s)
                twice.append(s)
            pieces[_Sector(tuple(twice), la, lb)] += 1
        return cls(
            a, b, d, tuple(pieces.items()), ma, mb, beta * fa * fb, 2 * g.loops, shift
        )

    @property
    def rho(self):
        return 1 - 1 / max(self.scale_a, self.scale_b)

    @property
    def mass(self):
        return self.prefactor * sum(
            m * prod(F(2, s) for s in k.twice_exponents) for k, m in self.sectors
        )

    @property
    def multiplier(self):
        return 4 * lcm(self.scale_a.numerator, self.scale_b.numerator)

    def denominator(self, level):
        """Explicit common denominator for coefficients through level."""
        level = _integer(level, "level")
        if level < 0:
            raise ValueError("negative level")
        d = lcm(*range(1, self.slope * level + self.shift + 1))
        return self.prefactor.denominator * self.multiplier**level * d**self.dimension

    def _one_series(self, k, multiplicity):
        ctx = fmpz_mpoly_ctx.get(tuple(f"x{i}" for i in range(self.dimension)))
        z = (0,) * self.dimension
        scale = self.multiplier

        def form(support, normalizer):
            v = Counter({z: scale})
            coeff = F(scale) / normalizer
            assert coeff.denominator == 1
            for mon in support:
                v[mon] -= int(coeff)
            return ctx.from_dict(dict(v))

        left = form(k.left, self.scale_a)
        right = form(k.right, self.scale_b)
        both = left * right
        current, previous = ctx.constant(1), ctx.constant(0)
        r = 0
        while True:
            yield (
                multiplicity
                * self.prefactor
                * _moments(current, k.twice_exponents)
                / scale**r
                if current
                else F(0)
            )
            nxt = (
                2 * (r + self.a) * left + (2 * r + int(2 * self.b)) * right
            ) * current - (2 * (r + self.a - 1) + int(2 * self.b)) * both * previous
            nxt, rest = divmod(nxt, 2 * r + 2)
            if rest:
                raise ArithmeticError("nonintegral rescaled series coefficient")
            previous, current = current, nxt
            r += 1

    def coefficients(self):
        if not self.dimension or not self.rho:
            yield self.mass
            while True:
                yield F(0)
        series = [self._one_series(k, m) for k, m in self.sectors]
        while True:
            yield sum(next(s) for s in series)

    def tail(self, degree, last):
        """Bound the omitted sum using degree's coefficient or the full mass."""
        if not self.rho:
            return F(0)
        q = self.a + self.b
        ratio = self.rho * (degree + q) / (degree + 1)
        if ratio < 1:
            return last * ratio / (1 - ratio)
        # Positive majorant at z=1. A bound even at an early stopping point.
        return self.mass * max(self.scale_a, self.scale_b) ** ((int(2 * q) + 1) // 2)

    def prefix(self, level):
        """Finite coefficient table, storing a single sector at a time."""
        level = _integer(level, "level")
        if level < 0:
            raise ValueError("negative level")
        out = [F(0)] * (level + 1)
        if not self.dimension or not self.rho:
            out[0] = self.mass
        else:
            for k, m in self.sectors:
                for j, c in enumerate(islice(self._one_series(k, m), level + 1)):
                    out[j] += c
        return tuple(out)

    @property
    def radius_parameter(self):
        # Pick r rational so rho <= 4r/(1+r)^2, without floating arithmetic.
        value = max(self.scale_a, self.scale_b)
        num = isqrt((value.numerator * 256**2 - 1) // value.denominator) + 1
        return F(num - 256, num + 256)

    def accelerated(self, terms):
        """Rational quadratic substitution, through the same degree."""
        r = self.radius_parameter
        h = 2 * self.a + int(2 * self.b)
        return tuple(
            sum(
                terms[j]
                * (1 + r) ** (h + 2 * j)
                * (-r) ** (i - j)
                * comb(h + i + j - 1, i - j)
                for j in range(i + 1)
            )
            for i in range(len(terms))
        )

    def error(self, level):
        """Two-sided absolute error bound of the transformed series."""
        level = _integer(level, "level")
        if level < 0:
            raise ValueError("negative level")
        r = self.radius_parameter
        if not r:
            return F(0)
        h = 2 * self.a + int(2 * self.b)
        tail = (1 - r) ** (-h) - sum(
            comb(h + i - 1, i) * r**i for i in range(level + 1)
        )
        return self.mass * (1 + r) ** h * tail

    def interval(self, level):
        terms = self.prefix(level)
        lo = sum(terms)
        hi = lo + self.tail(level, terms[-1])
        target = sum(self.accelerated(terms))
        err = self.error(level)
        lo, hi = max(lo, target - err), min(hi, target + err)
        if lo > hi:
            raise ArithmeticError("inconsistent independent series bounds")
        return lo, hi

    def required_level(self, width):
        """Sufficient truncation order computable without any moments."""
        if isinstance(width, (float, bool)) or F(width) <= 0:
            raise ValueError("positive rational width required")
        width = F(width)
        if not self.radius_parameter:
            return 0
        low, high = -1, 1
        while 2 * self.error(high) > width:
            low, high = high, high * 2
        while high - low > 1:
            mid = (low + high) // 2
            if 2 * self.error(mid) > width:
                low = mid
            else:
                high = mid
        return high

    def enclose(self, width):
        return self.interval(self.required_level(width))
