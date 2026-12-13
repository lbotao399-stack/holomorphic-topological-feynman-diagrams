"""Ordered exchanges in the crossing gauge, and the quantum derivative insertion."""

from collections import defaultdict
from functools import cache
from itertools import permutations, product
from math import comb, factorial, prod
from fractions import Fraction as Q
import json
from pathlib import Path
import sympy as s

from four_colors import exchange, N

g, h = s.symbols("g h")
theta = s.symbols("theta")
P, I = s.symbols("P I")
orders = list(permutations(range(4)))


def maxima(x, y):
    same = -s.Rational(1, 9) + 8 * g / 3
    common = 7 * h - 2 * g - s.Rational(1, 2)
    unique = 7 * h + 6 * g - s.Rational(4, 3)
    mixed = (s.Rational(1, 3) - unique) / 2
    if set(x) == set(y):
        return same if x[1] == y[1] else (s.Rational(1, 3) - same) / 2
    n = (x[1] in y) + (y[1] in x)
    if n == 2:
        return common if x[1] == y[1] else s.Rational(1, 3) - common - mixed
    return mixed if n else unique


def perpendicular(order):
    triple = lambda j, k: maxima(range(j, j + 3), order[k : k + 3])
    return s.expand(
        (sum(triple(j, k) for j, k in product(range(2), repeat=2)) - s.Rational(1, 3)) / 64
    )


def geometry():
    a, b, t = s.symbols("a b t", positive=True)
    x, y = s.symbols("x y", positive=True)
    u = x / s.sqrt(1 + x**2)
    v = y / s.sqrt(1 + y**2)
    F = 2 / s.pi * (u * s.atan(y / s.sqrt(1 + x**2)) + v * s.atan(x / s.sqrt(1 + y**2)))
    assert s.simplify(s.diff(F, x, y) - 4 / s.pi / (1 + x * x + y * y) ** 2) == 0
    U, V = s.sin(b) / s.cos(a), s.sin(a) / s.cos(b)
    assert s.simplify(s.Matrix([U, V]).jacobian([a, b]).det() - (U**2 * V**2 - 1)) == 0
    L = s.pi / 2
    T = s.tan(a) / s.cos(a) ** 2
    J0 = s.sin(2 * a) / 4
    S = (L - a) / 2 - J0
    inner = a * a * (S - (s.cot(a) - (L - a) - S) * s.tan(a) ** 2) / s.cos(a) ** 2
    Anti = a * a * (L - a) * T / 2 - L * (a / s.cos(a) ** 2 - s.tan(a)) / 2

    def rational(e):
        return s.cancel(
            e.expand(trig=True).subs(
                {
                    s.sin(a): 2 * t / (1 + t * t),
                    s.cos(a): (1 - t * t) / (1 + t * t),
                    s.tan(a): 2 * t / (1 - t * t),
                    s.cot(a): (1 - t * t) / (2 * t),
                }
            )
        )

    assert rational(s.diff(Anti, a) - inner) == 0
    assert s.simplify(s.limit(Anti, a, L, dir="-") - (1 - L**2 / 3) / 2) == 0
    correction = (L * s.tan(a) - a * (L - a) / s.cos(a) ** 2) / 2
    assert rational(s.diff(correction, a) - a / s.cos(a) ** 2 + a * (L - a) * T) == 0
    assert s.limit(correction, a, L, dir="-") == s.Rational(1, 2)
    J0 = s.Rational(7, 8) * h / g
    ell2 = 1 / (4 * g)
    assert s.expand(8 * g * (J0 - ell2 / 4 - s.Rational(1, 4))) == 7 * h - 2 * g - s.Rational(1, 2)
    assert s.expand(
        8 * g * ((1 - ell2 / 3) / 2 + J0 - ell2 / 2 + s.Rational(1, 4))
    ) == 7 * h + 6 * g - s.Rational(4, 3)


@cache
def trig(j, k):
    """Laurent coefficients before the common powers of 2 and i."""
    terms = defaultdict(int)
    for a in range(k + 3):
        for b in range(2 * j - k + 1):
            terms[a + b - j - 1] += (-1) ** (k + 2 - a) * comb(k + 2, a) * comb(2 * j - k, b)
    return [(d, c) for d, c in terms.items() if c]


@cache
def primitive(word):
    if not word:
        return {(0, 0): Q(1)}
    terms = defaultdict(Q)
    for (m, r), z in primitive(word[:-1]).items():
        for k, v in trig(*word[-1]):
            n = m + k
            if not n:
                terms[n, r + 1] += z * v / (r + 1)
            else:
                coeff = z * v / n
                for d in range(r, -1, -1):
                    terms[n, d] += coeff
                    coeff = -coeff * d / n
    terms[0, 0] -= sum(v for (n, d), v in terms.items() if d == 0)
    return {k: v for k, v in terms.items() if v}


@cache
def ordered(word):
    poly = defaultdict(Q)
    for (m, d), val in primitive(word).items():
        poly[d] += val
    return [(k, v) for k, v in poly.items() if v]


def chamber(order, K, perp=False):
    """Exact positive rectangular truncation, keyed by cos(theta), pi powers.
    Multiply by sin(theta)^(3n)/pi^n to recover the integral."""
    labels = [(j, k) for j in range(K + 1) for k in range(1 if perp else 2 * j + 1)]
    coeff = defaultdict(Q)
    n = len(order)
    for word in product(labels, repeat=n):
        J = sum(j for j, k in word)
        s0 = sum(k for j, k in word)
        a = prod((j + 1) * comb(2 * j, k) for j, k in word)
        scalar = Q((-1) ** (s0 + n) * a, 2 ** (4 * J + 6 * n))
        for i, p in ordered(word):
            for j, q in ordered(tuple(word[v] for v in order)):
                if (i + j) % 2 == 0:
                    coeff[s0, i + j] += scalar * p * q * (-4) ** ((i + j) // 2)
    return {k: v for k, v in coeff.items() if v}


def poly(d):
    c, r = s.symbols("c r")
    return sum(s.Rational(v.numerator, v.denominator) * c**j * r**k for (j, k), v in d.items())


def insertions(perm):
    for j in range(4):
        for p in orders:
            if tuple(i - int(i > j) for i in p if i != j) == perm:
                yield p


def truncated(K, perp):
    c, r = s.symbols("c r")
    values = {order: poly(chamber(order, K, perp)) for order in orders}
    one = poly(chamber((0,), K, perp))
    assert s.expand(sum(values.values()) - one**4 / 24) == 0
    for p, f in values.items():
        assert f == values[tuple(p.index(i) for i in range(4))]
        assert s.expand(f.subs(c, -c) - values[p[::-1]]) == 0
    for perm in permutations(range(3)):
        v = sum(values[p] for p in insertions(perm))
        assert s.expand(v - one * poly(chamber(perm, K, perp))) == 0
    primitive.cache_clear()
    ordered.cache_clear()
    return dict(
        K=K,
        perpendicular=perp,
        one=str(one),
        same=str(values[(0, 1, 2, 3)]),
        reversed=str(values[(3, 2, 1, 0)]),
    )


def coupling():
    z, b, r = s.symbols("z b r", positive=True)
    assert s.diff(b / (r + z * b) ** 2, z, 2) == 6 * b**3 / (r + z * b) ** 4
    assert s.integrate(6 * b**3 / (r + z * b) ** 4, (r, 0, s.oo)) == 2 / z**3
    assert s.diff(1 / z, z, 3) + (-1) ** 3 * s.diff(1 / z, z, 3) == 0
    gamma = N * N / 144 + N * N * g / 48 + s.Rational(1, 24)
    C = P - I / N
    second = ((1 + 1 / N**2) * I - 2 * P / N) / 2 + N * theta * C / (2 * s.pi)
    p, q = exchange((0, 1))
    t, u = exchange((1, 0))
    v = (p * P + q * I) * (s.pi - theta) / (2 * s.pi) + (t * P + u * I) * theta / (2 * s.pi)
    assert s.simplify(second - v) == 0
    return [str(s.expand(8 * gamma * second).coeff(x)) for x in (P, I)]


def intervals():
    def atan(q):
        A = sum(Q((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(12))
        return A, A + Q(1, 25 * q**25)

    a, b = atan(5)
    c, d = atan(239)
    plo, phi = 16 * a - 4 * d, 16 * b - 4 * c
    z0 = sum(Q(1, n**3) for n in range(1, 51))
    zlo, zhi = z0 + Q(1, 2 * 51**2), z0 + Q(1, 2 * 50**2)
    vals = {}
    for v in set(map(perpendicular, orders)):
        xs = [
            s.simplify(v.subs({g: 1 / p**2, h: z / p**2}))
            for p, z in product((plo, phi), (zlo, zhi))
        ]
        vals[str(v)] = (int(min(xs) * 10**8), int(max(xs) * 10**8) + 1)
    sorted_ranges = sorted(vals.values())
    assert len(vals) == 6 and sorted_ranges[0][0] > 0
    assert all(a[1] < b[0] for a, b in zip(sorted_ranges, sorted_ranges[1:]))
    return dict(sorted(vals.items()))


def execute():
    geometry()
    grouped = defaultdict(list)
    aggregate = [0, 0]
    for order in orders:
        val = perpendicular(order)
        grouped[str(val)].append("".join(str(i + 1) for i in order))
        for j, col in enumerate(exchange(order)):
            aggregate[j] += val * col
    assert sum(map(perpendicular, orders)) == s.Rational(1, 24)
    for perm in permutations(range(3)):
        marg = sum(perpendicular(p) for p in insertions(perm))
        expected = s.Rational(1, 72) + g / 6 if perm[1] == 1 else s.Rational(5, 144) - g / 12
        assert s.expand(marg - expected) == 0
    return dict(
        perpendicular=dict(grouped),
        intervals_scaled_1e8=intervals(),
        swap_identity=list(map(str, map(s.expand, aggregate))),
        correction=coupling(),
        truncated=[truncated(1, False), truncated(4, True)],
    )


if __name__ == "__main__":
    print(json.dumps(execute(), indent=2))
