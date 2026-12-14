"""Rational checks of the ordered character slot bound. No numerical quadrature."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
import json
from math import factorial as fact, prod


def multiply(a, b):
    out = defaultdict(int)
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if j == k:
                out[i, l] += x * y
    return {r: c for r, c in out.items() if c}


def add(*args):
    out = defaultdict(int)
    for scale, a in args:
        for r, x in a.items():
            out[r] += scale * x
    return {r: c for r, c in out.items() if c}


def comm(a, b):
    return add((1, multiply(a, b)), (-1, multiply(b, a)))


def trace(a, b):
    return sum(x * b.get((j, i), 0) for (i, j), x in a.items())


def arrows(n):
    # The i-th block arrow goes from block i to block i+1, cyclically.
    # Number the letters U S_1 ... S_n V S_(n+1) starting at 0.
    slots = tuple(range(1, n + 1)) + (n + 2,)

    def block(i, u, v):
        j = (i + 1) % (n + 3)
        return {
            (2 * i + h, 2 * j + k): x * y
            for h, x in enumerate(u)
            for k, y in enumerate(v)
            if x * y
        }

    def scalar(i, z, partial=None):
        incoming = 1 if i == n + 2 else 0
        outgoing = 1 if i == n else 0
        u = (1, z[incoming])
        v = (z[outgoing], -1)
        if partial is None:
            return block(i, u, v)
        return add(
            (int(incoming == partial), block(i, (0, 1), v)),
            (int(outgoing == partial), block(i, u, (1, 0))),
        )

    def ghost(i, t, d=0):
        r = max(n - 3, 0)

        def power(k):
            return fact(k) // fact(k - d) * t ** (k - d) if k >= d else 0

        return add(
            (power(r + 1), block(i, (1, 0), (1, 0))),
            (-power(r), block(i, (1, 0), (0, 1))),
            (power(r + 2), block(i, (0, 1), (1, 0))),
            (-power(r + 1), block(i, (0, 1), (0, 1))),
        )

    return slots, scalar, ghost


def positions(n):
    if n == 1:
        return ((1, 1), (0, 0))
    if n == 2:
        return ((0, -1), (-1, 0), (0, 0))
    return tuple((n - i, 0) for i in range(n + 1))


def check_profile(n):
    slots, scalar, ghost = arrows(n)
    table = positions(n)
    # Interpolate in x-2y, separating also the three positions of n=2.
    labels = [x - 2 * y for x, y in table]

    def poly(z, d):
        out = []
        for i, s in zip(slots, labels):
            others = [k for k in labels if k != s]
            variables = [z[0] - 2 * z[1] - k for k in others]
            den = prod(s - k for k in others)
            out.append((F(prod(variables), den), scalar(i, z, d)))
            if d is not None:
                slope = sum(prod(variables[:j] + variables[j + 1 :]) for j in range(n))
                out.append((F((1, -2)[d] * slope, den), scalar(i, z)))
        return add(*out)

    for i, z in zip(slots, table):
        assert poly(z, None) == scalar(i, z)
    for z in [(-2, -3), (1, -2), (3, 1)]:
        s = poly(z, None)
        sx, sy = poly(z, 0), poly(z, 1)
        u, v = ghost(0, z[0]), ghost(n + 1, z[1])
        assert not multiply(s, s)
        for a, b in ((s, u), (s, v), (u, v), (sx, v), (sy, u)):
            assert not multiply(a, b) and not multiply(b, a)
        for a in (sx, sy):
            assert not add((1, multiply(s, a)), (1, multiply(a, s)))
        assert n < 3 or ghost(0, z[0], n - 1) == ghost(0, 0, n - 1)


def density(n):
    # Product of independent moments in the fan chart.
    value = F(fact(n - 1), fact(n + 1))
    for j in range(1, n):
        value *= F(1, n - j + 1) * F(fact(j - 1), fact(j + 1))
    assert value == F(1, (n + 1) * fact(n) ** 3)
    return value


def cubature(n):
    # Exact interpolation for degree <=2 in each independent parameter.
    # Cardinal polynomials on 0,1,2, in ascending coefficients.
    basis = ((2, -3, 1), (0, 4, -2), (0, -1, 1))

    def moment(orders):
        if n == 1:
            a, b = orders
            return F(fact(a) * fact(b), fact(a + b + 2))
        a, b, c, d = orders
        return F(fact(c) * fact(d + 1), (a + 2) * (b + 2) * fact(c + d + 3))

    @cache
    def value(k):
        return moment(k)

    grid = list(product(range(3), repeat=2 * n))
    ans = {
        p: sum(value(k) * prod(basis[i][j] for i, j in zip(p, k)) for k in grid)
        / 2 ** (2 * n)
        for p in grid
    }
    assert sum(ans.values()) == density(n)
    return {p: x for p, x in ans.items() if x}


def barycentric(n, r):
    if n == 1:
        a, b = r
        return (1 - a, a), (b, 1 - b)
    a, b, c, d = r
    return (1 - a + a * (1 - c) * (1 - b), a * b * (1 - c), a * c), (
        d * (1 - b),
        d * b,
        1 - d,
    )


def contacts(n):
    ss, scalar, ghost = arrows(n)
    loc = positions(n)
    mats = [scalar(i, z) for i, z in zip(ss, loc)]

    def pair(p, q):
        return ghost(0, p, n - 1), ghost(n + 1, q, n - 1)

    counts = []
    values = []
    for reverse in (False, True):

        def endpoints(i, j):
            return (i, j) if not reverse else (j, i)

        sign = (-1) ** ((n + 1) * reverse)
        if n < 3:
            result = F(0)
            count = 0
            for order in permutations(range(n + 1)):
                cell = F(0)
                for r, weight in cubature_cached(n).items():
                    a, b = endpoints(*barycentric(n, r))
                    x = sum(c * loc[i][0] for i, c in zip(order, a))
                    y = sum(c * loc[i][1] for i, c in zip(order, b))
                    left, right = endpoints(*pair(x, y))
                    for i in reversed(order):
                        right = comm(mats[i], right)
                    cell += weight * trace(left, right)
                count += cell != 0
                result += cell
        else:
            left, right = endpoints(*pair(0, 0))

            @cache
            def sum_adj(mask):
                if not mask:
                    return right
                return add(
                    *[
                        (1, comm(mats[i], sum_adj(mask ^ (1 << i))))
                        for i in range(n + 1)
                        if mask >> i & 1
                    ]
                )

            result = density(n) * trace(left, sum_adj(2 ** (n + 1) - 1))
            count = None
            if n <= 6:
                count = 0
                total = 0
                for order in permutations(mats):
                    cell = right
                    for a in reversed(order):
                        cell = comm(a, cell)
                    raw = trace(left, cell)
                    total += raw
                    count += raw != 0
                assert result == density(n) * total
        if count is not None:
            assert count == n + 1
        counts.append(count)
        values.append(sign * result)
    assert values[0] == values[1]
    # Strip g^2 tau^n xi eta / (32 pi^2)^n.  The ghost normalizations
    # square to -g^2; the path reversal divisor is 2.
    coefficient = (-1) ** (n + 1) * sum(values) / 2
    expected = {1: -F(1, 36), 2: F(1, 54)}.get(n, F((-1) ** n, n * n * fact(n)))
    assert coefficient == expected
    # Exterior compression. Each transition j contributes
    # (alpha_j-z beta_j)(alpha_j-w beta_j)=(z-w) alpha_j beta_j.
    L = n + 3
    sequence = [x for i in range(L) for x in (2 * ((i - 1) % L) + 1, 2 * i)]
    assert (
        sum(x > y for i, x in enumerate(sequence) for y in sequence[i + 1 :]) % 2 == 1
    )
    receipt = {
        "order": n,
        "rank": 2 * L,
        "compressed_rank": L,
        "oriented_color_integrals": list(map(str, values)),
        "coefficient": str(coefficient),
    }
    if counts[0] is not None:
        receipt["nonzero_permutations"] = counts
    return receipt


cubature_cached = cache(cubature)

if __name__ == "__main__":
    output = []
    for n in range(1, 13):
        check_profile(n)
        output.append(contacts(n))
    print(json.dumps(output, indent=2))
