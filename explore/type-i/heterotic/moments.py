"""Lattice and oscillator sums against modular forms, without theta function libraries."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, isqrt

# Multiply the index by q so index n here gives the Fourier term q^(n-1).
LAST = 13
ONE = (1,) + (0,) * LAST


def mul(x, y):
    return tuple(sum(x[k] * y[n - k] for k in range(n + 1)) for n in range(LAST + 1))


def power(x, j):
    y = ONE
    for _ in range(j):
        y = mul(y, x)
    return y


def add(*terms):
    return tuple(sum(row) for row in zip(*terms))


def scale(a, x):
    return tuple(a * v for v in x)


def sigma(n, k):
    return sum(d**k for d in range(1, n + 1) if n % d == 0)


def eisenstein(k, a):
    return (1,) + tuple(a * sigma(n, k - 1) for n in range(1, LAST + 1))


E2 = eisenstein(2, -24)
E4 = eisenstein(4, 240)
E6 = eisenstein(6, -504)


def partitions(count):
    result = ONE
    for n in range(1, LAST + 1):
        a = tuple(
            comb(j // n + count - 1, j // n) if j % n == 0 else 0
            for j in range(LAST + 1)
        )
        result = mul(result, a)
    return result


def discriminant():
    delta = add(power(E4, 3), scale(-1, power(E6, 2)))
    assert all(n % 1728 == 0 for n in delta)
    return tuple(n // 1728 for n in delta)


@cache
def shells(weights):
    """Return multiplicities of (norm/2, twice the Cartan charge) on D_r^+."""
    assert len(weights) in (8, 16)
    result = Counter()
    for half in (0, 1):
        # m = twice a lattice coordinate. Retain even sum of the integral parts.
        choices = [
            (m, m * m, (m // 2) % 2)
            for m in range(-isqrt(8 * LAST), isqrt(8 * LAST) + 1)
            if m % 2 == half
        ]
        current = {(0, 0, 0): 1}
        for w in weights:
            new = Counter()
            for (norm, charge, parity), count in current.items():
                for m, square, bit in choices:
                    if norm + square <= 8 * LAST:
                        new[norm + square, charge + w * m, parity ^ bit] += count
            current = new
        for (norm, charge, parity), count in current.items():
            if not parity:
                assert norm % 8 == 0
                result[norm // 8, charge] += count
    assert sum(v for (n, z), v in result.items() if n == 1) == (
        240 if len(weights) == 8 else 480
    )
    return result


@cache
def oscillators(x):
    """Fourteen neutral towers and five pairs of oppositely weighted towers."""
    result = Counter({(0, 0): 1})
    for n in range(1, LAST + 1):
        for w in (*x, *(-j for j in x)):
            out = Counter()
            for (degree, charge), mass in result.items():
                for j in range((LAST - degree) // n + 1):
                    out[degree + n * j, charge + 2 * j * w] += mass
            result = out
    neutral = partitions(14)
    return combine(result, {(i, 0): v for i, v in enumerate(neutral)})


def combine(u, v):
    rows = [[] for _ in range(LAST + 1)]
    for (n, c), m in v.items():
        rows[n].append((c, m))
    result = Counter()
    for (n, c), m in u.items():
        for j in range(LAST - n + 1):
            for d, count in rows[j]:
                result[n + j, c + d] += m * count
    return result


def ahat(x, size=4):
    # Invert 2 sinh(w t/2)/(w t) for each tangent weight by recurrence.
    a = [F(1)] + [F(0)] * (size - 1)
    for w in x:
        for k in range(1, size):
            a[k] -= sum(
                a[k - j] * F(w, 2) ** (2 * j) / factorial(2 * j + 1)
                for j in range(1, k + 1)
            )
    return a


def coefficients(dist, x, size=4):
    # Integer charge sums precede all Taylor denominators.
    a = ahat(x, size)
    sums = [[0] * (LAST + 1) for _ in range(size)]
    for (n, c), v in dist.items():
        for k in range(size):
            sums[k][n] += v * c ** (2 * k)
    moments = [scale(F(1, 4**k * factorial(2 * k)), row) for k, row in enumerate(sums)]
    return tuple(
        add(*(scale(a[k - j], moments[j]) for j in range(k + 1))) for k in range(size)
    )


def charges(f, exceptional):
    if exceptional:
        return combine(shells(f[:8]), shells(f[8:]))
    return shells(f)


@cache
def modular(a, u, v, b, p):
    # Completed index of weights -4,-2,0,2. The series have been multiplied by q.
    quotient = partitions(24)
    pole = -F(a**3, 82944) - F(a * u, 69120) - F(v, 181440)
    complete = (
        mul(power(E4, 2), quotient),
        scale(-F(a, 24), mul(mul(E4, E6), quotient)),
        add(
            scale(F(a * a, 1152) + F(u, 2880), mul(power(E4, 3), quotient)),
            (0, b) + (0,) * (LAST - 1),
        ),
        scale(pole, mul(mul(power(E4, 2), E6), quotient)),
    )
    result = []
    for k in range(4):
        result.append(
            add(
                *(
                    scale(
                        F(a - p, 24) ** j / factorial(j),
                        mul(power(E2, j), complete[k - j]),
                    )
                    for j in range(k + 1)
                )
            )
        )
    return tuple(result)


def invariants(f, x):
    assert len(f) == 16 and len(x) == 5 and sum(x) == 0
    a1, a2 = (sum(w * w for w in block) for block in (f[:8], f[8:]))
    a = a1 + a2
    p, u, v = (sum(w**k for w in x) for k in (2, 4, 6))
    return a, p, u, v, -3 * a1 * a2, 2 * sum(w**4 for w in f) - a**2


def check(f, x):
    a, p, u, v, be, bd = invariants(f, x)
    values = []
    for exceptional, b in ((True, be), (False, bd)):
        direct = coefficients(combine(charges(f, exceptional), oscillators(x)), x)
        predicted = modular(a, u, v, b, p)
        assert direct == predicted, (f, x, exceptional)
        assert direct[0][1] == 504
        heat = 15 * (a - p) * (a * a + b - F(a * p, 2) + F(p * p, 8) + F(u, 4))
        assert 360 * direct[3][1] == heat
        values.append(direct)
    for n in range(LAST + 1):
        diff = tuple(v[n] - w[n] for v, w in zip(*values))
        assert diff == (
            0,
            0,
            (be - bd) * int(n == 1),
            F((a - p) * (be - bd), 24) * (E2[n - 1] if n else 0),
        )
    print("a,p,u,v,bE,bD", a, p, u, v, be, bd, "heat", *(360 * y[3][1] for y in values))
    return values


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert mul(discriminant(), partitions(24)) == (0, 1) + (0,) * (LAST - 1)
    f0 = (1, *([0] * 7)) * 2
    f1 = (2, -1, 0, 0, 1, 0, -1, 0, 1, 0, 2, -1, 0, 0, 1, 2)
    f2 = tuple(range(-3, 5)) * 2
    cases = [
        (f0, (0,) * 5),
        (f0, (1, -1, 0, 0, 0)),
        (f0, (2, -2, 0, 0, 0)),
        (f1, (1, -2, 0, -1, 2)),
        (f2, (-1, 2, 3, -5, 1)),
        ((0,) * 16, (1, -1, 1, -2, 1)),
        ((1,) * 16, (1, -2, 0, -1, 2)),
    ]
    for i, (f, x) in enumerate(cases):
        e, d = check(f, x)
        if i == 0:
            print(
                "index degree 6 difference q^0 through q^%s" % (LAST - 1),
                *(e[3][n] - d[3][n] for n in range(1, LAST + 1)),
            )
            print("q^1 multiplicity", e[0][2])
    print(
        "levels",
        -1,
        LAST - 1,
        "two lattices, four moments, checks",
        len(cases) * 2 * 4 * (LAST + 1),
    )
