"""Integral completions of the K3 anomaly vectors with separated left charges."""

from collections import Counter
from itertools import pairwise, product
from math import gcd


def scaled(c, v):
    return tuple(c * x for x in v)


def add(*vectors):
    return tuple(map(sum, zip(*vectors, strict=True)))


def sub(v, w):
    return add(v, scaled(-1, w))


def basis(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


def test(k1, k2, d):
    N = 24 - k1 - k2
    # u is the primitive integral ray parallel to the interval charge.
    # The vector -a-b1-b2 is d u. v pairs to one with u.
    n = 12 - k2
    if d == 1:
        if n % 4:
            return False
        r = 1
        slope = n // 4 - 1
    else:
        assert d == 2
        r = n
        slope = 0
    u, v, *e = basis(N + 2)

    def pair(x, y):
        return (
            x[0] * y[1]
            + x[1] * y[0]
            + r * x[1] * y[1]
            - sum(a * b for a, b in zip(x[2:], y[2:]))
        )

    assert pair(u, v) == 1 and pair(u, u) == 0
    S = add(scaled(slope, u), scaled(2 // d, v))
    E = add(scaled(0, u), *e)
    b1 = sub(S, E)
    b2 = sub(S, scaled(n * d // 2, u))
    a = scaled(-1, add(b1, b2, scaled(d, u)))
    assert pair(S, S) == n
    assert pair(a, a) == 8 - N
    for k, b in ((k1, b1), (k2, b2)):
        assert pair(b, b) == k - 12
        assert pair(a, b) == 10 - k
    assert not pair(b1, b2)
    for x in (u, v, *e):
        assert (pair(a, x) - pair(x, x)) % 2 == 0
    for x in e:
        assert (pair(x, b1), pair(x, b2), pair(x, a), pair(x, u)) == (1, 0, -1, 0)
    double = scaled(-1, add(a, b1, b2))
    assert gcd(*double) == d
    assert pair(double, double) == 0
    assert (pair(double, b1), pair(double, b2), pair(double, a)) == (2, 2, -4)
    if d == 1:
        assert gcd(*add(u, scaled(-2, e[0] if N else v))) == 1
        return True
    f = u
    left = S
    blown = list(e)
    # Retain both gauge vectors under moving each successive exceptional
    # direction across the interval. A permutation handles every subset.
    for l in range(N + 1):
        assert pair(left, left) == n - l
        assert pair(f, left) == 1
        assert sub(left, add(scaled(0, f), *blown[l:])) == b1
        assert sub(sub(left, scaled(n - l, f)), add(scaled(0, f), *blown[:l])) == b2
        if l < N:
            left = sub(left, blown[l])
            blown[l] = sub(f, blown[l])
            assert pair(left, blown[l]) == 0 and pair(blown[l], blown[l]) == -1
    intervals = [scaled(0, f), *e, f]
    segments = [sub(y, x) for x, y in pairwise(intervals)]
    assert add(*segments) == f
    for i, x in enumerate(segments):
        ends = int(i == 0) + int(i == N)
        assert (pair(x, b1), pair(x, b2), pair(x, a)) == (
            int(i == 0),
            int(i == N),
            -ends,
        )
        for j, y in enumerate(segments):
            expect = ends - 2 if i == j else int(abs(i - j) == 1)
            assert pair(x, y) == expect
    assert (3 * pair(f, f) - 9 * pair(f, a) + 2, 3 * pair(f, f) - 3 * pair(f, a)) == (
        20,
        6,
    )
    return True


def extensions():
    # Independently enumerate the residue conditions in a hyperbolic plane.
    # Shift the partner v by u to reduce v^2 to 0 or 1.
    branches = Counter()
    for n, d, r in product(range(-12, 13), (1, 2), (0, 1)):
        slope, rem = divmod(n - (2 // d) ** 2 * r, 2 * (2 // d))
        if rem or n * d % 2:
            continue
        # a'=-2S+(n/2-1)d*u, with v^2=r.
        h = -2 * slope + n * d // 2 - d
        y = -2 * (2 // d)
        if y % 2 or (h + y * r - r) % 2:
            continue
        branches[n, d] += 1
    for n in range(-12, 13):
        assert branches[n, 2] == 1
        assert branches[n, 1] == int(n % 4 == 0)
    print(
        "rank-two complements -12..12",
        sum(branches.values()),
        "second branch exactly 4|n",
    )


def check():
    extensions()
    sectors = Counter()
    choices = [0, *range(4, 25)]
    for i, j in product(choices, repeat=2):
        if i + j > 24:
            continue
        assert test(i, j, 2)
        sectors["interval"] += 1
        sectors["elementary changes"] += 24 - i - j
        if test(i, j, 1):
            sectors["half-integral interval"] += 1
    print("ordered charges", dict(sectors))
    assert sectors["interval"] == 196 and sectors["half-integral interval"] == 73
    print("segment Gram, endpoint levels and heterotic cL cR", 20, 6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
