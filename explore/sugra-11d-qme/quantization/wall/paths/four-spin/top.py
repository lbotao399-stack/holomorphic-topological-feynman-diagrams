"""Two-direction first jets in four-spinor order 27, determinant nine."""

from fractions import Fraction
from functools import cache


@cache
def columns(b, p):
    # Number of g pairs (one primitive pair for spin two), Y and D.
    return tuple(
        (k, p - 2 * k, 9 - p + k)
        for k in range(b // 2, 4 - b // 2)
        if min(p - 2 * k, 9 - p + k) >= 0
    )


def product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def cap(b, p, t):
    """Return the primal cap from p to p-t. Use its dual derivation."""
    src = columns(b, p)
    out = [[int(i == j) for j in range(len(src))] for i in range(len(src))]
    for r in range(p, p - t, -1):
        tgt = columns(b, r - 1)
        m = [
            [
                d * ((k + 1, d - 1, s) == z) + s * ((k, d + 1, s - 1) == z)
                for z in columns(b, r)
            ]
            for k, d, s in tgt
        ]
        if not out:
            return [[] for _ in columns(b, p - t)]
        out = product(m, out)
    return out


def relation(n, b, p):
    assert 2 * p <= n
    return cap(b, n + 1 - p, n + 1 - 2 * p)


def rank(rows):
    pivots = {}
    for r in rows:
        r = list(map(Fraction, r))
        for j in range(len(r)):
            if not r[j]:
                continue
            if j in pivots:
                r = [x - r[j] * y for x, y in zip(r, pivots[j])]
            else:
                pivots[j] = [x / r[j] for x in r]
                break
    return len(pivots)


def check(b, p):
    m = relation(16, b, p)
    source = len(m) - rank(m)
    tests = []
    for t in range(max(0, p - 7), min(2, p - b) + 1):
        a = relation(14, b, p - t)
        c = cap(b, p, t)
        assert len(a) == len(c) and all(len(x) == len(m) for x in c)
        assert rank([x + y for x, y in zip(a, product(c, m))]) == rank(a)
        tests.append((a, c, len(a[0]) if a else 0))
    rows = []
    before = 0
    after = sum(z for _, _, z in tests)
    for a, c, z in tests:
        after -= z
        rows.extend(y + [0] * before + x + [0] * after for x, y in zip(a, c))
        before += z
    detected = rank(rows) - sum(rank(a) for a, _, _ in tests)
    assert 0 <= detected <= source
    assert source - detected == int(b == 0 and p in (6, 7))
    print(b, p, len(m), rank(m), source, detected)


if __name__ == "__main__":
    assert __debug__
    print("spin p free relations quotient detected")
    for b in (0, 2):
        for p in range(b, 9):
            check(b, p)
