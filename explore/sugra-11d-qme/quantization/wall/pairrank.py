"""Multiplicity calculation and independent checks for pairrank.cpp.

With no arguments, emit all nonempty cases to the rank computation.
With one argument, check the complete rank output and print a short receipt.
"""

import sys
from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path

cache = lru_cache(None)


@cache
def partitions(n, bound=None):
    if n == 0:
        return ((),)
    if bound is None:
        bound = n
    return tuple(
        (i,) + x for i in range(min(n, bound), 0, -1) for x in partitions(n - i, i)
    )


def det(a):
    rows = [list(x) for x in a]
    val = 1
    div = 1
    if not a:
        return 1
    for i in range(len(rows) - 1):
        k = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if k is None:
            return 0
        if i != k:
            rows[i], rows[k] = rows[k], rows[i]
            val = -val
        for row in rows[i + 1 :]:
            for j in range(i + 1, len(rows)):
                row[j] = (row[j] * rows[i][i] - row[i] * rows[i][j]) // div
        div = rows[i][i]
    return val * rows[-1][-1]


@cache
def centralizer(cycles):
    return prod(factorial(m) * k**m for k, m in Counter(cycles).items())


@lru_cache(None)
def hor(shape, t):
    d = Counter()
    for x in product(*(range(i - j + 1) for i, j in zip(shape, shape[1:] + (0,)))):
        if sum(x) > t:
            continue
        d[tuple(i + j for i, j in zip(shape + (0,), (t - sum(x),) + x) if i + j)] += 1
    return d


def one(shape):
    d = Counter()
    for i in range(min(5, len(shape) + 1)):
        if i and shape[i - 1] == (shape[i] if i < len(shape) else 0):
            continue
        v = list(shape + (0,) * (i == len(shape)))
        v[i] += 1
        d[tuple(v)] += 1
    return d


@lru_cache(None)
def hook(shape, t):
    return sum((one(a) for a in hor(shape, t + 1)), Counter()) - hor(shape, t + 2)


def shapes():
    """Pieri upper bound on constant tensor types before the Lie differential."""
    s = Counter()
    for r in range(24):
        mr = hook((7, 7), r)
        for q in range(r, 24 - r):
            for m in mr:
                for shape in hook(m, q):
                    if len(shape) > 5:
                        continue
                    lam = tuple(
                        9 - i for i in reversed(shape + (0,) * (5 - len(shape)))
                    )
                    positive_rows = sum(i > 0 for i in lam)
                    neg = -sum(i for i in lam if i < 0)
                    if min(lam) > 0 or neg > 4 or positive_rows > 4:
                        continue
                    s[lam] += 1
    return s


def highest_times(s, e):
    # multiply by power sum of degree e
    for i in range(5):
        p = list(s)
        p[i] += e
        if len(set(p)) != 5:
            continue
        sg = 1 - 2 * (sum(a < b for j, a in enumerate(p) for b in p[j + 1 :]) % 2)
        yield tuple(sorted(p, reverse=True)), sg


def shifts(h):
    """Exterior character via permutations, retaining complete symmetric
    series for a subset of cycles and expanding only the finite factors.
    """
    all = {}
    for cyc in partitions(h):
        term = {
            (): Counter(
                {
                    tuple(range(4, -1, -1)): int(
                        (-1) ** (h - len(cyc)) * factorial(h) // centralizer(cyc)
                    )
                }
            )
        }
        for d in cyc:
            new = {}
            for D, r in term.items():
                u = new.setdefault(D + (d,), Counter())
                v = new.setdefault(D, Counter())
                for s, z in r.items():
                    if not z:
                        continue
                    u[s] -= z
                    v[s] += z
                    for t, a in highest_times(s, -d):
                        u[t] += z * a
                        v[t] -= z * a
                        for y, b in highest_times(t, d):
                            v[y] -= z * a * b
            term = new
        for D, r in term.items():
            all.setdefault(D, Counter()).update(r)
    return {D: {k: v for k, v in r.items() if v} for D, r in all.items()}


@lru_cache(None)
def vals(D):
    c = [1] + [0] * 32
    for d in D:
        for i in range(d, 33):
            c[i] += c[i - d]
    return c


@lru_cache(None)
def kernel(rows, src, D):
    """Coefficient after multiplication by the Weyl denominator."""
    a = vals(D)
    if any(x < y for x, y in zip(rows, src)):
        return 0
    M = [[a[r - s] if r >= s else 0 for s in src] for r in rows]
    return det(M)


def size(lam, ss, h):
    w = tuple(j + 4 - i for i, j in enumerate(lam))
    t = sum(z * kernel(w, src, D) for D, f in ss.items() if D for src, z in f.items())
    assert t % factorial(h) == 0 and t >= 0
    return t // factorial(h)


def main():
    s = shapes()
    ss = shifts(4)
    tasks = {}
    for lam in sorted(s):
        pos = tuple(i for i in lam if i > 0)
        neg = tuple(-i for i in reversed(lam) if i < 0)
        assert len(neg) <= 2 and sum(lam) >= 4 and pos[0] >= 7
        k = pos + (0,) * (4 - len(pos)) + neg + (0,) * (2 - len(neg))
        value = size(lam, ss, 4)
        if value:
            tasks[k] = value
    if len(sys.argv) == 1:
        for k, v in tasks.items():
            print(*k, v)
        return
    assert len(sys.argv) == 2
    summary = {}
    for line in Path(sys.argv[1]).read_text().splitlines():
        values = tuple(map(int, line.split()))
        assert len(values) == 10
        k = values[:6]
        d, a, b, z = values[6:]
        assert d == tasks.pop(k) and a >= 0 and b >= 0 and d == a + b and not z
        grade = sum(k[:4]) - sum(k[4:])
        row = summary.setdefault(grade, [0] * 4)
        for i, v in enumerate((1, d, a, b)):
            row[i] += v
    assert not tasks
    print("candidate weights", len(s))
    print("weight sectors C4 rank3 rank4")
    for g, row in sorted(summary.items()):
        print(g, *row)
    print("total", *map(sum, zip(*summary.values())))


if __name__ == "__main__":
    main()
