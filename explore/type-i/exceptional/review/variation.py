"""Exact integer checks with repeated scalar momenta and no modular reduction."""

from collections import Counter
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from random import Random

from sympy import Matrix

rng = Random(7213965)


def p():
    return tuple(rng.randint(-2, 2) for _ in range(5))


def plus(*args):
    return tuple(map(sum, zip(*args)))


def close(*args):
    return tuple(-x for x in plus(*args))


@cache
def det(*rows):
    # Fraction-free elimination for each five-row volume.
    a = [list(r) for r in rows]
    sign, previous = 1, 1
    for j in range(4):
        if not a[j][j]:
            row = next((k for k in range(j + 1, 5) if a[k][j]), None)
            if row is None:
                return 0
            sign = -sign
            a[j], a[row] = a[row], a[j]
        pivot = a[j][j]
        for k in range(j + 1, 5):
            for i in range(j + 1, 5):
                value = a[k][i] * pivot - a[k][j] * a[j][i]
                assert value % previous == 0
                a[k][i] = value // previous
        previous = pivot
    return sign * a[4][4]


@cache
def two(x, y, z):
    return det(*x, *y, plus(*z))


@cache
def one(x, y, z, w):
    return det(*x, plus(*y), plus(*z), plus(*w))


def values(x):
    a, b, c, d, e, f = x
    s = two(a, b, c)
    t = s * two(c, d, a)
    u = one(e, b, c, f) * one(f, a, b, d)
    return (
        t * one(e, c, d, f) * one(f, a, c, d),
        t * one(e, a, b, d) * one(f, b, c, e),
        u * two(a, b, e) * two(c, d, f),
        u * two(a, b, f) * two(c, d, b),
        s * one(c, a, b, d) * one(d, a, b, c) * two(e, f, b),
    )


def fresh():
    for f in (one, two, det):
        f.cache_clear()


def variations(signature):
    U, V = [tuple(j for m in signature for j in [p()] * m) for _ in range(2)]
    q = close(*U, *V)
    x = (0, -q[4], 0, 0, q[1])
    assert sum(t * y for t, y in zip(x, q)) == 0
    # For each chosen momentum the two choices of label cancel
    # the lost factorial from breaking that pair of identical waves.
    assert sorted(Counter(U).values()) == sorted(Counter(V).values()) == list(signature)
    out = [0] * 5
    for u, v in [(U, V), (V, U)]:
        for r in Counter(u):
            a = list(u)
            a[a.index(r)] = plus(r, q)
            assert plus(*a, *v) == (0,) * 5
            assert plus(r, q) not in u
            s = (
                sum(y * t for t, y in zip(r, x))
                * prod(factorial(j) for j in signature) ** 2
            )
            if not s:
                continue
            for i, j in product(
                sorted(set(permutations(a))), sorted(set(permutations(v)))
            ):
                for h, y in enumerate(values(tuple(zip(i, j)))):
                    out[h] += s * y
            fresh()
    assert out[4] == 0
    return out


def independent():
    u = [p() for _ in range(6)]
    v = [p() for _ in range(6)]
    u[-1] = close(*u[:-1], *v)
    out = list(map(sum, zip(*(values(x) for x in permutations(zip(u, v))))))
    fresh()
    return out


rows = []
for sig in [(2, 2, 2)] * 4:
    row = variations(sig)
    rows.append(row)
    assert Matrix(rows).rank() == len(rows)
    print(sig, row, Matrix(rows).rank(), flush=True)
rows.append(independent())
print("last row", rows[-1])
assert Matrix(rows).det() != 0
print("full determinant", int(Matrix(rows).det()))
