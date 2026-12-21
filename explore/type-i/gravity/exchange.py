"""Independent six-field checks and a polarized canonical generator."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, prod
from random import Random

import sympy as sp


def slots(n):
    return tuple(range(n))


def orbits(k):
    orbit = {}
    for endpoints in product(*(tuple(j for j in slots(4) if j != i) for i in slots(k))):
        induced = []
        for x, y in product(permutations(slots(k)), permutations(tuple(range(k, 4)))):
            p = x + y
            induced.append(tuple(p[endpoints[x.index(i)]] for i in slots(k)))
        orbit.setdefault(min(induced), []).append(endpoints)
    return orbit


def monomial(A, w, order):
    return prod(A[order[i]][order[j]] for i, j in enumerate(w))


def canonical(A, x, y, i, j):
    # The momentum in the surviving two-form is minus all four free momenta.
    def row(r):
        return (-sum(A[r]), A[r][i] + A[r][j])

    a, b = row(x), row(y)
    return a[0] * b[0] - a[1] * b[1]


def probe():
    m = sp.eye(5)
    qe, qf, qx, be, bf = (list(m.row(j)) for j in range(5))
    qy = [-u - v - w for u, v, w in zip(qe, qf, qx)]
    X, Y = sp.Matrix(qe), sp.Matrix([1, 0, -1, 0, 0])
    assert X.dot(qx) == Y.dot(qy) == 0

    def generator(e, f, q):
        return sp.Matrix([*e, *f, q]).det() * (
            X.dot(e[0]) * Y.dot(e[0]) - X.dot(f[0]) * Y.dot(f[0])
        )

    e, f = (qe, be), (qf, bf)
    assert generator(e, f, qx) == -1
    assert generator(f, e, qx) == generator(e, f, qy) == 1
    print(
        "quartic generator",
        generator(e, f, qx),
        "under either swap",
        generator(f, e, qx),
    )


def canonical_columns():
    # Exhaust a multilinear basis by choosing one nonzero entry per row.
    pairs = tuple(combinations(range(4), 2))
    for k, expected in [
        (2, {(1, 0): 1, (1, 2): 1}),
        (4, {(1, 0, 0, 2): 1, (1, 0, 3, 2): 2}),
    ]:
        counts = Counter()
        for w in product(*(tuple(j for j in slots(4) if j != i) for i in slots(k))):
            A = [[int(j == t) for j in slots(4)] for t in w]
            value = 0
            for i, j in pairs if k == 4 else [(2, 3)]:
                x, y = (l for l in slots(4) if l not in (i, j))
                weight = A[i][j] * A[j][i] if k == 4 else 1
                value += weight * canonical(A, x, y, i, j)
            counts[w] = value
        actual = {}
        for rep, words in orbits(k).items():
            assert len({counts[w] for w in words}) == 1
            if counts[rep]:
                actual[rep] = counts[rep]
        assert actual == expected
        print("generator image", k, "vectors", actual)


def evaluate(A, k, orbits_by_k):
    # Each line sums actual pair shuffles, uneliminated.
    row = []
    for r in (0, 2, 4):
        for words in orbits_by_k[r].values():
            value = 0
            if r == k or r == k - 2:
                for i, j in combinations(range(k, 6) if r == k else range(k), 2):
                    weight = 1 if r == k else A[i][j] * A[j][i]
                    order = [l for l in slots(6) if l not in (i, j)]
                    value += weight * sum(monomial(A, w, order) for w in words)
            row.append(value)
    return row


def independent_rank():
    by_k = {r: orbits(r) for r in (0, 2, 4)}
    assert tuple(map(len, by_k.values())) == (1, 4, 6)
    rng = Random(220313)
    rows = []
    for k, rank in [(6, 5), (4, 9), (2, 10), (0, 10)]:
        for _ in range(12):
            A = []
            for i in range(k):
                row = [rng.randint(-3, 3) if j != i else 0 for j in slots(6)]
                row[(i + 1) % 6] -= sum(row)
                A.append(row)
            rows.append(evaluate(A, k, by_k))
        assert sp.Matrix(rows).rank() == rank
        print("cumulative test rank", k, rank)
    piv = sp.Matrix(rows).T.rref()[1]
    det = sp.Matrix(rows).extract(piv, [i for i in range(11) if i != 8]).det()
    assert det != 0
    print("independent ten-row determinant", det)


def detector():
    # Ordinary degree-six characteristic trace, evaluated only on the test.
    A = [
        [int(j == (i + 1) % 6) - int(j == (i + 2) % 6) for j in slots(6)]
        for i in slots(6)
    ]
    assert all(sum(row) == 0 for row in A)
    assert all(not (A[i][j] and A[j][i]) for i, j in combinations(slots(6), 2))
    cycle = 0
    for tail in permutations(range(1, 6)):
        order = (0, *tail)
        cycle += prod(A[i][j] for i, j in zip(order, order[1:] + order[:1]))
    assert cycle == 1
    x = sp.Symbol("x")
    log6 = (
        sp.log(x / (2 * sp.sinh(x / 2))).series(x, 0, 7).removeO().expand().coeff(x, 6)
    )
    raw = F(log6) * 6 * cycle
    closed = 4 * raw + F(cycle, factorial(5))
    assert raw / 2 == F(-1, 60480)
    assert closed == F(31, 3780)
    assert -2 * closed / raw == 496
    print(
        "unique cycle",
        cycle,
        "open",
        raw / 2,
        "closed",
        closed,
        "dimension",
        -2 * closed / raw,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    probe()
    canonical_columns()
    independent_rank()
    detector()
