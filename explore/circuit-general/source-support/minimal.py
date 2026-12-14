"""Minimal integrated words and the complete tensor on the long paths."""

from itertools import combinations, permutations, product
from math import comb, factorial, prod
from hashlib import sha256
import json
from flint import fmpq as Q, fmpq_mat as Matrix
from verify import solve


def sign(n, h):
    return (-1) ** (comb(n, 2) * comb(h, 2))


def simplex(h, n, slots):
    return Q(
        factorial(h - 1) * prod(factorial(slots.count(j)) for j in range(n)),
        factorial(h - 1 + n + len(slots)),
    )


def assignments(n, h):
    for f in product(range(n), repeat=n):
        if all(i != j for i, j in enumerate(f)):
            yield f, Q(
                sign(n, h) * 2 ** (n * n),
                prod(factorial(h - 1 + 2 * f.count(j)) for j in range(n)),
            )


def direct(n, h):
    return sum(weight for f, weight in assignments(n, h)) * Q(
        factorial(h + n - 1), factorial(h + 2 * n - 1)
    )


def faster(n, h):
    # Count functions of specified occupancy avoiding all fixed points.
    # State variables are the number of slots filled and fixed points required.
    dp = {(0, 0): Q(1)}
    for j in range(n):
        nex = {}
        for (s, t), v in dp.items():
            for d in range(n - s + 1):
                for required in range(min(d, 1) + 1):
                    key = (s + d, t + required)
                    nex[key] = nex.get(key, Q(0)) + v / (
                        factorial(d - required) * factorial(h - 1 + 2 * d)
                    )
        dp = nex
    value = sum((-1) ** t * factorial(n - t) * v for (s, t), v in dp.items() if s == n)
    return value * Q(
        sign(n, h) * 2 ** (n * n) * factorial(h + n - 1), factorial(h + 2 * n - 1)
    )


def selected(b, f, h):
    """Integrate the ordered product over the reciprocal path totals."""
    n = len(f)
    equal = [i for i, j in enumerate(f) if b[i] == j]
    return sum(
        (-1) ** r * simplex(h, n, [v for i, v in enumerate(b) if i not in S])
        for r in range(len(equal) + 1)
        for S in combinations(equal, r)
    )


def tensor(n, h):
    base = {}
    for b in product(range(n), repeat=n):
        base[b] = sum(w * selected(b, f, h) for f, w in assignments(n, h))
    rows = [
        [base[tuple(b[i] for i in p)] for p in permutations(range(n))] for b in base
    ]
    a = Matrix(rows)
    assert a.rank() == factorial(n)
    return dict(
        n=n,
        h=h,
        rows=len(rows),
        rank=a.rank(),
        sha256=sha256(
            json.dumps(
                [[str(v) for v in r] for r in rows], separators=(",", ":")
            ).encode()
        ).hexdigest(),
        first_column=[str(v) for v in base.values()] if n <= 3 else None,
    )


def build(n, h):
    assert n >= 2 and h >= 2 * (n - 1)
    ground = 1 + n * (h - 1)
    edges = [(0, ground)]
    route = [[0] * h]
    for j in range(n):
        path = [0] + list(range(1 + j * (h - 1), 1 + (j + 1) * (h - 1))) + [ground]
        edges.extend(zip(path, path[1:]))
        groups = [[i, i] for i in range(n) if i != j] + [
            [None] for _ in range(h - 2 * (n - 1))
        ]
        rows = []
        for q, group in enumerate(groups):
            for k, i in enumerate(group):
                a = [0] * h
                if i is not None:
                    a[i] = (-1) ** k
                if q < h - n:
                    a[n + q] = 1
                rows.append(a)

        def det():
            return Matrix(
                [[u - v for u, v in zip(a, rows[-1])] for a in rows[:-1]]
                + [[int(i == j) for i in range(h)]]
            ).det()

        if det() < 0:
            rows[0], rows[1] = rows[1], rows[0]
        assert det() == 2 ** (n - 1)
        route.extend(rows)
    return edges, route


def compare(n, h):
    edges, F = build(n, h)
    times = [Q(1)] + [Q(i * i + 2 * i + 3) for i in range(n * h)]
    d, U, Y = solve(edges, times, F)
    R = [sum(times[1 + i * h : 1 + (i + 1) * h]) for i in range(n)]
    u0 = 1 / (1 + sum(1 / x for x in R))
    assert U == prod(R) / u0
    X = [
        sum(times[e] * F[e][j] / R[(e - 1) // h] for e in range(1, len(edges)))
        for j in range(h)
    ]
    assert all(Y[0, j] == u0 * X[j] for j in range(h))
    jac = prod(x ** (h + 1) for x in R) / u0 ** (n + 1)
    assert d * jac == sign(n, h) * 2 ** (n * (n - 1)) * u0 ** (h - 1) * prod(X[:n])
    return dict(n=n, h=h, signed=str(d), U=str(U), zero=d == 0)


def main():
    values = []
    for n in range(2, 13):
        for h in [2 * n - 2, 2 * n - 1, 2 * n]:
            v = faster(n, h)
            assert v * sign(n, h) > 0
            if n <= 6:
                assert v == direct(n, h)
            values.append(dict(n=n, h=h, direct=str(v)))
    return dict(
        values=values,
        charts=[
            compare(n, h) for n in range(2, 7) for h in range(2 * n - 2, 2 * n + 1)
        ],
        tensors=[tensor(n, 2 * n - 2) for n in range(2, 5)],
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
