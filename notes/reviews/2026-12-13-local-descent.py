"""Uncontracted four-by-four determinants for general two-variable frame responses."""

from flint import fmpq as Q, fmpq_mat as Mat
from functools import lru_cache
from itertools import product
from math import comb
from hashlib import sha256
import json

powers = [(i, j) for i in range(4) for j in range(4 - i)]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def chart(x, y, X, Y):
    # Diagonal scalar pairs (x,y),(X,Y).
    assert x != X
    I = Mat([[1, 0], [0, 1]])
    zero = Mat(2, 2)
    A = Mat([[x, 0], [0, X]])
    B = Mat([[0, 0], [1, 0]])
    C = Mat([[y, 1], [0, Y]])

    @lru_cache(maxsize=None)
    def sym(i, j, t, z):
        if i + j + t == 0:
            return I
        P = zero
        if i:
            P = P + i * A * sym(i - 1, j, t, z)
        if j:
            P = P + j * (C if z else C.transpose()) * sym(i, j - 1, t, z)
        if t:
            P = P + t * (B if z else B.transpose()) * sym(i, j, t - 1, z)
        return P / (i + j + t)

    def block(H, K):
        return [a + b for a, b in zip(H.tolist(), K.tolist())]

    def series(g, p, R, z):
        M = block(I, sym(*g, 0, z)) + block(sym(*p, 0, z), I + sym(*add(g, p), 0, z))
        dM = block(sym(*R, 1, z), sym(*add(g, R), 1, z))
        return sum(
            Mat(M[: i + 2] + [row] + M[i + 3 :]).det() for i, row in enumerate(dM)
        )

    @lru_cache(maxsize=None)
    def avg(a):
        i, j = a
        return sum(
            Q(
                comb(i, u)
                * comb(j, v)
                * x ** (i - u)
                * (X - x) ** u
                * y ** (j - v)
                * (Y - y) ** v,
                u + v + 1,
            )
            for u in range(i + 1)
            for v in range(j + 1)
        )

    def derivative(a):
        i, j = a
        return (i * avg((i - 1, j)) if i else 0, j * avg((i, j - 1)) if j else 0)

    def det(a, b):
        return a[0] * b[1] - a[1] * b[0]

    def expected(g, p, R):
        J = derivative(g)
        return -2 * (
            avg(R) * det(J, derivative(add(g, p)))
            - avg(add(g, R)) * det(J, derivative(p))
        )

    def test(g, p, R):
        # C12 B21 carries -2/(x-X) and C21 B12 the opposite sign.
        result = Q(-2, x - X) * (series(g, p, R, True) - series(g, p, R, False))
        assert result == expected(g, p, R), (result, expected(g, p, R), g, p, R)
        return result

    return test


def checks():
    totals = []
    H = sha256()
    for point in ((1, 2, -3, 5), (-1, -1, 2, 4), (1, 0, 0, 1)):
        f = chart(*point)
        values = [str(f(*a)) for a in product(powers, repeat=3)]
        H.update(json.dumps(values).encode())
        totals.append(sum(v != "0" for v in values))
    cases = [
        ((0, 0), (1, 1), 0),
        ((1, 1), (0, 0), 0),
        ((2, 0), (1, 0), 0),
        ((2, 0), (1, 1), 9),
        ((0, 1), (3, 0), 9),
        ((1, 1), (1, 1), 10),
        ((1, 2), (0, 1), 10),
    ]
    fns = [chart(1 + j, 1 + j * j, -1 - (2 * j) % 7, j % 5 - 2) for j in range(17)]
    results = []
    for g, p, r in cases:
        n = Mat([[f(g, p, R) for R in powers] for f in fns]).rank()
        assert n == r, (g, p, n)
        results.append([g, p, n])
    return dict(nonzero=totals, sha256=H.hexdigest(), ranks=results)


if __name__ == "__main__":
    print(json.dumps(checks(), indent=2))
