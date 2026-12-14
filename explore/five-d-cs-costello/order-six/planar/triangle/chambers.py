"""Signed static moments from all Fourier characters through degree seven."""

from itertools import product, combinations
from math import factorial, prod
from fractions import Fraction as F
from pathlib import Path
import json
from hashlib import sha256
from flint import fmpq as Q, fmpq_mat as Matrix
from static import involutions
from support import sample
from tri import orientation, diags, tri


def pi(n):
    return 4 * sum(F((-1) ** i, (2 * i + 1) * u ** (2 * i + 1)) for i in range(n) for u in (2, 3))


def parity(n):
    return (-1) ** (n * (n + 1) // 2)


def coefficients(signs):
    n = len(signs)
    return [
        parity(n) * parity(r) * sum(prod(t) for t in combinations(signs, n - r)) if r <= n else 0
        for r in range(0, 8, 2)
    ]


def diagonal(entries):
    return Matrix([[v * int(i == j) for j in range(len(entries))] for i, v in enumerate(entries)])


def oriented(t, values):
    """Signed numerator on an affine slice with the last edge fixed."""
    edges = diags(t)
    n = len(edges) // 3
    assert n == 6
    b = Matrix([[1]] * n)
    C = Matrix([[int(i == l) - int(j == l) for l in range(3, n + 3)] for i, j in edges])
    X = Matrix([[int(i == l) - int(j == l) for l in (1, 2)] for i, j in edges])
    M = C.transpose() * diagonal(values) * C
    I = M.inv()
    W = X - C * I * C.transpose() * diagonal(values) * X
    H = Matrix(
        [
            x[:-1]
            for i in range(2)
            for x in (C.transpose() * diagonal([w[i] for w in W.tolist()])).tolist()
        ]
    )
    R, r = H.rref()
    assert r == 2 * n
    pivots = [next(i for i, v in enumerate(x) if v) for x in R.tolist()]
    K = Matrix(
        [
            [int(i == j) - (R[pivots.index(i), j] if i in pivots else 0) for i in range(3 * n - 1)]
            for j in range(3 * n - 1)
            if j not in pivots
        ]
    )
    assert (H * K.transpose()).rank() == 0
    J = -orientation(t) * Matrix(K.tolist() + H.tolist()).det()
    L = Matrix([[int(a == i) - int(i == 0) for i in range(n)] for a in range(1, n)])
    s = 1 / (b.transpose() * I * b)[0, 0]
    D = [L * C.transpose() * diagonal(x + [0]) * C for x in K.tolist()]
    A = [x * I * b for x in D]
    Z = [[x * I * y.transpose() for y in D] for x in D]
    plan, columns, signs = involutions(n - 1)
    result = Q(0)
    for single, pairs, sigma in plan:
        r = len(single)
        q = 2 ** ((r + 1) // 2) * factorial((r - 1) // 2) * s ** ((r + 1) // 2)
        for p, o in zip(columns.T.tolist(), signs):
            d = Q(sigma * int(o))
            for k, a in enumerate(single):
                d *= A[p[k]][a, 0]
            for k, (i, j) in enumerate(pairs):
                z = r + 2 * k
                d *= Z[p[z]][p[z + 1]][i, j]
            result += d * q
    return J * result


def reversal():
    t = tri(6)[539]
    rows = []
    for seed in range(2):
        times = sample(6, 539, seed).tolist()
        v = oriented(t, times)
        sign = 1 if v > 0 else -1
        assert sign * v > 0 and sign == 2 * seed - 1
        rows.append(dict(times=times, sign=sign, sha256=sha256(str(v).encode()).hexdigest()))
    return dict(disk=539, samples=rows)


def run():
    data = json.loads((Path(__file__).resolve().parent / "low.json").read_bytes())
    A4, B4 = map(F, data["A4"])
    values = [[1, 0, 0], [8 * F(data["A2"]), 0, 0], [384 * A4, 384 * B4, 0], [0, 0, 1]]

    def apply(signs):
        return tuple(
            sum(x * y for x, y in zip(column, coefficients(signs))) for column in zip(*values)
        )

    rows = {}
    for n in range(8):
        vals = [coefficients(s) for s in product((-1, 1), repeat=n)]
        assert [sum(x) for x in zip(*vals)] == [2**n * int(2 * i == n) for i in range(4)]
        for s in product((-1, 1), repeat=n):
            for i in range(n):
                t = s[:i] + s[i + 1 :]
                a, b = coefficients((1,) + t), coefficients((-1,) + t)
                assert [x - y for x, y in zip(a, b)] == [
                    2 * (-1) ** n * x for x in coefficients(t)
                ]
        rows[n] = [list(map(str, apply((1,) * (n - i) + (-1,) * i))) for i in range(n + 1)]
    a, b, c = apply((1,) * 6)
    d = 2**6 * factorial(6)
    assert (a / d, b / d, c) == (-F("1/46080") + F(data["A2"]) / 384 - A4 / 8, -B4 / 8, 1)
    assert F(5) < -a - b * pi(21) ** 2 < -a - b * pi(20) ** 2 < F(6)
    return dict(
        order="row n, column number of negative signs, vector in 1, pi^2, mean C_6",
        moments=rows,
        sign_reversal=reversal(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
