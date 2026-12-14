"""Exact ranks of rotated contact matrices and the common moment detector."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial
from flint import fmpz_mat as Z
import json


def triangle(D):
    # Integrate (1-u-v)^D directly on u,v >= 0, u+v <= 1.
    a = sum(
        Q(
            (-1) ** (r + s) * comb(D, r) * comb(D - r, s) * factorial(r) * factorial(s),
            factorial(r + s + 2),
        )
        for r in range(D + 1)
        for s in range(D + 1 - r)
    )
    assert (D + 1) * (D + 2) * a == 1
    return a


def spin():
    count = 0
    for D in range(2, 17, 2):
        k = -2 * (D + 1) * triangle(D)
        for p, q, r, s in (
            (1, 0, 0, 1),
            (0, 1, -1, 0),
            (1, 2, 3, 7),
            (-2, 5, 1, -3),
            (3, -5, -1, 2),
        ):
            assert p * s - q * r == 1
            # Two ordered odd placements in wedge(dA(P), d(y' B(Q))).
            assert (p * s - q * r) - (r * q - s * p) == 2
            for a, b, c, d in product(range(D + 1), repeat=4):
                if a + b + c + d != D:
                    continue
                x = a + c
                coeff = (
                    comb(D, x)
                    * p**x
                    * q ** (D - x)
                    * comb(x, a)
                    * comb(D - x, b)
                    * (-1) ** (a + b)
                )
                val = (
                    coeff
                    * factorial(a)
                    * factorial(b)
                    * factorial(c)
                    * factorial(d)
                    * k
                )
                assert val == Q(
                    -2 * factorial(D) * (-1) ** (a + b) * p**x * q ** (D - x), D + 2
                )
                count += 1
    return count


def labels(D):
    return [(i - j, j) for i in range(D + 1) for j in range(i + 1)]


def rank(H):
    return Z(H).rank()


def blocks():
    records = []
    for n in range(1, 7):
        D = 2 * n
        for k in range(1, n + 3):
            # Mixed lower orders have alternating signs in n-D/2.
            def entry(u, v):
                d = sum(u) + sum(v)
                if d % 2 or d > D or d == 0:
                    return 0
                return (-1) ** (n - d // 2) * sum(
                    j ** (u[1] + v[1]) for j in range(1, k + 1)
                )

            T = labels(D)
            mat = [[entry(u, v) for v in T] for u in T]
            r = rank(mat)
            s = rank(mat[1:])
            h = min(k, n + 1)
            assert r == h * (2 * n + 2 - h) and s == r - 1
            records.append((D, k, 6 * r + 2 * s))
    return records


def box():
    # Test the infinite detector on degree <=d and on complementary
    # jets multiplied by (x^2+y^2)^3, clearing denominators to integers.
    from math import lcm

    def entry(i, j):
        d = i + j
        if i % 2 or j % 2 or d <= 4:
            return Q(0)
        return Q(factorial(d), (d + 2) * (i + 1) * (j + 1))

    out = []
    for d in range(13):
        T = labels(d)
        H = [
            [
                sum(
                    comb(3, h) * entry(x + u + 2 * h, y + v + 6 - 2 * h)
                    for h in range(4)
                )
                for x, y in T
            ]
            for u, v in T
        ]
        c = lcm(*(w.denominator for row in H for w in row))
        P = Z([[int(w * c) for w in row] for row in H])
        assert P == P.transpose() and P.det() > 0
        out.append(P.nrows())
    return out


print(json.dumps(dict(spin=spin(), blocks=blocks(), box=box()), indent=1))
