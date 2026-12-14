"""Evaluate physical current mismatches using the opposite Wick chart."""

from pathlib import Path
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, prod
import json
import sys
from flint import fmpz_mat as Mat

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "explore"
        / "twisted-holography-N4"
        / "annular-handle"
        / "perpendicular"
    ),
)
from unit_log import trees, interpolation


def predicted(b, c, q, d, h):
    # s colors, g(z)=z^q+h.
    s = len(b)
    m = s - 1

    def weight(i, j):
        x, y = b[i], b[j]
        return 2 * (Q(x ** (q + 1) - y ** (q + 1), (q + 1) * (x - y)) + h) / (x - y)

    W = sum(
        prod(weight(i, j) for i, j in zip(p, p[1:])) for p in permutations(range(s))
    )

    # In (1-cu-bv)^-1 each u counts C and each v counts B.
    def expand(x, y):
        table = {(0, 0): 1}
        for i in range(d - m + 1):
            for j in range(q + 1):
                if i + j:
                    table[i, j] = x * table.get((i - 1, j), 0) + y * table.get(
                        (i, j - 1), 0
                    )
        return table

    terms = {(0, 0): 1}
    for x, y in zip(c, b):
        old = terms
        terms = {}
        for (p, j), r in old.items():
            for (a, l), w in expand(x, y).items():
                if p + a <= d - m and j + l <= q:
                    k = p + a, j + l
                    terms[k] = terms.get(k, 0) + r * w
    return -W * (
        Q(terms.get((d - m, q), 0), comb(q + d, d)) + h * terms.get((d - m, 0), 0)
    )


def test(m, q, d, h):
    s = m + 1
    labels = range(s)
    b = [j * j + 1 for j in labels]
    c = [j * (j + 2) + 2 for j in labels]

    def diag(values):
        return Mat([[v if i == j else 0 for j in labels] for i, v in enumerate(values)])

    A0 = diag([1 - j for j in labels])
    B0 = diag(b)
    C = diag(c)
    I = diag([1] * s)
    Cd = C**d
    T = comb(q + d, d)

    def signed(arcs, t):
        A, B = Mat(A0), Mat(B0)
        for i, j in arcs:
            B[i, j] = A[j, i] = t
        powers = [I]
        for _ in range(q):
            powers.append(powers[-1] * B)
        H = (q + 1) * (3 * I + h * A)
        D = Mat(s, s)
        for l in range(q + 1):
            H += powers[l] * A * powers[q - l]
            D += powers[l] * Cd * powers[q - l]
        row = powers[:]
        for _ in range(d):
            row[0] = C * row[0]
            for j in range(1, q + 1):
                row[j] = C * row[j] + B * row[j - 1]
        D = T * D - (q + 1) * row[q]
        # H scaled by q+1, D scaled by (q+1)*T.
        val = 0
        for i in labels:
            M = Mat(H)
            for j in labels:
                M[i, j] = D[i, j]
            val += int(M.det())
        return val

    weights, den = interpolation(((q + 1) * s - 1) // 2, m)
    ans = 0
    count = 0
    for edges in trees(s):
        coeff = Q((-2) ** m, den * prod(c[i] - c[j] for i, j in edges))
        v = 0
        for signs in product((1, -1), repeat=m):
            arcs = [e if sign == 1 else e[::-1] for e, sign in zip(edges, signs)]
            for t, w in enumerate(weights):
                if w:
                    count += 1
                    v += prod(signs) * w * signed(arcs, t)
        ans += v * coeff
    ans /= T * (q + 1) ** s
    assert ans == predicted(b, c, q, d, h), (ans, predicted(b, c, q, d, h), m, q, d, h)
    return dict(m=m, q=q, d=d, h=h, samples=count, answer=str(ans))


if __name__ == "__main__":
    table = []
    for m in range(1, 5):
        for q, d, h in ((1, 2, 0), (1, 7, 0), (2, 4, 1), (3, 5, -2)):
            table.append(test(m, q, d, h))
    print(json.dumps(table, indent=2))
