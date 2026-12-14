"""Closed Gaussian identity, orientation and current shares for the fifth-order chamber."""

from flint import fmpz_mpoly_ctx, fmpz_mat, fmpq_mat
from fractions import Fraction as R
from math import prod
from collections import Counter
import json

from itertools import combinations

Q = fmpz_mpoly_ctx.get(list("abcdexy"))
a, b, c, d, e, x, y = Q.gens()
G = [[a + b, b, 0, 0], [b, b + x + c, c, 0], [0, c, c + y + d, d], [0, 0, d, d + e]]
W = [
    [({1 << (i + j): Q.constant(1)} if abs(i - j) <= 1 else {}) for j in range(4)]
    for i in range(4)
]


def det(M):
    if not M:
        return Q.constant(1)
    return sum(
        (-1) ** i * x * det([r[:i] + r[i + 1 :] for r in M[1:]])
        for i, x in enumerate(M[0])
        if x
    )


def adj(G, i, j):
    return (-1) ** (i + j) * det([r[:i] + r[i + 1 :] for r in G[:j] + G[j + 1 :]])


def plus(*lst):
    out = {}
    for D in lst:
        for m, x in D.items():
            out[m] = out.get(m, 0) + x
    return {m: x for m, x in out.items() if x}


def wedge(F, G):
    w = {}
    for m, x in F.items():
        for n, y in G.items():
            if m & n:
                continue
            s = (-1) ** sum(
                (m >> (i + 1)).bit_count() for i in range(7) if (n >> i) & 1
            )
            w[m + n] = w.get(m + n, 0) + s * x * y
    return {m: x for m, x in w.items() if x}


def mul(f, X):
    return {m: f * x for m, x in X.items() if x and f}


T = det(G)


def triple(i):
    r = [j for j in range(4) if i != j]
    H = [[G[j][k] for k in r] for j in r]
    v = [plus(*(mul(adj(G, k, i), W[j][k]) for k in range(4))) for j in r]

    def cov(u, w):
        return plus(
            *(
                mul(adj(H, s, t), wedge(W[r[u]][r[s]], W[r[t]][r[w]]))
                for s in range(3)
                for t in range(3)
            )
        )

    return plus(
        wedge(v[0], wedge(v[1], v[2])),
        mul(T, plus(*(wedge(v[j], cov((j + 1) % 3, (j + 2) % 3)) for j in range(3)))),
    )


def exterior_identity():
    p, q = triple(0), triple(3)
    coeffs = wedge(p, q)
    D = (b + x + c) * (c + y + d) - c * c
    common = 4 * b * c * d * D * T**3
    for i, v in enumerate([a + b, b, b + c + x, c, c + d + y, d, d + e]):
        assert coeffs[(1 << 7) - 1 - (1 << i)] == (-1) ** i * v * common
    return dict(
        triple_monomials=[sum(map(len, r.values())) for r in (p, q)],
        six_form_terms=sum(map(len, coeffs.values())),
    )


edges = [
    (6, 0),
    (7, 1),
    (8, 2),
    (9, 3),
    (4, 0),
    (0, 1),
    (1, 5),
    (5, 3),
    (3, 2),
    (2, 4),
    (4, 5),
]
K = fmpz_mat(
    [
        [1, -1, 0, 0, 0, 1, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 1, 1, 0, 0, 0, -1],
        [0, 0, 0, 0, 0, 0, 0, -1, -1, -1, -1],
        [0, 0, 1, -1, 0, 0, 0, 0, -1, 0, 0],
    ]
)
path = [1, 0, -1, 0, -1, 0, 0, 0, 0, -1, 0]
C = fmpz_mat(K.tolist() + [path])


def raw_sign():
    flags = [
        i
        for p in list(range(6, 10)) + list(range(6))
        for i, v in enumerate(sum(edges, ()))
        if p == v
    ]
    inversions = sum(x > y for i, x in enumerate(flags) for y in flags[i + 1 :])
    assert inversions == 42
    P = fmpz_mat([[int(u == j) - int(v == j) for j in range(10)] for u, v in edges])
    assert (C * P).tolist() == [
        [0] * 6 + [1, -1, 0, 0],
        [0] * 10,
        [0] * 10,
        [0] * 6 + [0, 0, 1, -1],
        [0] * 6 + [1, 0, -1, 0],
    ]
    block = [
        [int(k == j // 2) * int(row[j + 6]) for j in range(4)]
        + [int(k == j) * int(row[v]) for v in range(6) for j in range(3)]
        for row in P.tolist()
        for k in range(3)
    ]

    def columns(labels):
        return fmpz_mat([[row[i] for i in labels] for row in P.tolist()])

    def gaussian(k):
        H = columns([i for i in range(6)] + [k, k + 1])
        Q = H.transpose() * H
        cov = Q.inv()
        J = H * cov
        A = J * H.transpose()
        y = [J[i, 6] - J[i, 7] for i in range(11)]
        sigma = cov[6, 6] + cov[7, 7] - 2 * cov[6, 7]

        def f(i, j, k):
            return (
                sigma * (A[i, j] * y[k] + A[i, k] * y[j] + A[j, k] * y[i])
                - y[i] * y[j] * y[k]
            )

        return (
            {s: f(*s) for s in combinations(range(11), 3)},
            int(Q.det()),
            int(Q.det() * sigma),
        )

    X, ua, t = gaussian(6)
    Y, ub, t2 = gaussian(8)
    H = columns(list(range(6)))
    Q = H.transpose() * H
    boundary = fmpz_mat([[int(i < 2)] for i in range(11)])
    Z = fmpq_mat(boundary) - H * Q.inv() * H.transpose() * boundary
    assert (ua, ub, t, t2, int(Q.det())) == (41, 41, 112, 112, 224)
    signs = Counter()
    total = 0
    for I in X:
        for J in combinations([i for i in range(11) if i not in I], 3):
            L = tuple(i for i in range(11) if i not in I + J)
            omit = [3 * i + j for j, S in enumerate([I, J, L]) for i in S]
            sign = (-1) ** ((55 + sum(omit)) % 2) * int(
                fmpz_mat([r for k, r in enumerate(block) if k not in omit]).det()
            )
            signs[str(sign)] += 1
            if sign:
                total += sign * X[I] * Y[J] * prod(Z[i, 0] for i in L)
    assert str(total) == "-5268480/4750104241"
    return dict(flag_inversions=inversions, incidence=signs, bare_sign=str(total))


def shares(t):
    gram = C * fmpz_mat(
        [[int(v) * k for v in row] for row, k in zip(C.transpose().tolist(), t)]
    )
    current = (C.transpose() * gram.inv()).tolist()
    original = [R(str(row[4])) / R(str(gram.inv()[4, 4])) for row in current]
    assert sum(original[:2]) == 1 and sum(original[2:4]) == -1
    t = [R(q, t[10]) for q in t]
    a, b, d, e, x, y = t[0] + t[1], t[5], t[8], t[2] + t[3], t[4] + t[6], t[7] + t[9]
    A, B, X, Y = t[0] / a, t[2] / e, t[4] / x, t[9] / y
    u, v = b + x, d + y
    D = u * v + u + v
    alpha, beta = b * (x * (1 + v) + v) / D, d * (y * (1 + u) + u) / D
    R0, S = alpha / (a + alpha), beta / (e + beta)
    p, q = 1 / (1 + u + u / v), 1 / (1 + v + v / u)
    r, s = b * v / (u * (x * (1 + v) + v)), d * u / (v * (y * (1 + u) + u))
    P, Q1 = p + (1 - p) * r, q + (1 - q) * s
    h, k = original[1], -original[3]
    assert h == (1 - R0) * A + R0 * (1 - p) * (1 - r) * X + R0 * P / Q1 * (
        q * (1 - s) * Y + s * k
    )
    assert k == (1 - S) * B + S * (1 - q) * (1 - s) * Y + S * Q1 / P * (
        p * (1 - r) * X + r * h
    )
    assert p + q < 1 and min(h, k, 1 - h, 1 - k) > 0


if __name__ == "__main__":
    for j in range(1, 98):
        shares([1 + ((j + i * i + 3 * i) ** 3 + 37 * i * j) % 97 for i in range(11)])
    print(
        json.dumps(
            dict(raw=raw_sign(), exterior=exterior_identity(), share_tests=97),
            indent=2,
            sort_keys=True,
        )
    )
