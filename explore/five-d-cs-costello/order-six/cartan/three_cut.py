"""Factor the 3+3 disk on actual lengths using two separate three-loop forms."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import prod, factorial
import json, sys
import numpy as np
import sympy as sy
from flint import fmpz_mpoly_ctx
import disk_map as dm

R = fmpz_mpoly_ctx.get(tuple("x%d" % i for i in range(9)))
x = R.gens()


def parity(a):
    return (-1) ** sum(i > j for i, j in combinations(a, 2))


def frames(path):
    raw = dm.raw(path)[618]
    _, _, E, _, _, v, _ = raw
    inner = [(0, 7), (0, 8), (0, 9), (1, 6), (1, 8), (1, 9), (2, 6), (2, 7), (2, 9)]
    outer = [
        (3, 8),
        (11, 7),
        (12, 6),
        (3, 4),
        (3, 5),
        (4, 10),
        (10, 5),
        (4, 11),
        (5, 12),
    ]
    order = [E.index(e) for e in inner + outer]
    assert list(dm.soft.critical(E)) == [
        (3, sum(1 << i for i in (0, 1, 2, 6, 7, 8, 9)), 0)
    ]
    assert v[order[:9], :] == sy.Matrix([[0, 0]] * 6 + [[-1, -2], [1, 2], [0, 0]]) / 2
    T = dm.tri.tri(6)[1055]
    tab, G = dm.dual(T)
    w = list(dm.maps(G, raw[-1]))
    assert len(w) == 2 and dm.receipt("disk_map")["classes"]["618"]["disks"] == [1055]
    sides = []
    for y in w:
        z = dm.transport(T, tab, y, raw, 2)[order[:9], :]
        a = int(z[7, 0])
        assert z == sy.Matrix([[0, 0]] * 6 + [[-a, -1], [a, 1], [0, 0]])
        sides.append(a)
    assert sorted(sides) == [0, 1]
    C = sy.Matrix(
        [
            [0, 0, 0, -1, 0, 1, 1, 0, -1],
            [0, 1, -1, 0, -1, 1, 0, 0, 0],
            [-1, 0, 1, 0, 0, 0, 0, 1, -1],
        ]
    )
    f = sy.Matrix(
        [[0, 0], [0, 0], [0, 0], [1, 0], [-1, 0], [0, 0], [0, 1], [0, -1], [0, 0]]
    )
    B = sy.Matrix(
        [
            [1, 0, -1, 0, -1, 0, 0, 0, -1],
            [0, 1, -1, 0, 0, -1, -1, 1, -1],
            [0, 0, 0, -1, 1, -1, -1, 0, 0],
        ]
    )
    h = sy.Matrix(
        [[0, 0], [0, -1], [0, 1], [0, 0], [0, 0], [0, 0], [-1, 0], [0, 0], [-1, 0]]
    )
    lift = B[:, :2] * f.T
    A = C.row_join(sy.zeros(3, 9)).col_join(lift.row_join(B))
    I = sy.Matrix([[int(i == a) - int(i == b) for a, b in E] for i in range(12)])
    A = A[:, [order.index(k) for k in range(18)]]
    route = (f * h[:2, :]).col_join(h)[[order.index(k) for k in range(18)], :]
    assert (I * A.T).is_zero_matrix and I * route == -I * raw[4]
    assert I.col_join(A).det() == -parity(order) * (I * I.T).det()
    return order, C, f, B, h


def adj(G):
    return [
        [
            G[(j + 1) % 3][(i + 1) % 3] * G[(j + 2) % 3][(i + 2) % 3]
            - G[(j + 1) % 3][(i + 2) % 3] * G[(j + 2) % 3][(i + 1) % 3]
            for j in range(3)
        ]
        for i in range(3)
    ]


def vec(C, f):
    det = lambda ids: int(C[:, ids].det())
    G = [
        [sum(x[e] * int(C[i, e] * C[j, e]) for e in range(9)) for j in range(3)]
        for i in range(3)
    ]
    A = adj(G)
    U = sum(A[0][i] * G[i][0] for i in range(3))
    H = [
        [
            sum(A[i][j] * int(C[i, e] * C[j, g]) for i in range(3) for j in range(3))
            for g in range(9)
        ]
        for e in range(9)
    ]
    J = [
        [
            U * int(f[e, a]) - sum(H[e][g] * x[g] * int(f[g, a]) for g in range(9))
            for a in range(2)
        ]
        for e in range(9)
    ]
    knots = np.array(
        [
            [t.count(i) for i in range(9)]
            for t in combinations_with_replacement(range(9), 7)
        ],
        dtype="int64",
    )
    points = knots + 1
    points[:, 8] = 1

    def val(y):
        assert (
            sum(abs(int(c)) * 8 ** sum(map(int, r)) for r, c in y.to_dict().items())
            < 2**63
        )
        v = np.zeros(len(knots), dtype="int64")
        for r, c in y.to_dict().items():
            z = points
            v += int(c) * np.prod(
                z[:, [i for i, d in enumerate(r) for _ in range(d)]], axis=1
            )
        return v.astype(object)

    u = val(U)
    j = [[val(a) for a in pair] for pair in J]
    P = [0 for i in range(3)]
    for a, b in combinations(range(8), 2):
        v = [k for k in range(8) if k != a and k != b]
        d = [
            (-1) ** k * int(C[[h for h in range(3) if h != k], [a, b]].det())
            for k in range(3)
        ]
        if not any(d):
            continue
        Z = 0
        for w in combinations(v, 3):
            z = tuple(k for k in v if k not in w)
            c = det(w) * det(z) * parity(w + z)
            if c:
                Z += c * prod(j[i][0] for i in w) * prod(j[i][1] for i in z)
        yy = Z * val(H[a][b]) * (-parity([a, b] + v))
        for k in range(3):
            P[k] += d[k] * yy
    assert all(not any(p % u**4) for p in P)
    vals = np.array([p // u**4 for p in P], dtype=object).T
    ix = {tuple(z[:8]): k for k, z in enumerate(knots)}
    for i in range(8):
        for h in range(1, 8):
            ids = np.where(knots[:, i] >= h)[0]
            prior = [
                ix[tuple(z[:i]) + (z[i] - 1,) + tuple(z[i + 1 : 8])] for z in knots[ids]
            ]
            vals[ids] = vals[ids] - vals[prior]
    P = [R.constant(0) for k in range(3)]
    for w, coef in zip(knots, vals):
        if any(coef):
            n = prod(factorial(d) for d in w[:8])
            m = prod(
                x[i] - int(r) * x[8]
                for i, d in enumerate(w[:8])
                for r in range(1, d + 1)
            ) * x[8] ** int(w[8])
            for k, c in enumerate(coef):
                assert c % n == 0
                P[k] += m * int(c // n)
    q = 5
    while not any(y % U for y in P):
        P = [t // U for t in P]
        q -= 1
    return U, q, P, J


def forms(path):
    order, C, f, B, h = frames(path)
    U, q, P, J = vec(C, f)
    V, r, Q0, K = vec(B, h)
    assert q == r == 5
    I = [
        [sum(x[i] * J[i][a] * int(f[i, b]) for i in range(9)) for b in range(2)]
        for a in range(2)
    ]
    assert I[0][1] == I[1][0]
    arms = [I[0][0] - I[0][1], I[1][1] - I[0][1], I[0][1]]
    D = sum(P[k] * (x[7] * int(C[k, 7]) - x[6] * int(C[k, 6])) for k in range(3))
    num = K[0][0] * K[1][1] - K[1][0] * K[0][1]
    assert not num % V
    det = num // V
    sides = []
    for a in [0, 1]:
        w = (a * K[1][1] - K[1][0]) * Q0[0] + (K[0][0] - a * K[0][1]) * Q0[1]
        assert not w % (V * det)
        sides.append(-w // (V * det))
    assert len(sum(sides)) == 20
    return order, U, V, arms, D, det, sides


def val(y, r):
    return sum(
        int(c) * prod(v ** int(k) for v, k in zip(r, a)) for a, c in y.to_dict().items()
    )


def stats(y):
    pairs = sorted(([int(z) for z in w], int(q)) for w, q in y.to_dict().items())
    coeff = [c for w, c in pairs]
    (degree,) = {sum(w) for w, c in pairs}
    assert min(coeff) > 0
    return dict(
        degree=degree,
        terms=len(coeff),
        mass=sum(coeff),
        max=max(coeff),
        sha256=sha256(json.dumps(pairs).encode()).hexdigest(),
    )


def replay(path):
    order, U, V, arms, D, det, sides = forms(path)
    stats0 = {
        k: stats(y)
        for k, y in zip(
            ["U", "V", "A0", "A1", "A2", "D", "delta", "H0", "H1"],
            [U, V, *arms, D, det, *sides],
        )
    }
    assert max(tuple(det.degrees())[:3]) == 0
    assert all(max(sum(i[:3]) for i in y.to_dict()) <= 2 for y in sides)
    test = []
    for T in [
        [1] * 18,
        list(range(1, 19)),
        [1 + (e**2 + 17 * e + 5) % 7 for e in range(18)],
    ]:
        s = [T[i] for i in order[:9]]
        t = [T[i] for i in order[9:]]
        L = val(U, s)
        for i in range(3):
            t[i] += Q(val(arms[i], s), L)
        pieces = [-Q(val(D, s) * val(y, t) * L**2 * val(det, t) ** 3, 8) for y in sides]
        test.append(
            dict(
                lengths=T,
                metric=int(L * val(V, t)),
                sides=list(map(str, pieces)),
                average=str(sum(pieces) / 2),
            )
        )
    assert (
        Q(18 * 920160000**2, 4216**15) * Q(17, 15) ** 17 * Q(333, 106) ** 11
        > Q(3, 10**15) ** 2
    )
    return dict(order=order, polynomials=stats0, checks=test)


if __name__ == "__main__":
    print(json.dumps(replay(sys.argv[1]), indent=2))
