"""A Schur complement positivity certificate for disk 1009."""

from fan import dm, density, Mat, prod
from flint import fmpq_mat as Rat, fmpz_mpoly_ctx as Ctx
import json


def test(TD, t):
    path = [0, 4, 7, 5, 3, 6, 2, 8, 1]
    E = dm.tri.diags(TD)
    expected = (
        [(j, j + 1) for j in range(3)]
        + [(j, r) for j in range(4) for r in (4, 5)]
        + [(6, 7), (6, 5), (7, 3), (7, 5), (7, 8), (3, 8), (4, 8)]
    )
    assert sorted(tuple(sorted((path[a], path[b]))) for a, b in expected) == list(E)
    V = Mat([[int(x == j) - int(y == j) for x, y in E] for j in path])
    W = Mat([[t[x] * int(x == j) for x in range(18)] for j in range(18)])
    G = V * W * V.transpose()

    def sub(M, I, J):
        return Rat([[M[i, j] for j in J] for i in I])

    rim = (1, 2)
    TQ = (7, 3, 4, 5)
    P = (6, 0, 8)
    xx = prod(-G[i, i + 1] for i in range(3))
    N = sub(G, rim, rim)
    m = xx / N.det()
    M = sub(G, TQ, TQ) - sub(G, TQ, rim) * N.inv() * sub(G, rim, TQ)
    L = -sub(G, TQ, P) + sub(G, TQ, rim) * N.inv() * sub(G, rim, P)
    Delta = M.det()
    U = Delta * N.det()
    D = M.inv()
    pos = D * L
    X, Y, Z = pos.transpose().tolist()
    e = -M[0, 3]
    f = -M[1, 3]
    k = -M[2, 3]
    g = L[2, 2]
    assert min(e, f, g, k) > 0
    a = L[3, 0] / L[0, 0]
    c = -M[0, 1]
    b = (a * M[0, 0] + e) / c
    u = -M[1, 2]
    tE = (M[3, 3] + a * e + b * f) / k
    tB = (a * L[0, 2] + b * L[1, 2]) / g

    def dual(t):
        return Rat([[-a, -b, t, 1]]).transpose()

    w = dual(tB)
    W = dual(tE)
    n = M * w
    EE = (w.transpose() * M * W)[0, 0]
    Phi = (w.transpose() * n)[0, 0] - n[1, 0] * (w.transpose() * L)[0, 1] / m
    assert EE > 0 and Phi > 0
    B = (L[3, 1] + L[2, 1] * k / M[2, 2]) / (m + L[2, 1] * u / M[2, 2])
    v1 = Rat([[-a, -B, (k - B * u) / M[2, 2], 1]]).transpose()
    rr = M * v1
    F = (rr.transpose() * w)[0, 0]
    assert F > 0
    rho = L[0, 0] * c * g / Delta
    rho1 = L[0, 0] * c * k / Delta
    rho2 = L[0, 0] * (m * M[2, 2] + u * L[2, 1]) / Delta
    A = Rat([[-Y[3], 0, 0, Y[0]]]).transpose()
    B = Rat([[-Z[3], 0, 0, Z[0]]]).transpose()
    C1 = Rat([[X[1], -X[0], 0, 0]]).transpose()
    D1 = Rat([[0, -Z[3], 0, Z[1]]]).transpose()
    E = Rat([[Y[1], -Y[0], 0, 0]]).transpose()
    FF = Rat([[0, -X[3], 0, X[1]]]).transpose()
    RR = rr * rho2
    CC = Rat([[-1, 0, 0, 0]]).transpose()

    def cubic(g, h, t):
        X = lambda x: (x.transpose() * w)[0, 0]
        P = lambda x, y: (x.transpose() * D * y)[0, 0]
        return 6 * X(g) * X(h) * X(t) + (Phi + 2 * EE) * (
            X(g) * P(h, t) + X(h) * P(g, t) + X(t) * P(g, h)
        )

    scale = U**5 * rho * rho * rho1 * m * m / xx
    yc = cubic(B, CC, RR) * L[0, 2]
    yq = (cubic(A, D1, C1) - cubic(B, E, FF)) * L[1, 2]
    direct = density(TD, t)
    assert yc > 0 and yq > 0 and direct == -scale * (yc + yq)
    return dict(C=str(-scale * yc), Q=str(-scale * yq), direct=str(direct))


def verify():
    p = Ctx.get(tuple("aIxyzwvijkl"))
    a, I, x, y, z, m, n, i, j, k, l = p.gens()
    T = [
        [x + y + I + i, -x, -y],
        [-x, x + z + m + j + k, -z],
        [-y, -z, y + z + a * I + n + l],
    ]
    D = [
        [
            T[(i + 1) % 3][(j + 1) % 3] * T[(i + 2) % 3][(j + 2) % 3]
            - T[(i + 1) % 3][(j + 2) % 3] * T[(i + 2) % 3][(j + 1) % 3]
            for i in range(3)
        ]
        for j in range(3)
    ]
    dot = lambda v, w: sum(u * t for u, t in zip(v, w))
    pair = lambda v, w: dot(v, [dot(r, w) for r in D])
    X = [r[0] + a * r[2] for r in D]
    Y = [r[1] * m + r[2] * n for r in D]
    Z = [r[0] * i + r[1] * (j + k) + r[2] * l for r in D]
    b0 = a * T[0][0] + y
    w = [-a * x, -b0, x]
    A = [-Y[2], 0, Y[0]]
    B = [-Z[2], 0, Z[0]]
    C1 = [X[1], -X[0], 0]
    D1 = [0, -Z[2], Z[1]]
    E = [Y[1], -Y[0], 0]
    F = [0, -X[2], X[1]]
    R = [
        X[1] * Y[2] - X[2] * Y[1],
        X[2] * Y[0] - X[0] * Y[2],
        X[0] * Y[1] - X[1] * Y[0],
    ]

    def term(t):
        u, v, z = t
        return dot(u, w) * pair(v, z) + dot(v, w) * pair(u, z) + dot(z, w) * pair(u, v)

    def triple(t):
        return prod(dot(g, w) for g in t)

    def rows(fun):
        return [fun((B, [-1, 0, 0], R)), fun((A, D1, C1)) - fun((B, E, F))]

    out = []
    for term0 in rows(triple) + rows(term):
        assert min(term0.coeffs()) > 0
        out.append(dict(terms=len(term0), maximum=int(max(term0.coeffs()))))
    return out


if __name__ == "__main__":
    TD = dm.tri.tri(6)[1009]
    tests = [[1] * 18, list(range(1, 19)), [j * j % 23 + 1 for j in range(18)]]
    print(
        json.dumps(
            dict(coefficients=verify(), checks=[test(TD, t) for t in tests]), indent=2
        )
    )
