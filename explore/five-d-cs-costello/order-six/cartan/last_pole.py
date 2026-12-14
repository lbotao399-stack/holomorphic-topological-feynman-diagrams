"""Two source terms at the first endpoint of a three-edge chain."""

from fan import dm, density, Mat, prod
from flint import fmpq_mat as Rat, fmpz_mpoly_ctx as ctx
from functools import cache
import json


def test(TD, t, i, path):
    E = dm.tri.diags(TD)
    expected = (
        [(j, j + 1) for j in range(3)]
        + [(j, 4) for j in range(4)]
        + [(j, 8) for j in range(1, 4)]
        + [(6, 7), (6, 5), (7, 3), (7, 5), (7, 8), (3, 5), (4, 5), (0, 5)]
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

    w = dual(tE)
    W = dual(tB)
    n = M * w
    EE = (w.transpose() * M * W)[0, 0]
    Phi = (w.transpose() * n)[0, 0] - n[1, 0] * (w.transpose() * L)[0, 1] / m
    assert EE > 0 and Phi > 0
    B = (L[3, 1] + L[2, 1] * k / M[2, 2]) / (m + L[2, 1] * u / M[2, 2])
    v1 = Rat([[-a, -B, (k - B * u) / M[2, 2], 1]]).transpose()
    ss = M * W
    rr = M * v1
    F = (rr.transpose() * w)[0, 0]
    assert F > 0
    rho = L[0, 0] * c * k / Delta
    rho1 = L[0, 0] * c * g / Delta
    rho2 = L[0, 0] * (m * M[2, 2] + u * L[2, 1]) / Delta

    def linear(U, i, j):
        base = [0] * 4
        base[i] = -U[j]
        base[j] = U[i]
        return Rat([base]).transpose()

    def det(i, j, k):
        base = [0] * 4
        for x, y, z in [(i, j, k), (j, k, i), (k, i, j)]:
            base[z] = X[x] * Y[y] - Y[x] * X[y]
        return Rat([base]).transpose()

    def form(U, V, W, T):
        x = lambda g: (g.transpose() * w)[0, 0]
        d = lambda g, h: (g.transpose() * D * h)[0, 0]

        P1 = sum(
            d(a, b) * x(c) * x(f)
            for a, b, c, f in [
                (U, V, W, T),
                (U, W, V, T),
                (U, T, V, W),
                (W, T, U, V),
                (V, T, U, W),
                (V, W, U, T),
            ]
        )
        P2 = sum(
            d(a, b) * d(c, f)
            for a, b, c, f in [(U, V, W, T), (U, W, V, T), (U, T, V, W)]
        )
        P0 = x(U) * x(V) * x(W) * x(T)
        return Rat([[P0, P1, P2]]).transpose()

    X1 = lambda i, j: linear(X, i, j)
    Y1 = lambda i, j: linear(Y, i, j)
    Z1 = lambda i, j: linear(Z, i, j)
    D0 = det(0, 1, 3)
    jform = (
        -form(X1(1, 2), Y1(0, 3), Z1(3, 2), D0)
        + form(X1(2, 3), Y1(0, 3), Z1(3, 1), det(0, 1, 2))
        + form(X1(2, 3), Z1(0, 3), Y1(0, 1), det(1, 3, 2))
    )
    S = Rat(
        [
            [
                0,
                X[2] * Z[3] - X[3] * Z[2],
                X[3] * Z[1] - X[1] * Z[3],
                X[1] * Z[2] - X[2] * Z[1],
            ]
        ]
    ).transpose()
    assert S == ss * rho1
    lform = form(S, Y1(0, 3), D0, Rat([[0, 0, 0, 1]]).transpose())
    common = U**5 * rho * rho * m * m / xx
    calc = lambda y: common * (2 * y[1, 0] + Phi * y[2, 0])
    JJ = calc(jform)
    LL = calc(lform)
    actual = density(TD, t)
    assert lform[1, 0] > 0 and lform[2, 0] > 0 and jform[1, 0] > 0 and jform[2, 0] > 0
    if i == 581:
        first = LL * (-G[0, 5])
        second = JJ * (-G[0, 4])
        assert actual == first + second
        return dict(disk=i, direct=int(actual), L=str(first), J=str(second))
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

    yc = cubic(B, CC, RR) * (-G[7, 8])
    yq = (cubic(A, D1, C1) - cubic(B, E, FF)) * (-G[3, 8])
    G = Rat(G)
    e = G[1, 0] * G[2, 1] / G[1, 1]
    g = -G[2, 3]
    left = G[1, 8] * G[1, 4] / G[1, 1]
    S2 = G[2, 2] - G[1, 2] ** 2 / G[1, 1]
    u2 = -G[2, 8]
    v = -G[2, 4] + G[1, 2] * G[1, 4] / G[1, 1]
    ueff = u2 + G[1, 2] * G[1, 8] / G[1, 1]
    phi = n[1, 0]
    q = -n[2, 0] / phi
    z = Z[1] - q * Z[2]
    p = Y[1] - q * Y[2]
    r2 = (e + p * g) / S2
    s2 = (v + q * g) / S2
    z2 = (ueff + z * g) / S2
    assert q == X[1] / X[2] and m == e * g / S2
    adjust = phi**2 / (m * m) * (r2 * left + m * s2 * z2 * S2 / g)
    assert left / e * Phi + adjust > 0
    total = (yc + yq) * rho1 * common
    residual = u2 * (left / e * JJ + adjust * jform[2, 0] * common)
    assert actual == -total - residual and total > 0 and residual > 0
    return dict(disk=i, direct=int(actual), boundary=str(-total), chain=str(-residual))


def verify():
    p = ctx.get(tuple("abcefghijkmuv"))
    a, b, c, e, f, g, h, i, j, k, m, u, v = p.gens()
    M = [
        [i + b + c + e, -c, 0, -e],
        [-c, c + f + h + m + u, -u, -f],
        [0, -u, u + k + g + j, -k],
        [-e, -f, -k, e + f + k + a * i + v],
    ]

    @cache
    def det(rows, cols):
        if not rows:
            return 1
        return sum(
            (-1) ** q * M[rows[0]][col] * det(rows[1:], cols[:q] + cols[q + 1 :])
            for q, col in enumerate(cols)
        )

    N = tuple(range(4))
    D0 = det(N, N)
    D = [
        [(-1) ** (i + j) * det(N[:i] + N[i + 1 :], N[:j] + N[j + 1 :]) for j in N]
        for i in N
    ]
    dot = lambda v, w: sum(z * t for z, t in zip(v, w))
    mul = lambda M, x: [dot(r, x) for r in M]
    X = mul(D, [1, 0, 0, a])
    Y = mul(D, [0, m, j, v])
    Z = mul(D, [b, h, g, 0])
    b0 = a * M[0][0] + e
    w = [-a * c * k, -b0 * k, c * M[3][3] + a * c * e + b0 * f, c * k]

    def linear(U, i, j):
        base = [p.constant(0)] * 4
        base[i] = -U[j]
        base[j] = U[i]
        return base

    def trip(i, j, k):
        base = [p.constant(0)] * 4
        for x, y, z in [(i, j, k), (j, k, i), (k, i, j)]:
            base[z] = (X[x] * Y[y] - Y[x] * X[y]) / D0
        return base

    X1 = lambda i, j: linear(X, i, j)
    Y1 = lambda i, j: linear(Y, i, j)
    Z1 = lambda i, j: linear(Z, i, j)
    D1 = trip(0, 1, 3)
    groups = [
        (-1, X1(1, 2), Y1(0, 3), Z1(3, 2), D1),
        (1, X1(2, 3), Y1(0, 3), Z1(3, 1), trip(0, 1, 2)),
        (1, X1(2, 3), Z1(0, 3), Y1(0, 1), trip(1, 3, 2)),
    ]

    def part(sign, U, V, W, T):
        forms = [U, V, W, T]
        val = [dot(z, w) for z in forms]
        pair = {
            (i, j): dot(z, mul(D, y)) / D0
            for i, z in enumerate(forms)
            for j, y in enumerate(forms)
            if i < j
        }
        first = second = 0
        for i, j, l, r in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
            first += pair[i, j] * val[l] * val[r] + pair[l, r] * val[i] * val[j]
            second += pair[i, j] * pair[l, r]
        return sign * first, sign * second

    first = second = 0
    for row in groups:
        l, r = part(*row)
        first += l
        second += r

    def report(f):
        g = f / D0
        assert min(g.coeffs()) > 0
        return dict(expanded=len(f), terms=len(g), maximum=int(max(g.coeffs())))

    return [report(first), report(second)]


if __name__ == "__main__":
    paths = {551: [0, 3, 5, 7, 4, 6, 2, 8, 1], 581: [1, 3, 4, 6, 5, 7, 2, 8, 0]}
    tests = [[1] * 18, list(range(1, 19)), [j * j % 23 + 1 for j in range(18)]]
    disks = dm.tri.tri(6)
    checks = [test(disks[i], t, i, path) for i, path in paths.items() for t in tests]
    print(json.dumps(dict(checks=checks, coefficients=verify()), indent=2))
