"""Two absolute signs on the chain with both poles in the interior."""

import json
import sympy as sy
from fan import dm, density, Mat, prod
from flint import fmpq_mat as Rat


def test(TD, t, i):
    path = {1552: [0, 4, 7, 8, 5, 6, 3, 1, 2], 2123: [2, 7, 8, 6, 3, 5, 4, 0, 1]}[i]
    E = dm.tri.diags(TD)
    expected = (
        [(j, j + 1) for j in range(4)]
        + [(a, b) for a in range(5) for b in [5, 6]]
        + [(4, 7), (4, 8), (5, 8), (6, 7)]
    )
    assert sorted(tuple(sorted((path[a], path[b]))) for a, b in expected) == list(E)
    V = Mat([[int(x == j) - int(y == j) for x, y in E] for j in path])
    W = Mat([[t[x] * int(x == j) for x in range(18)] for j in range(18)])
    G = V * W * V.transpose()

    def sub(M, I, J):
        return Rat([[M[i, j] for j in J] for i in I])

    rim = (1, 2, 3)
    TQ = (4, 5, 6)
    P = (0, 7, 8)
    X = prod(-G[i, i + 1] for i in range(4))
    N = sub(G, rim, rim)
    m = X / N.det()
    M = sub(G, TQ, TQ) - sub(G, TQ, rim) * N.inv() * sub(G, rim, TQ)
    L = -sub(G, TQ, P) + sub(G, TQ, rim) * N.inv() * sub(G, rim, P)
    Delta = M.det()
    pos = M.inv() * L
    A, Z, Q = pos.transpose().tolist()
    a = Z[0] / Z[1]
    b = Z[2] / Z[1]
    c = Q[0] / Q[2]
    d = Q[1] / Q[2]
    J = 1 - b * d
    mu = A[1] / A[0]
    q = (a - b * c) / J
    z = (c - d * a) / J
    p = 1 - q - z
    H0 = L[1, 0]
    B0 = L[2, 0]
    u = L[0, 1] / Z[1]
    s = L[2, 1] / Z[1]
    v = L[0, 2] / Q[2]
    r = L[1, 2] / Q[2]
    h = -M[1, 2]
    tau = h + m * q * z / p
    chi = J * p * Delta / m
    T = r + a * v
    assert T == s + c * u

    KD = s * v * (H0 / m + q) + r * u * (B0 / m + z)
    NU = -J * KD
    tilt = (B0 + m * z) / A[0]
    BB = (chi + s * r) * (-M[0, 2]) + M[2, 2] * r * u - h * s * v
    FQ = s * r * T * (2 * s * r * T + 3 * NU * h)
    FH = s * v * (mu * r + v) * (3 * s * r * T + 2 * NU * h) - J * BB * tilt * r * T
    assert J < 0 and min(KD, tilt, BB, FQ, FH) > 0
    assert B0 * (-M[0, 1]) > m * h and H0 * (-M[0, 2]) > m * h
    assert J * chi * tau == s * r * T - NU * h
    assert J * chi * (-M[0, 2] - m * z / p) == J * BB
    assert J * Delta == -M[0, 0] * s * r + M[0, 1] * s * v + M[0, 2] * r * u
    assert chi == -s * r + (s * v * H0 + r * u * B0) / m
    ordinary = -N.inv() * sub(G, rim, (0, 4))
    generic = all(x + p * y for x, y in ordinary.tolist())
    val = density(TD, t)
    PD = 3 * Z[1] ** 4 * Q[2] ** 4 * A[0] * X**2 * (Delta * N.det()) ** 2
    pred = PD * {1552: -L[0, 1] * FQ / A[0], 2123: L[1, 2] * FH / Z[1]}[i]
    assert val == pred and val.denominator == 1
    return dict(U=int(Delta * N.det()), direct=int(val), generic=generic)


def contractions():
    a, b, c, d, e, f, tau, mu, nu, x, y, z = sy.symbols("a b c d e f tau mu nu x y z")
    K = sy.Matrix(
        [
            [mu * e + nu * f, -e, -f],
            [-e, a * e + b * tau, -tau],
            [-f, -tau, c * f + d * tau],
        ]
    )
    u, zero, s = K * sy.Matrix([a, 1, b])
    v, r, zero2 = K * sy.Matrix([c, d, 1])
    zero3, h0, g = K * sy.Matrix([1, mu, nu])
    assert all(sy.expand(t) == 0 for t in [zero, zero2, zero3])
    T = r + a * v
    w = sy.Matrix([-s * r, s * v, r * u])
    R = sy.Matrix([x, y, z])
    for D, F0, F1 in [
        (sy.diag(1, 0, 0), -((s * r * T) ** 2), -3 * tau * s * r * T),
        (
            sy.diag(0, 1, 0),
            s * s * r * v * (mu * r + v) * T,
            f * g * r * T + 2 * tau * s * v * (mu * r + v),
        ),
    ]:
        P = sy.Matrix.hstack(K.diff(e) * R, K.diff(f) * R, D * R).det()
        adj = K.adjugate()
        Q = (
            sum(adj[i, j] * sy.diff(P, R[i], R[j]) for i in range(3) for j in range(3))
            / 2
        )
        assert sy.expand(P.subs(dict(zip(R, w))) - F0) == 0
        assert sy.expand(Q.subs(dict(zip(R, w))) - F1) == 0


if __name__ == "__main__":
    contractions()
    D = dm.tri.tri(6)
    controls = [[1] * 18, list(range(1, 19)), [j * j % 23 + 1 for j in range(18)]]
    data = {i: [test(D[i], t, i) for t in controls] for i in [1552, 2123]}
    assert all(any(r["generic"] for r in row) for row in data.values())
    print(json.dumps(data, indent=2))
