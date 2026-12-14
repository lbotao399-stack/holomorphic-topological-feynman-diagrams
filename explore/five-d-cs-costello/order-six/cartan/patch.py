"""Six exact disk signs under a two-vertex replacement of a rim edge."""

from fan import dm, density, Mat, nx, prod
import sympy as sy
import json
from flint import fmpq_mat as Rat


def patch(T, t, i):
    E = dm.tri.diags(T)
    G = nx.Graph(E + [(0, 1), (0, 2), (1, 2)])
    B = next(i for i in range(3) if G.degree(i) == 6)
    H = next(i for i in range(3, 9) if G.degree(i) == 6)
    A = 1
    C = 3 - A - B
    p = set(G[B]) & set(G[H])
    assert len(p) == 5 and A in p and C in p
    G.remove_edges_from([(0, 1), (0, 2), (1, 2)])
    (Z,) = set(G[B]) - p
    (W,) = set(G[H]) - p
    P, Q = set(G[Z]) & p
    G.add_edge(P, Q)
    path = nx.shortest_path(G.subgraph(p), A, C)
    assert len(path) == 5 and A not in (P, Q)
    if path.index(P) > path.index(Q):
        P, Q = Q, P
    j = path.index(P)
    assert path[j + 1] == Q
    idx = path + [H, B, Z, W]
    expected = (
        [(H, n) for n in path]
        + [(B, n) for n in path[1:4]]
        + [(P, r) for r in (Z, W)]
        + [(Q, r) for r in (Z, W)]
        + [(Z, B), (W, H), (Z, W)]
        + [(x, y) for x, y in zip(path, path[1:]) if x != P]
    )
    assert sorted(tuple(sorted(edge)) for edge in expected) == list(E)
    J = Mat([[w * int(i == j) for j, w in enumerate(t)] for i in range(18)])
    V = Mat([[int(x == i) - int(y == i) for x, y in E] for i in idx])
    U0 = V * J * V.transpose()
    U = Mat([[U0[i, j] for j in [1, 2, 3, 5, 7, 8]] for i in [1, 2, 3, 5, 7, 8]]).det()

    def sub(M, I, J):
        return Rat([[M[i, j] for j in J] for i in I])

    K = sub(U0, (7, 8), (7, 8))
    R = sub(U0, range(7), (7, 8))
    psi = K.det()
    M = sub(U0, range(7), range(7)) - R * K.inv() * R.transpose()
    N = sub(M, (1, 2, 3), (1, 2, 3))
    S = U / (psi * N.det())
    pos = -sub(M, (1, 2, 3, 5), (1, 2, 3, 5)).inv() * sub(M, (1, 2, 3, 5), (0, 4))
    h, k = pos.tolist()[-1]
    y = [[1, 0]] + pos.tolist()[:3] + [[0, 1]]
    d = [a * k - b * h for a, b in y]
    r_i, s_i = y[j]
    r_o, s_o = y[j + 1]
    e = r_i * s_o - s_i * r_o
    f = d[j] - d[j + 1] - e
    v0 = -M[5, 0]
    beta = -M[5, 6]
    x = -M[j, j + 1]
    X = prod(-M[i, i + 1] for i in range(4))
    m = X / N.det()
    r = m + h * k * S
    L = beta * m * r / (x * S)
    chi = x * e * f + beta * d[j] * d[j + 1]
    assert 0 < x * e <= r and x * f * S > -beta * m
    assert chi > -2 * L and L > 0
    Psi = chi + 5 * L
    z = (Psi - 2 * L) / (3 * Psi)
    assert 0 < z < 1
    pred = 3 * v0 * m**2 * r * Psi * U**5 / (psi * S**2 * X)
    if B == 2:
        l = 1 - h - k
        fprime = (
            beta
            + (
                sub(M, [6], (2, 3)) * sub(M, [2, 3], [2, 3]).inv() * sub(M, [2, 3], [5])
            )[0, 0]
        )
        a0 = M[1, 0] ** 2 * N.inv()[0, 0]
        q = l * v0 - M[1, 0] * (1 - y[1][0] - y[1][1])

        pred = -pred * ((1 - z) * q / r + z * a0 * fprime / (v0 * m))
    act = density(T, t)
    assert pred == act and act.denominator == 1
    return dict(
        j=j,
        order=idx,
        determinant=int(U),
        generic=bool(all(d) and f),
        F=str(f),
        z=str(z),
        direct=int(act),
    )


def identities():
    A, B, D, p, n, a, b, d, x, y, z = sy.symbols("A B D p n a b d x y z")
    k = A * a + B * b + D * d
    K = sy.Matrix([[k, p * d, n * d], [p * d, a, d], [n * d, d, b]])
    r = sy.Matrix([x, y, z])
    C = sy.Matrix.hstack(*(K.diff(t) * r for t in (a, b, d)))
    P = C.det()
    W = (sy.Matrix([[A, B, D - p * n]]) * C.adjugate())[0, 0]
    Q = K.adjugate()
    v = Q[:, 0]

    def mixed(f, h):
        return (
            sum(Q[i, j] * sy.diff(f, r[i], r[j]) for i in range(3) for j in range(3))
            / h
        )

    def check(poly, target):
        assert sy.expand(poly.subs(dict(zip(r, v))) - target) == 0

    T = d * (a * n - d * p) * (b * p - d * n)
    check(P, T * K.det())
    check(3 * mixed(P, 6), -(k - d * p * n) * K.det())
    check(W, (k - d * p * n) * T)
    check(mixed(W, 2), -((k - d * p * n) ** 2))


if __name__ == "__main__":
    identities()
    disks = dm.tri.tri(6)
    controls = [[1] * 18, list(range(1, 19)), [j * j % 23 + 1 for j in range(18)]]
    result = {}
    for i in [1022, 1101, 1139, 2065, 2185, 1543]:
        result[i] = [patch(disks[i], t, i) for t in controls]
        assert any(r["generic"] for r in result[i])
    print(json.dumps(result, indent=2))
