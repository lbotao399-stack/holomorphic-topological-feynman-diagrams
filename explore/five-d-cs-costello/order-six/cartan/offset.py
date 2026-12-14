"""A displaced exterior corner on classes 647 and 1905."""

from fan import dm, density, Mat, prod
from flint import fmpq_mat as Rat
import json

atlas = {
    1102: [2, 7, 6, 4, 8, 5, 1, 3, 0],
    1601: [0, 6, 8, 7, 4, 3, 1, 5, 2],
    1724: [2, 8, 7, 4, 6, 5, 1, 3, 0],
    1548: [0, 4, 7, 8, 6, 3, 1, 5, 2],
}


def test(TD, t, i, path):
    E = dm.tri.diags(TD)
    h = i in (1102, 1601)
    pole = 8 if h else 5
    outer = 5 if h else 8
    expected = (
        [(j, j + 1) for j in range(3)]
        + [(j, 4) for j in range(4)]
        + [(j, pole) for j in range(0 if not h else 1, 4)]
        + [(6, 7), (6, 5), (7, 3), (7, 5), (7, 8), (3, outer), (4, outer)]
    )
    if h:
        expected.append((0, outer))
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
    h = i in (1102, 1601)
    assert min(e, f, g, k) > 0
    a = L[3, 0] / L[0, 0]
    c = -M[0, 1]
    b = (a * M[0, 0] + e) / c
    u = -M[1, 2]
    tE = (M[3, 3] + a * e + b * f) / k
    tB = (a * L[0, 2] + b * L[1, 2]) / g

    def dual(t):
        return Rat([[-a, -b, t, 1]]).transpose()

    w = dual(tE if h else tB)
    W = dual(tB if h else tE)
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
    rho = abs((X[2] if h else X[2] * Z[3] - X[3] * Z[2]) / n[1, 0])
    rho1 = abs((X[2] if not h else X[2] * Z[3] - X[3] * Z[2]) / ss[1, 0])
    rho2 = abs((X[0] * Y[1] - X[1] * Y[0]) / rr[3, 0])
    assert (
        rho == L[0, 0] * c * (k if h else g) / Delta
        and rho1 == L[0, 0] * c * (g if h else k) / Delta
    )
    assert rho2 == L[0, 0] * (m * M[2, 2] + u * L[2, 1]) / Delta
    p = (w.transpose() * L)[0, 1] / n[1, 0]
    q = -N.inv() * sub(G, rim, [0, 3])
    generic = bool(p and all(x + p * y for x, y in q.tolist()))
    vv = rr / F
    V0 = F
    common = U**5 * Y[0] * Z[3] * rho * rho * rho1 * rho2 * m * m / xx
    if path[8] == 0:
        us = 1 + a * Y[3] / Y[0]
        u = Rat([[-Y[3] / Y[0], 0, 0, 1]]).transpose() / us
        z = Rat([[0, 0, 0, 1]]).transpose()
        K = L[3, 0] / Z[3] * us * V0
    else:
        us = a + Z[0] / Z[3]
        u = Rat([[-1, 0, 0, Z[0] / Z[3]]]).transpose() / us
        z = Rat([[-1, 0, 0, 0]]).transpose() / a
        K = L[0, 0] / Y[0] * us * V0 * a
    var = sum((i.transpose() * D * j)[0, 0] for i, j in [(u, vv), (u, z), (vv, z)])
    assert min((i.transpose() * D * j)[0, 0] for i, j in [(u, vv), (u, z), (vv, z)]) > 0
    act = density(TD, t)
    pred = common * K * (6 + (Phi + 2 * EE) * var)
    assert pred == (act if path[8] == 0 else -act) and act.denominator == 1
    return dict(
        U=int(U),
        generic=generic,
        direct=int(act),
        six_plus=str(6 + (Phi + 2 * EE) * var),
    )


if __name__ == "__main__":
    disks = dm.tri.tri(6)
    tests = [[1] * 18, list(range(1, 19)), [j * j % 23 + 1 for j in range(18)]]
    rows = {i: [test(disks[i], t, i, path) for t in tests] for i, path in atlas.items()}
    assert all(any(r["generic"] for r in row) for row in rows.values())
    print(json.dumps(rows, indent=2))
