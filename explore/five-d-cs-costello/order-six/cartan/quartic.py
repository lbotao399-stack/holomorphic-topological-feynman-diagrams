"""Shared quartic contraction checks on classes 794 and 802."""

from fan import dm, density, Mat, prod
from flint import fmpq_mat as Rat
import json

atlas = {
    1015: [3, 4, 6, 8, 7, 5, 1, 2, 0],
    2159: [5, 8, 7, 4, 6, 3, 1, 0, 2],
    1603: [3, 7, 8, 6, 4, 5, 1, 2, 0],
    2064: [5, 7, 6, 4, 8, 3, 1, 0, 2],
}


def test(TD, t, i, path):
    E = dm.tri.diags(TD)
    h = i in (1015, 2159)
    pole = 8 if h else 5
    outer = 5 if h else 8
    expected = (
        [(j, j + 1) for j in range(3)]
        + [(j, q) for j in range(4) for q in [4, pole]]
        + [(6, 0), (6, 5), (7, 3), (7, 5), (0, outer), (3, outer), (4, outer)]
    )
    assert sorted(tuple(sorted((path[a], path[b]))) for a, b in expected) == list(E)
    V = Mat([[int(x == j) - int(y == j) for x, y in E] for j in path])
    W = Mat([[t[x] * int(x == j) for x in range(18)] for j in range(18)])
    G = V * W * V.transpose()

    def sub(M, I, J):
        return Rat([[M[i, j] for j in J] for i in I])

    rim = (1, 2)
    TQ = (0, 3, 4, 5)
    P = (6, 7, 8)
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
    h = i in (1015, 2159)
    assert min(e, f, g, k) > 0
    a = L[3, 0] / L[0, 0]
    b = L[3, 1] / L[1, 1]
    tE = (M[3, 3] + a * e + b * f) / k
    tB = (a * L[0, 2] + b * L[1, 2]) / g

    def dual(t):
        return Rat([[-a, -b, t, 1]]).transpose()

    w = dual(tE if h else tB)
    W = dual(tB if h else tE)
    n = M * w
    nn = M * W
    EE = (w.transpose() * M * W)[0, 0]
    Phi = (w.transpose() * n)[0, 0] + n[0, 0] * n[1, 0] / m
    assert EE > 0 and Phi > 0
    R = L[0, 0] * L[1, 1] / Delta
    rho = R * (k if h else g)
    rho1 = R * (g if h else k)
    V0 = 1 + b * X[3] / X[1]
    vv = Rat([[0, -X[3] / X[1], 0, 1]]).transpose() / V0
    coordinates = Rat([[X[j], Y[j], 1] for j in range(4)])
    if h:
        for j in range(4):
            coordinates[j, 2] = int(j == 3)
    for q in range(4):
        ids = [j for j in range(4) if j != q]
        assert abs(sub(coordinates, ids, range(3)).det()) == rho * abs(n[q, 0])
    uchain = -N.inv() * sub(G, rim, TQ)
    generic = bool(
        n[0, 0]
        and n[1, 0]
        and nn[0, 0]
        and all(n[1, 0] * x - n[0, 0] * y for x, y, r, s in uchain.tolist())
    )
    common = U**5 * Y[0] * X[1] * Z[3] * rho * rho * rho1 * m * m / xx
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
