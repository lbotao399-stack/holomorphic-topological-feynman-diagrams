"""Endpoint and apex insertions for the two-vertex replacement at Q=C."""

from fan import dm, density, Mat, prod
from flint import fmpq_mat as Rat
import sympy as sy
import json


def contractions():
    A, B, D, p, n, a, b, d, x, y, z = sy.symbols("A B D p n a b d x y z")
    k = A * a + B * b + D * d
    K = sy.Matrix([[k, p * d, n * d], [p * d, a, d], [n * d, d, b]])
    r = sy.Matrix([x, y, z])
    C = sy.Matrix.hstack(*(K.diff(t) * r for t in (a, b, d)))
    W = sy.Matrix([[A, B, D - p * n]]) * C.adjugate()
    Q = K.adjugate()

    def val(f):
        return sy.expand(f.subs(dict(zip(r, Q[:, 0]))))

    def mixed(f):
        return (
            sum(Q[i, j] * sy.diff(f, r[i], r[j]) for i in range(3) for j in range(3))
            / 2
        )

    H = k - d * p * n
    psi = a * b - d * d
    U = a * n - d * p
    v = b * p - d * n
    T = d * U * v
    R = -(B * psi * v + d * H * U)
    for f, t, s in [
        (x * W[0], H * psi, -H * (H * psi - 2 * T)),
        (z * W[0] + x * W[2], R, -(2 * H - T / psi) * R - a * H * K.det() * v / psi),
    ]:
        assert val(f) - sy.expand(T * t) == 0
        assert sy.cancel(val(mixed(f)) - s) == 0


def evaluate(T, t, i):
    path = {555: [2, 8, 6, 4, 1, 7, 0, 3, 5], 575: [2, 8, 7, 5, 0, 6, 1, 3, 4]}[i]
    expected = (
        [(0, 1), (1, 2), (2, 3)]
        + [(q, 5) for q in range(5)]
        + [(q, 6) for q in range(1, 4)]
        + [(q, j) for q in (3, 4) for j in (7, 8)]
        + [(7, 8), (7, 6), (8, 5)]
    )
    edges = dm.tri.diags(T)
    assert sorted(tuple(sorted((path[a], path[b]))) for a, b in expected) == list(edges)
    C = Mat([[int(x == q) - int(y == q) for x, y in edges] for q in path])
    W = Mat([[w * int(i == j) for j, w in enumerate(t)] for i in range(18)])
    G = C * W * C.transpose()

    def sub(M, I, J):
        return Rat([[M[i, j] for j in J] for i in I])

    rows = (1, 2, 3, 5, 7, 8)
    U = sub(G, rows, rows).det()
    K = sub(G, (7, 8), (7, 8))
    psi = K.det()
    Y = -K.inv() * sub(G, (7, 8), range(7))
    M = sub(G, range(7), range(7)) + sub(G, range(7), (7, 8)) * Y
    rim = [1, 2, 3]
    N = sub(M, rim, rim)
    S = U / (psi * N.det())
    X = prod(-M[j, j + 1] for j in range(4))
    x = -M[3, 4]
    m = X / N.det()
    y = -sub(M, rows[:4], rows[:4]).inv() * sub(M, rows[:4], (0, 4))
    h, k = y.tolist()[-1]
    dP = y[2, 0] * k - y[2, 1] * h
    dQ = -h
    E = y[2, 0]
    F = dP - dQ - E
    beta = -M[5, 6]
    r = m + h * k * S
    L = x * E * F + beta * dP * dQ
    J = beta * m * r / (x * S)
    z = (L + 3 * J) / (3 * (L + 5 * J))
    assert 0 < 3 * z < 1
    if i == 555:
        v = -G[5, 8]
        w = -G[4, 8]
        V = -G[4, 5]
        eps = v * G[3, 7] * G[4, 7] / (psi * x)
        left = x * E + dP * v * Y[1, 3]
        right = x * E - dQ * v * Y[1, 4]
        assert min(left, right) > 0
        terms = [
            V,
            w * (2 * L + 5 * J) * eps / (L + 5 * J),
            w * beta * left * right / (x * v * (L + 5 * J)),
        ]
        sign = 1
    else:

        def transfer(u, v, I):
            if not I:
                return 0
            return (sub(M, [u], I) * sub(M, I, I).inv() * sub(M, I, [v]))[0, 0]

        arm = -N.inv() * sub(M, rim, [0, 4, 5, 6])
        terms = []
        for j in rim:
            ai, ci, gi, bi = arm.tolist()[j - 1]
            fL = beta + transfer(6, 5, list(range(j + 1, 4)))
            fR = transfer(6, 5, list(range(1, j)))
            wR = -M[0, 5] + transfer(0, 5, list(range(1, j)))
            assert wR * bi > fR * ai
            s = ai * fL / m
            u = (h * ci / m * wR * fL + y[j - 1, 0] * (wR * bi / ai - fR)) / r
            terms.extend([-G[j, 6] * j * z * s, -G[j, 6] * (1 - j * z) * u])
        sign = -1
    assert min(terms) > 0
    direct = density(T, t)
    assert direct == sign * 3 * U**5 * m * m * r * (L + 5 * J) * sum(terms) / (
        psi * S * S * X
    )
    return dict(terms=list(map(str, terms)), determinant=int(U), direct=str(direct))


if __name__ == "__main__":
    contractions()
    disks = dm.tri.tri(6)
    controls = [[1] * 18, list(range(1, 19)), [j * j % 23 + 1 for j in range(18)]]
    print(
        json.dumps(
            {i: [evaluate(disks[i], t, i) for t in controls] for i in [555, 575]},
            indent=2,
        )
    )
